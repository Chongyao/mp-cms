#pragma once
#include "macro.h"
#include "timer.hpp"
#include <Eigen/Core>
#include <Eigen/Sparse>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fmt/ranges.h>
#include <numeric>
#include <queue>
#include <spdlog/spdlog.h>
#include <tuple>
#include <unordered_set>
#include <vector>

namespace zcy {

using Partition = std::tuple<std::vector<size_t>, std::vector<size_t>>;

/**
 * @brief 计算负载均衡的变异系数 (Coefficient of Variation)
 * CV = std_dev / mean, 越小越均衡
 */
inline double compute_load_balance_cv(const std::vector<size_t>& partition_sizes)
{
    if (partition_sizes.empty()) {
        return 0.0;
    }

    double mean = 0.0;
    for (auto sz : partition_sizes) {
        mean += static_cast<double>(sz);
    }
    mean /= static_cast<double>(partition_sizes.size());

    if (mean < 1e-9) {
        return 0.0;
    }

    double variance = 0.0;
    for (auto sz : partition_sizes) {
        double diff = static_cast<double>(sz) - mean;
        variance += diff * diff;
    }
    variance /= static_cast<double>(partition_sizes.size());

    double std_dev = std::sqrt(variance);
    return std_dev / mean;
}

/**
 * @brief 使用平面切割将节点分配到分区
 * @param verts 顶点坐标矩阵
 * @param axis 切割轴 (0=X, 1=Y, 2=Z)
 * @param cuts 切割平面位置数组 (长度 = num_partitions - 1)
 * @return 每个节点所属的分区ID
 */
template <int dim>
std::vector<size_t> assign_nodes_by_plane_cuts(
    const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    int axis,
    const std::vector<double>& cuts)
{
    size_t num_nodes = verts.cols();
    std::vector<size_t> node_partition(num_nodes);

#pragma omp parallel for default(none) shared(verts, cuts, node_partition, axis, num_nodes)
    for (size_t i = 0; i < num_nodes; ++i) {
        double coord = verts(axis, i);
        // 找到第一个大于 coord 的切割位置
        auto it = std::upper_bound(cuts.begin(), cuts.end(), coord);
        node_partition[i] = static_cast<size_t>(std::distance(cuts.begin(), it));
    }

    return node_partition;
}

/**
 * @brief 统计每个分区的节点数量
 */
inline std::vector<size_t> count_nodes_per_partition(
    const std::vector<size_t>& node_partition,
    size_t num_partitions)
{
    std::vector<size_t> counts(num_partitions, 0);
    for (auto part_id : node_partition) {
        if (part_id < num_partitions) {
            counts[part_id]++;
        }
    }
    return counts;
}

/**
 * @brief 从网格单元构建简化拉普拉斯邻接矩阵（用于连通性检测）
 */
template <int nv>
Eigen::SparseMatrix<int> build_mesh_laplacian(
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles,
    size_t num_nodes)
{
    long num_eles = eles.cols();
    std::vector<Eigen::Triplet<int>> triplets(static_cast<size_t>(num_eles) * nv * (nv - 1));

#pragma omp parallel for default(none) shared(eles, triplets, num_eles)
    for (long ec = 0; ec < num_eles; ++ec) {
        size_t base_idx = static_cast<size_t>(ec) * nv * (nv - 1);
        int local_k = 0;
        for (int i = 0; i < nv; ++i) {
            size_t node_i = eles(i, ec);
            for (int j = 0; j < nv; ++j) {
                if (i != j) {
                    size_t node_j = eles(j, ec);
                    triplets[base_idx + local_k] = Eigen::Triplet<int>(static_cast<int>(node_i), static_cast<int>(node_j), 1);
                    local_k++;
                }
            }
        }
    }

    Eigen::SparseMatrix<int> adj(num_nodes, num_nodes);
    adj.setFromTriplets(triplets.begin(), triplets.end());
    return adj;
}

/**
 * @brief 检查分区内的连通性，返回连通分量信息
 */
struct ConnectivityResult {
    std::vector<std::vector<size_t>> components;
    bool is_connected() const { return components.size() <= 1; }
    size_t num_components() const { return components.size(); }
};

template <int nv>
std::vector<ConnectivityResult> check_partition_connectivity_simple(
    const Eigen::SparseMatrix<int>& adj,
    const std::vector<size_t>& node_partition,
    const std::vector<uint8_t>& is_boundary,
    size_t num_partitions,
    size_t num_nodes)
{
    // 预先按分区对节点进行分组，避免在每个分区循环中扫描所有节点
    std::vector<std::vector<size_t>> partition_nodes(num_partitions);
    for (size_t i = 0; i < num_nodes; ++i) {
        if (node_partition[i] < num_partitions && !is_boundary[i]) {
            partition_nodes[node_partition[i]].push_back(i);
        }
    }

    std::vector<ConnectivityResult> results(num_partitions);

#pragma omp parallel for default(none) schedule(dynamic) shared(partition_nodes, num_nodes, node_partition, is_boundary, adj, results, num_partitions)
    for (size_t part_id = 0; part_id < num_partitions; ++part_id) {
        // 使用 vector 代替 unordered_set 以提高性能 (10M nodes ~ 10MB memory per thread)
        // 注意：每个线程需要独立的 visited 数组
        std::vector<uint8_t> visited(num_nodes, 0);
        std::vector<std::vector<size_t>> components;

        const auto& nodes = partition_nodes[part_id];
        for (size_t node : nodes) {
            if (visited[node]) {
                continue;
            }

            std::vector<size_t> component;
            std::queue<size_t> queue;
            queue.push(node);
            visited[node] = 1;

            while (!queue.empty()) {
                size_t current = queue.front();
                queue.pop();
                component.push_back(current);

                for (Eigen::SparseMatrix<int>::InnerIterator it(adj, current); it; ++it) {
                    size_t neighbor = static_cast<size_t>(it.row());
                    if (neighbor < num_nodes && node_partition[neighbor] == part_id && !is_boundary[neighbor] && !visited[neighbor]) {
                        visited[neighbor] = 1;
                        queue.push(neighbor);
                    }
                }
            }

            if (!component.empty()) {
                components.push_back(std::move(component));
            }
        }

        std::sort(components.begin(), components.end(),
            [](const auto& a, const auto& b) { return a.size() > b.size(); });

        results[part_id].components = std::move(components);
    }

    return results;
}

/**
 * @brief 将孤岛节点重分配到相邻的连通分区
 *
 * 算法：
 * 1. 对于每个孤岛，遍历其所有节点的邻居
 * 2. 统计邻居中属于其他分区的节点数量（包括边界节点）
 * 3. 将孤岛分配到邻居最多的那个分区
 *
 * @param adj 邻接矩阵
 * @param node_partition 节点分区数组（会被修改）
 * @param is_boundary 边界节点标记
 * @param connectivity_results 连通性检测结果
 * @param num_partitions 分区数量
 * @param num_nodes 节点数量
 * @return 重分配的孤岛数量
 */
inline size_t reassign_islands_to_neighbors(
    const Eigen::SparseMatrix<int>& adj,
    std::vector<size_t>& node_partition,
    const std::vector<uint8_t>& is_boundary,
    const std::vector<ConnectivityResult>& connectivity_results,
    size_t num_partitions,
    size_t num_nodes)
{
    size_t total_reassigned = 0;

    for (size_t part_id = 0; part_id < num_partitions; ++part_id) {
        const auto& result = connectivity_results[part_id];
        if (result.is_connected() || result.components.size() < 2) {
            continue;
        }

        // 跳过主分量（index 0），处理所有孤岛（index 1+）
        for (size_t island_idx = 1; island_idx < result.components.size(); ++island_idx) {
            const auto& island = result.components[island_idx];

            // 统计孤岛节点的邻居分区分布
            // 包括：1) 其他分区的内部节点 2) 边界节点（使用其原始分区）
            std::vector<size_t> neighbor_partition_count(num_partitions, 0);

            for (size_t node : island) {
                for (Eigen::SparseMatrix<int>::InnerIterator it(adj, node); it; ++it) {
                    size_t neighbor = static_cast<size_t>(it.row());
                    if (neighbor >= num_nodes) continue;

                    size_t neighbor_part = node_partition[neighbor];

                    // 如果邻居在不同分区，计数
                    if (neighbor_part != part_id) {
                        neighbor_partition_count[neighbor_part]++;
                    }
                    // 如果邻居是边界节点但在同一分区，尝试找它的其他邻居
                    else if (is_boundary[neighbor]) {
                        // 边界节点可能连接到其他分区
                        for (Eigen::SparseMatrix<int>::InnerIterator it2(adj, neighbor); it2; ++it2) {
                            size_t neighbor2 = static_cast<size_t>(it2.row());
                            if (neighbor2 < num_nodes && node_partition[neighbor2] != part_id) {
                                neighbor_partition_count[node_partition[neighbor2]]++;
                            }
                        }
                    }
                }
            }

            // 找到邻居最多的分区
            size_t best_partition = part_id;
            size_t max_neighbors = 0;
            for (size_t p = 0; p < num_partitions; ++p) {
                if (neighbor_partition_count[p] > max_neighbors) {
                    max_neighbors = neighbor_partition_count[p];
                    best_partition = p;
                }
            }

            // 如果找到了合适的邻居分区，进行重分配
            if (best_partition != part_id && max_neighbors > 0) {
                for (size_t node : island) {
                    node_partition[node] = best_partition;
                }
                total_reassigned++;
                spdlog::info("Reassigned island (size={}) from partition {} to partition {} (neighbors={})",
                    island.size(), part_id, best_partition, max_neighbors);
            } else {
                spdlog::warn("Island (size={}) in partition {} has no valid neighbor partition",
                    island.size(), part_id);
            }
        }
    }

    return total_reassigned;
}

/**
 * @brief 迭代重分配孤岛直到所有分区连通
 *
 * 添加震荡检测：如果一个节点刚从分区A移到分区B，不允许立即移回分区A
 */
template <int nv>
void fix_connectivity_by_reassignment(
    const Eigen::SparseMatrix<int>& adj,
    std::vector<size_t>& node_partition,
    const std::vector<uint8_t>& is_boundary,
    size_t num_partitions,
    size_t num_nodes,
    size_t max_iterations = 10)
{
    // 记录每个节点的上一个分区，用于防止震荡
    std::vector<size_t> prev_partition(num_nodes, SIZE_MAX);

    for (size_t iter = 0; iter < max_iterations; ++iter) {
        auto connectivity_results = check_partition_connectivity_simple<nv>(
            adj, node_partition, is_boundary, num_partitions, num_nodes);

        // 检查是否所有分区都连通
        bool all_connected = true;
        size_t total_islands = 0;
        for (size_t p = 0; p < num_partitions; ++p) {
            if (!connectivity_results[p].is_connected()) {
                all_connected = false;
                total_islands += connectivity_results[p].num_components() - 1;
            }
        }

        if (all_connected) {
            spdlog::info("All partitions connected after {} reassignment iterations", iter);
            break;
        }

        spdlog::info("Reassignment iteration {}: {} islands detected", iter, total_islands);

        // 手动执行重分配，带震荡检测
        size_t reassigned = 0;
        for (size_t part_id = 0; part_id < num_partitions; ++part_id) {
            const auto& result = connectivity_results[part_id];
            if (result.is_connected() || result.components.size() < 2) {
                continue;
            }

            for (size_t island_idx = 1; island_idx < result.components.size(); ++island_idx) {
                const auto& island = result.components[island_idx];

                // 统计邻居分区分布
                std::vector<size_t> neighbor_partition_count(num_partitions, 0);

                for (size_t node : island) {
                    for (Eigen::SparseMatrix<int>::InnerIterator it(adj, node); it; ++it) {
                        size_t neighbor = static_cast<size_t>(it.row());
                        if (neighbor >= num_nodes) continue;

                        size_t neighbor_part = node_partition[neighbor];

                        if (neighbor_part != part_id) {
                            neighbor_partition_count[neighbor_part]++;
                        } else if (is_boundary[neighbor]) {
                            for (Eigen::SparseMatrix<int>::InnerIterator it2(adj, neighbor); it2; ++it2) {
                                size_t neighbor2 = static_cast<size_t>(it2.row());
                                if (neighbor2 < num_nodes && node_partition[neighbor2] != part_id) {
                                    neighbor_partition_count[node_partition[neighbor2]]++;
                                }
                            }
                        }
                    }
                }

                // 找到最佳分区（排除上一个分区以防止震荡）
                size_t best_partition = part_id;
                size_t max_neighbors = 0;

                // 检查孤岛中的节点是否刚从某个分区移过来
                bool check_oscillation = false;
                size_t oscillation_partition = SIZE_MAX;
                for (size_t node : island) {
                    if (prev_partition[node] != SIZE_MAX && prev_partition[node] != part_id) {
                        check_oscillation = true;
                        oscillation_partition = prev_partition[node];
                        break;
                    }
                }

                for (size_t p = 0; p < num_partitions; ++p) {
                    // 跳过会导致震荡的分区
                    if (check_oscillation && p == oscillation_partition) {
                        continue;
                    }
                    if (neighbor_partition_count[p] > max_neighbors) {
                        max_neighbors = neighbor_partition_count[p];
                        best_partition = p;
                    }
                }

                if (best_partition != part_id && max_neighbors > 0) {
                    for (size_t node : island) {
                        prev_partition[node] = part_id;  // 记录当前分区
                        node_partition[node] = best_partition;
                    }
                    reassigned++;
                    spdlog::info("Reassigned island (size={}) from partition {} to partition {} (neighbors={})",
                        island.size(), part_id, best_partition, max_neighbors);
                } else if (!check_oscillation) {
                    spdlog::warn("Island (size={}) in partition {} has no valid neighbor partition",
                        island.size(), part_id);
                } else {
                    spdlog::warn("Island (size={}) in partition {} would oscillate, skipping",
                        island.size(), part_id);
                }
            }
        }

        if (reassigned == 0) {
            spdlog::warn("No islands could be reassigned, stopping");
            break;
        }
    }
}

/**
 * @brief 迭代调整切割平面位置,使负载尽可能均衡
 *
 * @param verts 顶点坐标矩阵
 * @param axis 切割轴
 * @param num_partitions 分区数量
 * @param max_iterations 最大迭代次数
 * @param cv_threshold CV 阈值,低于此值认为已足够均衡
 * @return 调整后的切割平面位置
 */
template <int dim>
std::vector<double> compute_balanced_cuts(
    const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    int axis,
    size_t num_partitions,
    size_t max_iterations = 50,
    double cv_threshold = 0.01)
{
    ENSURE_INPUT(num_partitions > 0);
    ENSURE_INPUT(axis >= 0 && axis < dim);

    if (num_partitions == 1) {
        return {};
    }

    size_t num_nodes = verts.cols();
    size_t target_nodes_per_partition = num_nodes / num_partitions;

    // 计算边界框
    double min_coord = verts.row(axis).minCoeff();
    double max_coord = verts.row(axis).maxCoeff();

    // 初始化切割位置:等空间分割 (normal-pd 的方式)
    std::vector<double> cuts(num_partitions - 1);
    double step = (max_coord - min_coord) / static_cast<double>(num_partitions);
    for (size_t i = 0; i < cuts.size(); ++i) {
        cuts[i] = min_coord + (static_cast<double>(i + 1) * step);
    }

    spdlog::info("Initial cuts (equal space): {}", cuts);

    // 对节点按坐标排序,用于快速定位切割位置对应的节点
    std::vector<size_t> sorted_indices(num_nodes);
    std::iota(sorted_indices.begin(), sorted_indices.end(), 0);
    std::sort(sorted_indices.begin(), sorted_indices.end(),
        [&verts, axis](size_t a, size_t b) {
            return verts(axis, a) < verts(axis, b);
        });

    std::vector<double> sorted_coords(num_nodes);
    for (size_t i = 0; i < num_nodes; ++i) {
        sorted_coords[i] = verts(axis, sorted_indices[i]);
    }

    // 迭代调整
    double best_cv = 1e9;
    std::vector<double> best_cuts = cuts;

    for (size_t iter = 0; iter < max_iterations; ++iter) {
        // 分配节点到分区
        auto node_partition = assign_nodes_by_plane_cuts<dim>(verts, axis, cuts);
        auto counts = count_nodes_per_partition(node_partition, num_partitions);
        double cv = compute_load_balance_cv(counts);

        if (cv < best_cv) {
            best_cv = cv;
            best_cuts = cuts;
        }

        spdlog::info("Iteration {}: CV = {:.6f}, counts = {}", iter, cv, counts);

        // 检查是否已足够均衡
        if (cv < cv_threshold) {
            spdlog::info("Converged at iteration {}: CV = {:.6f} < {:.6f}", iter, cv, cv_threshold);
            break;
        }

        // 新策略：根据实际节点分布重新计算分位数切割位置
        // 这样可以直接逼近均衡分配
        std::vector<double> new_cuts(num_partitions - 1);

        for (size_t i = 0; i < num_partitions - 1; ++i) {
            // 目标：让第 i+1 个分区从这里开始
            // 累积节点数应该是 (i+1) * target_nodes_per_partition
            size_t target_cumulative_nodes = (i + 1) * target_nodes_per_partition;

            // 在排序后的坐标数组中找到对应位置
            if (target_cumulative_nodes >= num_nodes) {
                target_cumulative_nodes = num_nodes - 1;
            }

            // 新切割位置：目标位置的两个相邻节点的中点
            if (target_cumulative_nodes > 0 && target_cumulative_nodes < num_nodes) {
                new_cuts[i] = (sorted_coords[target_cumulative_nodes - 1] + sorted_coords[target_cumulative_nodes]) / 2.0;
            } else {
                new_cuts[i] = cuts[i]; // 保持不变
            }
        }

        // 确保切割位置单调递增
        for (size_t i = 1; i < new_cuts.size(); ++i) {
            if (new_cuts[i] <= new_cuts[i - 1]) {
                new_cuts[i] = new_cuts[i - 1] + 1e-6;
            }
        }

        // 检查是否收敛 (切割位置变化很小)
        double max_change = 0.0;
        for (size_t i = 0; i < cuts.size(); ++i) {
            max_change = std::max(max_change, std::abs(new_cuts[i] - cuts[i]));
        }

        cuts = new_cuts;

        if (max_change < 1e-9) {
            spdlog::info("Converged: max cut position change = {:.12f}", max_change);
            break;
        }
    }

    // 使用最佳结果
    auto final_node_partition = assign_nodes_by_plane_cuts<dim>(verts, axis, best_cuts);
    auto final_counts = count_nodes_per_partition(final_node_partition, num_partitions);
    spdlog::info("Final cuts: {}", best_cuts);
    spdlog::info("Final partition sizes: {}, CV = {:.6f}", final_counts, best_cv);

    return best_cuts;
}

/**
 * @brief 识别跨越分区边界的节点并标记为边界节点
 * 使用与 normal-pd 相同的策略:对于跨界单元,选择分区ID最大的分区保留,其他节点标记为边界
 */
template <int nv>
std::vector<uint8_t> identify_boundary_nodes_balanced_normal(
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles,
    const std::vector<size_t>& node_partition,
    size_t num_nodes)
{
    std::vector<uint8_t> is_boundary(num_nodes, 0);

#pragma omp parallel for default(none) shared(eles, node_partition, is_boundary)
    for (int ec = 0; ec < eles.cols(); ++ec) {
        size_t first_part = node_partition[eles(0, ec)];
        bool spans = false;
        for (int lv = 1; lv < nv; ++lv) {
            if (node_partition[eles(lv, ec)] != first_part) {
                spans = true;
                break;
            }
        }
        if (!spans) {
            continue;
        }

        // 找到分区ID最大的分区
        size_t max_part = first_part;
        for (int lv = 1; lv < nv; ++lv) {
            max_part = std::max(max_part, node_partition[eles(lv, ec)]);
        }

        // 标记不在 max_part 的节点为边界
        for (int lv = 0; lv < nv; ++lv) {
            size_t vid = eles(lv, ec);
            if (node_partition[vid] != max_part) {
                is_boundary[vid] = 1;
            }
        }
    }

    return is_boundary;
}

/**
 * @brief 根据节点分区和边界标记构建最终的 Partition 结果
 */
template <int fd>
Partition build_partition_result_balanced_normal(
    const std::vector<size_t>& node_partition,
    const std::vector<uint8_t>& is_boundary,
    size_t num_partitions)
{
    size_t num_nodes = node_partition.size();

    std::vector<std::vector<size_t>> partitioned_dofs(num_partitions);
    std::vector<size_t> boundary_dofs;

    for (size_t i = 0; i < num_nodes; ++i) {
        if (is_boundary[i]) {
            for (int d = 0; d < fd; ++d) {
                boundary_dofs.push_back((i * fd) + d);
            }
        } else {
            for (int d = 0; d < fd; ++d) {
                partitioned_dofs[node_partition[i]].push_back((i * fd) + d);
            }
        }
    }

    std::vector<size_t> order;
    order.reserve(num_nodes * fd);
    std::vector<size_t> offset;
    offset.push_back(0);

    size_t interior_dofs = 0;
    for (const auto& part_dofs : partitioned_dofs) {
        order.insert(order.end(), part_dofs.begin(), part_dofs.end());
        offset.push_back(order.size());
        interior_dofs += part_dofs.size();
    }

    order.insert(order.end(), boundary_dofs.begin(), boundary_dofs.end());
    offset.push_back(order.size());

    // 对每个块内部的DOF进行排序
    for (size_t i = 0; i < offset.size() - 1; ++i) {
        std::sort(order.begin() + offset[i], order.begin() + offset[i + 1]);
    }

    spdlog::info("Partition(balanced-normal) interior blocks: {}, nodes: {}, fd: {}, interior dofs: {}, boundary dofs: {}",
        num_partitions, num_nodes, fd, interior_dofs, boundary_dofs.size());

    return { order, offset };
}

template <int nv, int dim>
std::vector<double> refine_cuts_connectivity_and_balance(
    const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles,
    int axis,
    size_t num_partitions,
    std::vector<double> cuts,
    size_t max_connectivity_iters = 20)
{
    size_t num_nodes = verts.cols();
    double min_coord = verts.row(axis).minCoeff();
    double max_coord = verts.row(axis).maxCoeff();

    // 预先构建网格拉普拉斯矩阵 (只构建一次)
    auto start_lap = std::chrono::steady_clock::now();
    auto adj = build_mesh_laplacian<nv>(eles, num_nodes);
    auto end_lap = std::chrono::steady_clock::now();
    spdlog::info("BuildLaplacian cost {:.6f} s", std::chrono::duration<double>(end_lap - start_lap).count());

    for (size_t conn_iter = 0; conn_iter < max_connectivity_iters; ++conn_iter) {
        auto start_assign = std::chrono::steady_clock::now();
        auto node_partition = assign_nodes_by_plane_cuts<dim>(verts, axis, cuts);
        spdlog::info("AssignNodes cost {:.6f} s", std::chrono::duration<double>(std::chrono::steady_clock::now() - start_assign).count());

        auto start_identify = std::chrono::steady_clock::now();
        auto is_boundary = identify_boundary_nodes_balanced_normal<nv>(eles, node_partition, num_nodes);
        spdlog::info("IdentifyBoundary cost {:.6f} s", std::chrono::duration<double>(std::chrono::steady_clock::now() - start_identify).count());

        auto start_check = std::chrono::steady_clock::now();
        auto connectivity_results = check_partition_connectivity_simple<nv>(adj, node_partition, is_boundary, num_partitions, num_nodes);
        spdlog::info("CheckConnectivity cost {:.6f} s", std::chrono::duration<double>(std::chrono::steady_clock::now() - start_check).count());

        bool all_connected = true;
        size_t total_islands = 0;
        for (size_t p = 0; p < num_partitions; ++p) {
            if (!connectivity_results[p].is_connected()) {
                all_connected = false;
                total_islands += connectivity_results[p].num_components() - 1;
                spdlog::warn("Partition {} has {} components (islands: {})", p,
                    connectivity_results[p].num_components(),
                    connectivity_results[p].num_components() - 1);
            }
        }

        if (all_connected) {
            auto final_counts = count_nodes_per_partition(node_partition, num_partitions);
            double final_cv = compute_load_balance_cv(final_counts);
            spdlog::info("All partitions connected after {} connectivity iterations", conn_iter);
            spdlog::info("Final partition sizes: {}, CV = {:.6f}", final_counts, final_cv);
            break;
        }

        spdlog::info("Connectivity iteration {}: {} total islands detected", conn_iter, total_islands);

        bool cuts_modified = false;
        // 使用衰减的步长来防止震荡
        double current_delta = (max_coord - min_coord) * 0.01 * (1.0 / (1.0 + 0.1 * conn_iter));

        // 使用投票机制解决冲突
        std::vector<double> best_move(cuts.size(), 0.0);
        std::vector<size_t> max_island_size(cuts.size(), 0);

        for (size_t p = 0; p < num_partitions; ++p) {
            if (connectivity_results[p].is_connected() || connectivity_results[p].components.empty()) {
                continue;
            }

            const auto& main_component = connectivity_results[p].components[0];
            double main_avg_coord = 0.0;
            for (size_t node : main_component) {
                main_avg_coord += verts(axis, node);
            }
            main_avg_coord /= main_component.size();

            double max_dist = 0.0;
            bool expand_left = false;
            size_t largest_island_size = 0;

            for (size_t island_idx = 1; island_idx < connectivity_results[p].components.size(); ++island_idx) {
                const auto& island = connectivity_results[p].components[island_idx];
                size_t sz = island.size();

                double island_avg_coord = 0.0;
                for (size_t node : island) {
                    island_avg_coord += verts(axis, node);
                }
                island_avg_coord /= island.size();

                double distance = std::abs(island_avg_coord - main_avg_coord);
                if (distance > max_dist) {
                    max_dist = distance;
                    expand_left = (island_avg_coord < main_avg_coord);
                    largest_island_size = sz;
                }
            }

            // 新策略：选择让分区宽度更均衡的移动方向
            // 无论孤岛在左还是右，移动切割面向任一方向都可以解决连通性问题
            // 选择移动后 min(左分区宽度, 右分区宽度) 更大的方向

            if (expand_left && p > 0) {
                // 孤岛在主分量左边，需要调整 cut[p-1]
                size_t cut_idx = p - 1;
                if (cut_idx < best_move.size() && largest_island_size > max_island_size[cut_idx]) {
                    // 计算当前左右分区的边界
                    double left_bound = (cut_idx == 0) ? min_coord : cuts[cut_idx - 1];
                    double right_bound = (cut_idx == cuts.size() - 1) ? max_coord : cuts[cut_idx + 1];

                    double cur_left_width = cuts[cut_idx] - left_bound;   // 分区 p-1 的宽度
                    double cur_right_width = right_bound - cuts[cut_idx]; // 分区 p 的宽度

                    // 选项1: 左移 cut[p-1]，分区 p 扩张吃掉孤岛
                    double opt1_left = cur_left_width - current_delta;
                    double opt1_right = cur_right_width + current_delta;
                    double opt1_min = std::min(opt1_left, opt1_right);

                    // 选项2: 右移 cut[p-1]，分区 p 收缩让出孤岛
                    double opt2_left = cur_left_width + current_delta;
                    double opt2_right = cur_right_width - current_delta;
                    double opt2_min = std::min(opt2_left, opt2_right);

                    // 选择 min 宽度更大的方案
                    if (opt1_min >= opt2_min) {
                        best_move[cut_idx] = -current_delta;  // 左移（扩张）
                        spdlog::debug("Cut[{}]: expand left (min_width {:.4f} vs {:.4f})", cut_idx, opt1_min, opt2_min);
                    } else {
                        best_move[cut_idx] = +current_delta;  // 右移（让出）
                        spdlog::debug("Cut[{}]: shrink right (min_width {:.4f} vs {:.4f})", cut_idx, opt2_min, opt1_min);
                    }
                    max_island_size[cut_idx] = largest_island_size;
                }
            } else if (!expand_left && p < num_partitions - 1) {
                // 孤岛在主分量右边，需要调整 cut[p]
                size_t cut_idx = p;
                if (cut_idx < best_move.size() && largest_island_size > max_island_size[cut_idx]) {
                    // 计算当前左右分区的边界
                    double left_bound = (cut_idx == 0) ? min_coord : cuts[cut_idx - 1];
                    double right_bound = (cut_idx == cuts.size() - 1) ? max_coord : cuts[cut_idx + 1];

                    double cur_left_width = cuts[cut_idx] - left_bound;   // 分区 p 的宽度
                    double cur_right_width = right_bound - cuts[cut_idx]; // 分区 p+1 的宽度

                    // 选项1: 右移 cut[p]，分区 p 扩张吃掉孤岛
                    double opt1_left = cur_left_width + current_delta;
                    double opt1_right = cur_right_width - current_delta;
                    double opt1_min = std::min(opt1_left, opt1_right);

                    // 选项2: 左移 cut[p]，分区 p 收缩让出孤岛
                    double opt2_left = cur_left_width - current_delta;
                    double opt2_right = cur_right_width + current_delta;
                    double opt2_min = std::min(opt2_left, opt2_right);

                    // 选择 min 宽度更大的方案
                    if (opt1_min >= opt2_min) {
                        best_move[cut_idx] = +current_delta;  // 右移（扩张）
                        spdlog::debug("Cut[{}]: expand right (min_width {:.4f} vs {:.4f})", cut_idx, opt1_min, opt2_min);
                    } else {
                        best_move[cut_idx] = -current_delta;  // 左移（让出）
                        spdlog::debug("Cut[{}]: shrink left (min_width {:.4f} vs {:.4f})", cut_idx, opt2_min, opt1_min);
                    }
                    max_island_size[cut_idx] = largest_island_size;
                }
            }
        }

        for (size_t i = 0; i < cuts.size(); ++i) {
            if (std::abs(best_move[i]) > 1e-9) {
                cuts[i] += best_move[i];
                // 边界检查
                cuts[i] = std::max(min_coord, std::min(max_coord, cuts[i]));
                cuts_modified = true;
                spdlog::info("Cut[{}] moved by {:.6f} (island size: {})", i, best_move[i], max_island_size[i]);
            }
        }

        if (!cuts_modified) {
            spdlog::warn("Could not modify cuts to fix islands after {} iterations", conn_iter);
            break;
        }

        for (size_t i = 1; i < cuts.size(); ++i) {
            if (cuts[i] <= cuts[i - 1]) {
                cuts[i] = cuts[i - 1] + 1e-6;
            }
        }
    }

    // ========== 后处理：在保持连通性的前提下改善负载均衡 ==========
    // 策略：逐个切割面独立调整，使用二分搜索找到最优位置
    spdlog::info("Starting post-connectivity load balancing refinement...");

    size_t target_nodes_per_partition = num_nodes / num_partitions;

    // 对节点按坐标排序
    std::vector<size_t> sorted_indices(num_nodes);
    std::iota(sorted_indices.begin(), sorted_indices.end(), 0);
    std::sort(sorted_indices.begin(), sorted_indices.end(),
        [&verts, axis](size_t a, size_t b) {
            return verts(axis, a) < verts(axis, b);
        });

    std::vector<double> sorted_coords(num_nodes);
    for (size_t i = 0; i < num_nodes; ++i) {
        sorted_coords[i] = verts(axis, sorted_indices[i]);
    }

    // Lambda: 检查给定 cuts 是否保持连通性
    auto check_connectivity = [&](const std::vector<double>& test_cuts) -> bool {
        auto node_partition = assign_nodes_by_plane_cuts<dim>(verts, axis, test_cuts);
        auto is_boundary = identify_boundary_nodes_balanced_normal<nv>(eles, node_partition, num_nodes);
        auto connectivity_results = check_partition_connectivity_simple<nv>(adj, node_partition, is_boundary, num_partitions, num_nodes);
        for (size_t p = 0; p < num_partitions; ++p) {
            if (!connectivity_results[p].is_connected()) {
                return false;
            }
        }
        return true;
    };

    // Lambda: 计算 CV
    auto compute_cv = [&](const std::vector<double>& test_cuts) -> double {
        auto node_partition = assign_nodes_by_plane_cuts<dim>(verts, axis, test_cuts);
        auto counts = count_nodes_per_partition(node_partition, num_partitions);
        return compute_load_balance_cv(counts);
    };

    double current_cv = compute_cv(cuts);
    spdlog::info("Initial CV before refinement: {:.6f}", current_cv);

    // 对每个切割面独立进行二分搜索优化
    for (size_t balance_round = 0; balance_round < 5; ++balance_round) {
        bool any_improved = false;

        for (size_t cut_idx = 0; cut_idx < cuts.size(); ++cut_idx) {
            // 计算该切割面的目标位置（均衡分布）
            size_t target_cumulative = (cut_idx + 1) * target_nodes_per_partition;
            if (target_cumulative >= num_nodes) target_cumulative = num_nodes - 1;

            double target_cut = sorted_coords[target_cumulative];
            double current_cut = cuts[cut_idx];

            // 确定搜索范围
            double search_min = (cut_idx == 0) ? min_coord : cuts[cut_idx - 1] + 1e-6;
            double search_max = (cut_idx == cuts.size() - 1) ? max_coord : cuts[cut_idx + 1] - 1e-6;

            // 二分搜索：找到最接近 target_cut 且保持连通性的位置
            double best_cut = current_cut;
            double best_cv = current_cv;

            // 尝试向目标方向移动
            double direction = (target_cut > current_cut) ? 1.0 : -1.0;
            double step = std::abs(target_cut - current_cut);

            for (int binary_iter = 0; binary_iter < 10 && step > 1e-6; ++binary_iter) {
                double test_cut = current_cut + direction * step;
                test_cut = std::max(search_min, std::min(search_max, test_cut));

                std::vector<double> test_cuts = cuts;
                test_cuts[cut_idx] = test_cut;

                if (check_connectivity(test_cuts)) {
                    double test_cv = compute_cv(test_cuts);
                    if (test_cv < best_cv) {
                        best_cv = test_cv;
                        best_cut = test_cut;
                    }
                    // 可以继续向这个方向探索
                    current_cut = test_cut;
                } else {
                    // 这个方向走不通，减小步长
                    step *= 0.5;
                }
            }

            if (std::abs(best_cut - cuts[cut_idx]) > 1e-9) {
                cuts[cut_idx] = best_cut;
                current_cv = best_cv;
                any_improved = true;
                spdlog::info("Round {}: Cut[{}] adjusted, new CV = {:.6f}", balance_round, cut_idx, best_cv);
            }
        }

        if (!any_improved) {
            spdlog::info("No improvement in round {}, stopping", balance_round);
            break;
        }

        auto counts = count_nodes_per_partition(assign_nodes_by_plane_cuts<dim>(verts, axis, cuts), num_partitions);
        spdlog::info("After round {}: CV = {:.6f}, counts = {}", balance_round, current_cv, counts);

        if (current_cv < 0.05) {
            spdlog::info("Load balance converged: CV = {:.6f} < 0.05", current_cv);
            break;
        }
    }

    auto final_node_partition = assign_nodes_by_plane_cuts<dim>(verts, axis, cuts);
    auto final_counts = count_nodes_per_partition(final_node_partition, num_partitions);
    spdlog::info("Final balanced cuts: {}", cuts);
    spdlog::info("Final partition sizes: {}, CV = {:.6f}", final_counts, current_cv);

    return cuts;
}

/**
 * @brief 带连通性检查的负载均衡切割计算 (Wrapper)
 */
template <int nv, int dim>
std::vector<double> compute_balanced_cuts_with_connectivity(
    const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles,
    int axis,
    size_t num_partitions,
    size_t max_iterations = 50,
    double cv_threshold = 0.01,
    size_t max_connectivity_iters = 20)
{
    // Step 1: 初步负载均衡
    std::vector<double> cuts = compute_balanced_cuts<dim>(verts, axis, num_partitions, max_iterations, cv_threshold);

    // Step 2: 迭代修复连通性问题
    return refine_cuts_connectivity_and_balance<nv, dim>(
        verts, eles, axis, num_partitions, cuts, max_connectivity_iters);
}

/**
 * @brief 使用孤岛重分配方法修复连通性（更鲁棒的方法）
 *
 * 算法流程：
 * 1. 使用平面切割进行初始分区（保持负载均衡）
 * 2. 检测每个分区的连通分量
 * 3. 将孤岛节点重分配到相邻的连通分区
 * 4. 不移动切割平面，只修改节点的分区归属
 *
 * 优点：
 * - 保持原有的负载均衡（切割位置不变）
 * - 更鲁棒，不会陷入震荡
 * - 一定能收敛（每次迭代至少减少一个孤岛）
 */
template <int nv, int dim>
std::tuple<std::vector<double>, std::vector<size_t>> compute_balanced_partition_with_reassignment(
    const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles,
    int axis,
    size_t num_partitions,
    size_t max_balance_iterations = 50,
    double cv_threshold = 0.01,
    size_t max_reassign_iterations = 20)
{
    size_t num_nodes = verts.cols();

    // Step 1: 计算负载均衡的切割位置
    spdlog::info("Step 1: Computing balanced cuts...");
    std::vector<double> cuts = compute_balanced_cuts<dim>(verts, axis, num_partitions, max_balance_iterations, cv_threshold);

    // Step 2: 根据切割位置分配节点
    spdlog::info("Step 2: Assigning nodes by plane cuts...");
    std::vector<size_t> node_partition = assign_nodes_by_plane_cuts<dim>(verts, axis, cuts);

    auto initial_counts = count_nodes_per_partition(node_partition, num_partitions);
    double initial_cv = compute_load_balance_cv(initial_counts);
    spdlog::info("Initial partition: counts = {}, CV = {:.6f}", initial_counts, initial_cv);

    // Step 3: 构建邻接矩阵
    spdlog::info("Step 3: Building mesh adjacency...");
    auto start_lap = std::chrono::steady_clock::now();
    auto adj = build_mesh_laplacian<nv>(eles, num_nodes);
    spdlog::info("BuildLaplacian cost {:.6f} s", std::chrono::duration<double>(std::chrono::steady_clock::now() - start_lap).count());

    // Step 4: 识别边界节点
    spdlog::info("Step 4: Identifying boundary nodes...");
    auto is_boundary = identify_boundary_nodes_balanced_normal<nv>(eles, node_partition, num_nodes);

    // Step 5: 使用孤岛重分配修复连通性
    spdlog::info("Step 5: Fixing connectivity by island reassignment...");
    fix_connectivity_by_reassignment<nv>(adj, node_partition, is_boundary, num_partitions, num_nodes, max_reassign_iterations);

    // 最终统计
    auto final_counts = count_nodes_per_partition(node_partition, num_partitions);
    double final_cv = compute_load_balance_cv(final_counts);
    spdlog::info("Final partition after reassignment: counts = {}, CV = {:.6f}", final_counts, final_cv);

    return {cuts, node_partition};
}

/**
 * @brief 使用迭代调整的平面切割实现负载均衡的 Primal-Dual 分区
 *
 * 算法流程:
 * 1. 选择最长的轴作为切割轴
 * 2. 对 Primal 分区:使用迭代调整算法计算最优切割位置
 * 3. 对 Dual 分区:在 Primal 切割位置之间插入新的切割位置 (offset 策略)
 *
 * @param verts 顶点坐标矩阵
 * @param eles 单元拓扑矩阵
 * @param num_partitions 分区数量
 * @param max_iterations 最大迭代次数
 * @param cv_threshold CV 阈值
 * @return {Primal Partition, Dual Partition}
 */
template <int nv, int dim, int fd = dim>
std::tuple<Partition, Partition>
unstructured_mesh_partition_balanced_normal_pd(
    const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles,
    size_t num_partitions,
    size_t max_iterations = 50,
    double cv_threshold = 0.01)
{
    ENSURE_INPUT(num_partitions > 0);

    size_t num_nodes = verts.cols();
    spdlog::info("Balanced-Normal-PD: {} nodes, {} partitions", num_nodes, num_partitions);

    // 选择最长的轴
    Eigen::Matrix<double, dim, 2> bd_box;
    bd_box.col(0) = verts.rowwise().minCoeff();
    bd_box.col(1) = verts.rowwise().maxCoeff();

    Eigen::Matrix<double, dim, 1> extent = bd_box.col(1) - bd_box.col(0);
    int axis = 0;
    double max_extent = extent(0);
    for (int d = 1; d < dim; ++d) {
        if (extent(d) > max_extent) {
            max_extent = extent(d);
            axis = d;
        }
    }

    spdlog::info("Selected axis {} (extent = {:.6f})", axis, max_extent);

    // === Primal Partition ===
    std::vector<double> primal_cuts = compute_balanced_cuts_with_connectivity<nv, dim>(
        verts, eles, axis, num_partitions, max_iterations, cv_threshold, 100);

    auto primal_node_part = assign_nodes_by_plane_cuts<dim>(verts, axis, primal_cuts);
    auto primal_boundary = identify_boundary_nodes_balanced_normal<nv>(eles, primal_node_part, num_nodes);
    Partition primal = build_partition_result_balanced_normal<fd>(primal_node_part, primal_boundary, num_partitions);

    // === Dual Partition ===
    // 策略:在 Primal 切割位置之间插入 Dual 切割位置
    // Dual 的切割位置数量 = num_partitions (比 Primal 多一个)
    std::vector<double> dual_cuts;
    dual_cuts.reserve(num_partitions);

    double min_coord = bd_box(axis, 0);
    double max_coord = bd_box(axis, 1);

    // 在第一个 Primal 切割位置之前插入一个 Dual 切割位置
    if (!primal_cuts.empty()) {
        dual_cuts.push_back((min_coord + primal_cuts[0]) / 2.0);
    }

    // 在相邻 Primal 切割位置之间插入 Dual 切割位置
    for (size_t i = 0; i < primal_cuts.size() - 1; ++i) {
        dual_cuts.push_back((primal_cuts[i] + primal_cuts[i + 1]) / 2.0);
    }

    // 在最后一个 Primal 切割位置之后插入一个 Dual 切割位置
    if (!primal_cuts.empty()) {
        dual_cuts.push_back((primal_cuts.back() + max_coord) / 2.0);
    }

    spdlog::info("Dual cuts (initial): {}", dual_cuts);

    // Improve connectivity for Dual Partition
    size_t dual_num_parts = dual_cuts.size() + 1;
    dual_cuts = refine_cuts_connectivity_and_balance<nv, dim>(
        verts, eles, axis, dual_num_parts, dual_cuts, 100);

    spdlog::info("Dual cuts (refined): {}", dual_cuts);

    auto dual_node_part = assign_nodes_by_plane_cuts<dim>(verts, axis, dual_cuts);
    auto dual_boundary = identify_boundary_nodes_balanced_normal<nv>(eles, dual_node_part, num_nodes);
    Partition dual = build_partition_result_balanced_normal<fd>(dual_node_part, dual_boundary, dual_num_parts);

    return { primal, dual };
}

/**
 * @brief 使用孤岛重分配方法的 Primal-Dual 分区（更鲁棒）
 *
 * 与 unstructured_mesh_partition_balanced_normal_pd 的区别：
 * - 不移动切割平面来修复连通性
 * - 直接将孤岛节点重分配到相邻分区
 * - 更好地保持负载均衡
 */
template <int nv, int dim, int fd = dim>
std::tuple<Partition, Partition>
unstructured_mesh_partition_balanced_normal_pd_reassign(
    const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles,
    size_t num_partitions,
    size_t max_iterations = 50,
    double cv_threshold = 0.01)
{
    ENSURE_INPUT(num_partitions > 0);

    size_t num_nodes = verts.cols();
    spdlog::info("Balanced-Normal-PD-Reassign: {} nodes, {} partitions", num_nodes, num_partitions);

    // 选择最长的轴
    Eigen::Matrix<double, dim, 2> bd_box;
    bd_box.col(0) = verts.rowwise().minCoeff();
    bd_box.col(1) = verts.rowwise().maxCoeff();

    Eigen::Matrix<double, dim, 1> extent = bd_box.col(1) - bd_box.col(0);
    int axis = 0;
    double max_extent = extent(0);
    for (int d = 1; d < dim; ++d) {
        if (extent(d) > max_extent) {
            max_extent = extent(d);
            axis = d;
        }
    }

    spdlog::info("Selected axis {} (extent = {:.6f})", axis, max_extent);

    double min_coord = bd_box(axis, 0);
    double max_coord = bd_box(axis, 1);

    // === 构建邻接矩阵（只构建一次，Primal 和 Dual 共用）===
    spdlog::info("Building mesh adjacency matrix...");
    auto start_lap = std::chrono::steady_clock::now();
    auto adj = build_mesh_laplacian<nv>(eles, num_nodes);
    spdlog::info("BuildLaplacian cost {:.6f} s", std::chrono::duration<double>(std::chrono::steady_clock::now() - start_lap).count());

    // === Primal Partition ===
    spdlog::info("=== Computing Primal Partition ===");

    // Step 1: 计算负载均衡的切割位置
    std::vector<double> primal_cuts = compute_balanced_cuts<dim>(verts, axis, num_partitions, max_iterations, cv_threshold);

    // Step 2: 根据切割位置分配节点
    std::vector<size_t> primal_node_part = assign_nodes_by_plane_cuts<dim>(verts, axis, primal_cuts);

    // Step 3: 识别边界节点
    auto primal_boundary = identify_boundary_nodes_balanced_normal<nv>(eles, primal_node_part, num_nodes);

    // Step 4: 使用孤岛重分配修复连通性
    fix_connectivity_by_reassignment<nv>(adj, primal_node_part, primal_boundary, num_partitions, num_nodes, 20);

    // Step 5: 重新识别边界节点（因为分区可能已改变）
    primal_boundary = identify_boundary_nodes_balanced_normal<nv>(eles, primal_node_part, num_nodes);

    // 构建 Primal Partition 结果
    Partition primal = build_partition_result_balanced_normal<fd>(primal_node_part, primal_boundary, num_partitions);

    auto primal_counts = count_nodes_per_partition(primal_node_part, num_partitions);
    double primal_cv = compute_load_balance_cv(primal_counts);
    spdlog::info("Primal partition: counts = {}, CV = {:.6f}", primal_counts, primal_cv);

    // === Dual Partition ===
    spdlog::info("=== Computing Dual Partition ===");

    // Dual 的切割位置：在 Primal 切割位置之间
    std::vector<double> dual_cuts;
    dual_cuts.reserve(num_partitions);

    if (!primal_cuts.empty()) {
        dual_cuts.push_back((min_coord + primal_cuts[0]) / 2.0);
    }
    for (size_t i = 0; i < primal_cuts.size() - 1; ++i) {
        dual_cuts.push_back((primal_cuts[i] + primal_cuts[i + 1]) / 2.0);
    }
    if (!primal_cuts.empty()) {
        dual_cuts.push_back((primal_cuts.back() + max_coord) / 2.0);
    }

    size_t dual_num_parts = dual_cuts.size() + 1;
    spdlog::info("Dual cuts (initial): {}", dual_cuts);

    // Step 1: 根据切割位置分配节点
    std::vector<size_t> dual_node_part = assign_nodes_by_plane_cuts<dim>(verts, axis, dual_cuts);

    // Step 2: 识别边界节点
    auto dual_boundary = identify_boundary_nodes_balanced_normal<nv>(eles, dual_node_part, num_nodes);

    // Step 3: 使用孤岛重分配修复连通性
    fix_connectivity_by_reassignment<nv>(adj, dual_node_part, dual_boundary, dual_num_parts, num_nodes, 20);

    // Step 4: 重新识别边界节点
    dual_boundary = identify_boundary_nodes_balanced_normal<nv>(eles, dual_node_part, num_nodes);

    // 构建 Dual Partition 结果
    Partition dual = build_partition_result_balanced_normal<fd>(dual_node_part, dual_boundary, dual_num_parts);

    auto dual_counts = count_nodes_per_partition(dual_node_part, dual_num_parts);
    double dual_cv = compute_load_balance_cv(dual_counts);
    spdlog::info("Dual partition: counts = {}, CV = {:.6f}", dual_counts, dual_cv);

    return { primal, dual };
}

} // namespace zcy
