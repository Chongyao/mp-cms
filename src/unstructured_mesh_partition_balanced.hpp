#pragma once
#include "macro.h"
#include <Eigen/Core>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fmt/ranges.h>
#include <map>
#include <numeric>
#include <set>
#include <spdlog/spdlog.h>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace zcy {

using Partition = std::tuple<std::vector<size_t>, std::vector<size_t>>;

template <int dim>
std::vector<double> compute_quantile_splits(
    const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    const std::vector<size_t>& sorted_indices,
    int axis,
    size_t num_splits)
{
    std::vector<double> splits;
    splits.reserve(num_splits);

    size_t n = sorted_indices.size();
    for (size_t i = 1; i <= num_splits; ++i) {
        size_t split_pos = (i * n) / (num_splits + 1);
        if (split_pos >= n) {
            split_pos = n - 1;
        }

        double coord_left = verts(axis, sorted_indices[split_pos - 1]);
        double coord_right = verts(axis, sorted_indices[split_pos]);
        splits.push_back((coord_left + coord_right) / 2.0);
    }

    return splits;
}

template <int dim>
std::vector<size_t> assign_nodes_to_partitions(
    const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    int axis,
    const std::vector<double>& splits)
{
    size_t num_nodes = verts.cols();
    std::vector<size_t> node_partition(num_nodes);

#pragma omp parallel for default(none) shared(verts, splits, node_partition, axis, num_nodes)
    for (size_t i = 0; i < num_nodes; ++i) {
        double coord = verts(axis, i);
        auto it = std::upper_bound(splits.begin(), splits.end(), coord);
        node_partition[i] = static_cast<size_t>(std::distance(splits.begin(), it));
    }

    return node_partition;
}

template <int nv>
std::vector<bool> identify_boundary_nodes(
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles,
    const std::vector<size_t>& node_partition,
    size_t num_nodes)
{
    std::vector<bool> is_boundary(num_nodes, false);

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

        size_t max_part = first_part;
        for (int lv = 1; lv < nv; ++lv) {
            max_part = std::max(max_part, node_partition[eles(lv, ec)]);
        }

        for (int lv = 0; lv < nv; ++lv) {
            size_t vid = eles(lv, ec);
            if (node_partition[vid] != max_part) {
                is_boundary[vid] = true;
            }
        }
    }

    return is_boundary;
}

template <int fd>
Partition build_partition_result(
    const std::vector<size_t>& node_partition,
    const std::vector<bool>& is_boundary,
    size_t num_partitions)
{
    size_t num_nodes = node_partition.size();

    std::vector<std::vector<size_t>> partitioned_dofs(num_partitions);
    std::vector<size_t> boundary_dofs;

    for (size_t i = 0; i < num_nodes; ++i) {
        if (is_boundary[i]) {
            for (int d = 0; d < fd; ++d) {
                boundary_dofs.push_back((i * static_cast<size_t>(fd)) + static_cast<size_t>(d));
            }
        } else {
            for (int d = 0; d < fd; ++d) {
                partitioned_dofs[node_partition[i]].push_back((i * static_cast<size_t>(fd)) + static_cast<size_t>(d));
            }
        }
    }

    std::vector<size_t> order;
    order.reserve(num_nodes * static_cast<size_t>(fd));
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

    for (size_t i = 0; i < offset.size() - 1; ++i) {
        std::sort(order.begin() + static_cast<std::ptrdiff_t>(offset[i]),
            order.begin() + static_cast<std::ptrdiff_t>(offset[i + 1]));
    }

    spdlog::info("Partition(balanced) interior blocks: {}, nodes: {}, fd: {}, interior dofs: {}, boundary dofs: {}",
        num_partitions, num_nodes, fd, interior_dofs, boundary_dofs.size());

    return { order, offset };
}

template <int nv, int dim, int fd = dim>
std::tuple<Partition, Partition>
unstructured_mesh_partition_balanced_pd_a(
    const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles,
    size_t num_partitions,
    int axis)
{
    ENSURE_INPUT(num_partitions > 0);
    ENSURE_INPUT(axis >= 0 && axis < dim);

    size_t num_nodes = verts.cols();
    spdlog::info("Balanced-PD Option A: {} nodes, {} partitions, axis={}", num_nodes, num_partitions, axis);

    std::vector<size_t> sorted_indices(num_nodes);
    std::iota(sorted_indices.begin(), sorted_indices.end(), 0);
    std::sort(sorted_indices.begin(), sorted_indices.end(),
        [&verts, axis](size_t a, size_t b) {
            return verts(axis, a) < verts(axis, b);
        });

    std::vector<double> primal_splits = compute_quantile_splits<dim>(
        verts, sorted_indices, axis, num_partitions - 1);

    spdlog::info("Primal splits: {}", primal_splits);

    auto primal_node_part = assign_nodes_to_partitions<dim>(verts, axis, primal_splits);
    auto primal_boundary = identify_boundary_nodes<nv>(eles, primal_node_part, num_nodes);
    Partition primal = build_partition_result<fd>(primal_node_part, primal_boundary, num_partitions);

    size_t nodes_per_part = num_nodes / num_partitions;
    size_t half_offset = nodes_per_part / 2;

    std::vector<double> dual_splits;
    dual_splits.reserve(num_partitions);

    if (half_offset > 0 && half_offset < num_nodes) {
        double coord_left = verts(axis, sorted_indices[half_offset - 1]);
        double coord_right = verts(axis, sorted_indices[half_offset]);
        dual_splits.push_back((coord_left + coord_right) / 2.0);
    }

    for (size_t i = 0; i < num_partitions - 1; ++i) {
        size_t base_pos = ((i + 1) * num_nodes) / num_partitions;
        size_t shifted_pos = base_pos + half_offset;
        if (shifted_pos >= num_nodes) {
            break;
        }

        double coord_left = verts(axis, sorted_indices[shifted_pos - 1]);
        double coord_right = verts(axis, sorted_indices[shifted_pos]);
        dual_splits.push_back((coord_left + coord_right) / 2.0);
    }

    spdlog::info("Dual splits (Option A): {}", dual_splits);

    size_t dual_num_parts = dual_splits.size() + 1;
    auto dual_node_part = assign_nodes_to_partitions<dim>(verts, axis, dual_splits);
    auto dual_boundary = identify_boundary_nodes<nv>(eles, dual_node_part, num_nodes);
    Partition dual = build_partition_result<fd>(dual_node_part, dual_boundary, dual_num_parts);

    return { primal, dual };
}

template <int nv, int dim, int fd = dim>
std::tuple<Partition, Partition>
unstructured_mesh_partition_balanced_pd_c(
    const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles,
    size_t num_partitions,
    int axis)
{
    ENSURE_INPUT(num_partitions > 0);
    ENSURE_INPUT(axis >= 0 && axis < dim);

    size_t num_nodes = verts.cols();
    spdlog::info("Balanced-PD Option C: {} nodes, {} partitions, axis={}", num_nodes, num_partitions, axis);

    std::vector<size_t> sorted_indices(num_nodes);
    std::iota(sorted_indices.begin(), sorted_indices.end(), 0);
    std::sort(sorted_indices.begin(), sorted_indices.end(),
        [&verts, axis](size_t a, size_t b) {
            return verts(axis, a) < verts(axis, b);
        });

    size_t num_groups = 2 * num_partitions;
    std::vector<double> all_splits = compute_quantile_splits<dim>(
        verts, sorted_indices, axis, num_groups - 1);

    spdlog::info("All {} splits: {}", all_splits.size(), all_splits);

    std::vector<double> primal_splits;
    primal_splits.reserve(num_partitions - 1);
    for (size_t i = 1; i < all_splits.size(); i += 2) {
        primal_splits.push_back(all_splits[i]);
    }

    spdlog::info("Primal splits (odd indices): {}", primal_splits);

    auto primal_node_part = assign_nodes_to_partitions<dim>(verts, axis, primal_splits);
    auto primal_boundary = identify_boundary_nodes<nv>(eles, primal_node_part, num_nodes);
    Partition primal = build_partition_result<fd>(primal_node_part, primal_boundary, num_partitions);

    std::vector<double> dual_splits;
    dual_splits.reserve(num_partitions);
    for (size_t i = 0; i < all_splits.size(); i += 2) {
        dual_splits.push_back(all_splits[i]);
    }

    spdlog::info("Dual splits (even indices): {}", dual_splits);

    size_t dual_num_parts = dual_splits.size() + 1;
    auto dual_node_part = assign_nodes_to_partitions<dim>(verts, axis, dual_splits);
    auto dual_boundary = identify_boundary_nodes<nv>(eles, dual_node_part, num_nodes);
    Partition dual = build_partition_result<fd>(dual_node_part, dual_boundary, dual_num_parts);

    return { primal, dual };
}

}
