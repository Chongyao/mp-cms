#pragma once
#include <Eigen/Sparse>
#include <spdlog/spdlog.h>
#include <unordered_set>
#include <vector>

namespace zcy {

struct TopologyCheckResult {
    bool all_connected = true;
    std::vector<size_t> num_components_per_substructure;
    std::vector<std::vector<std::vector<size_t>>> substructure_components;
};

template <int fd = 3>
TopologyCheckResult check_partition_connectivity(
    const Eigen::SparseMatrix<double>& K,
    const std::vector<size_t>& order,
    const std::vector<size_t>& offset)
{
    TopologyCheckResult result;
    size_t num_substructures = offset.size() - 2;

    result.num_components_per_substructure.resize(num_substructures);
    result.substructure_components.resize(num_substructures);
    result.all_connected = true;

    std::vector<int> order_int(order.size());
    std::transform(order.begin(), order.end(), order_int.begin(),
        [](size_t val) { return static_cast<int>(val); });

    Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic> permute_mat(
        Eigen::Map<const Eigen::VectorXi>(order_int.data(),
            static_cast<Eigen::Index>(order_int.size())));

    Eigen::SparseMatrix<double> K_perm(K.rows(), K.cols());
    K_perm = K.twistedBy(permute_mat.transpose());

    for (size_t sub_id = 0; sub_id < num_substructures; ++sub_id) {
        size_t block_start = offset[sub_id];
        size_t block_end = offset[sub_id + 1];
        size_t block_size = block_end - block_start;

        if (block_size == 0) {
            result.num_components_per_substructure[sub_id] = 0;
            continue;
        }

        std::unordered_set<size_t> visited;
        std::vector<std::vector<size_t>> components;

        for (size_t local_dof = 0; local_dof < block_size; ++local_dof) {
            size_t node_id = local_dof / fd;
            if (visited.count(node_id)) {
                continue;
            }

            std::vector<size_t> component;
            std::vector<size_t> stack;
            stack.push_back(node_id);
            visited.insert(node_id);

            while (!stack.empty()) {
                size_t current_node = stack.back();
                stack.pop_back();
                component.push_back(current_node);

                for (int d = 0; d < fd; ++d) {
                    size_t current_dof = block_start + (current_node * fd) + d;

                    for (Eigen::SparseMatrix<double>::InnerIterator it(K_perm, static_cast<Eigen::Index>(current_dof)); it; ++it) {
                        size_t neighbor_dof = static_cast<size_t>(it.index());

                        if (neighbor_dof >= block_start && neighbor_dof < block_end) {
                            size_t neighbor_node = (neighbor_dof - block_start) / fd;

                            if (!visited.count(neighbor_node)) {
                                visited.insert(neighbor_node);
                                stack.push_back(neighbor_node);
                            }
                        }
                    }
                }
            }

            components.push_back(component);
        }

        result.num_components_per_substructure[sub_id] = components.size();
        result.substructure_components[sub_id] = components;

        if (components.size() > 1) {
            result.all_connected = false;

            spdlog::warn("Substructure {} has {} disconnected components:", sub_id, components.size());
            for (size_t comp_id = 0; comp_id < components.size(); ++comp_id) {
                spdlog::warn("  Component {}: {} nodes", comp_id, components[comp_id].size());
            }
        }
    }

    return result;
}

inline bool is_block_diagonal(
    const Eigen::SparseMatrix<double>& K_perm,
    const std::vector<size_t>& offset,
    double tolerance = 1e-10)
{
    size_t num_blocks = offset.size() - 2;
    bool is_diagonal = true;

    for (size_t block_id = 0; block_id < num_blocks; ++block_id) {
        size_t block_start = offset[block_id];
        size_t block_end = offset[block_id + 1];

        for (size_t row = block_start; row < block_end; ++row) {
            for (Eigen::SparseMatrix<double>::InnerIterator it(K_perm, static_cast<Eigen::Index>(row)); it; ++it) {
                size_t col = static_cast<size_t>(it.index());

                if (col >= offset.back()) {
                    continue;
                }

                bool in_same_block = (col >= block_start && col < block_end);
                bool in_boundary = (col >= offset[offset.size() - 2]);

                if (!in_same_block && !in_boundary && std::abs(it.value()) > tolerance) {
                    spdlog::warn("Non-zero off-diagonal block element found:");
                    spdlog::warn("  Substructure {}: row {}, col {}, value {}",
                        block_id, row, col, it.value());
                    is_diagonal = false;
                }
            }
        }
    }

    return is_diagonal;
}

}
