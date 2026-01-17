#pragma once
#include "cms_partition.hpp"
#include <Eigen/Core>
#include <vector>
#include <map>
#include <algorithm>
#include <spdlog/spdlog.h>

namespace zcy {

inline cms_partition create_partition_from_field(
    const Eigen::VectorXi& field, 
    int num_dofs_per_node = 3) 
{
    // field[i] is the substructure ID for node i. -1 means interface.
    long n_nodes = field.size();
    
    // 1. Count substructures
    int max_id = field.maxCoeff();
    if (max_id < 0) {
        spdlog::warn("Field contains only negative values (interface only?). Max ID: {}", max_id);
        max_id = -1;
    }
    
    int num_substructures = max_id + 1;
    
    std::vector<std::vector<size_t>> substructures(num_substructures);
    std::vector<size_t> interface_nodes;
    interface_nodes.reserve(n_nodes / 10); // heuristic

    for (long i = 0; i < n_nodes; ++i) {
        int pid = field(i);
        if (pid >= 0) {
            if (pid >= num_substructures) {
                // This implies IDs are not contiguous or max_id changed? 
                // Since we set num_sub = max_id + 1, this branch fits only if logic error
                continue; 
            }
            substructures[pid].push_back(i);
        } else {
            interface_nodes.push_back(i);
        }
    }
    
    // 2. Build order and offset
    std::vector<size_t> order;
    std::vector<size_t> offset;
    order.reserve(n_nodes * num_dofs_per_node);
    offset.push_back(0);
    
    // Add substructure DOFs
    for (int s = 0; s < num_substructures; ++s) {
        // Sort nodes within substructure to keep consistent order (e.g. increasing node ID)
        // This is important for matrix block extraction consistency
        std::sort(substructures[s].begin(), substructures[s].end()); 
        
        for (size_t node_idx : substructures[s]) {
            for (int d = 0; d < num_dofs_per_node; ++d) {
                order.push_back(node_idx * num_dofs_per_node + d);
            }
        }
        offset.push_back(order.size());
    }
    
    // Add interface DOFs (last block)
    std::sort(interface_nodes.begin(), interface_nodes.end());
    for (size_t node_idx : interface_nodes) {
        for (int d = 0; d < num_dofs_per_node; ++d) {
            order.push_back(node_idx * num_dofs_per_node + d);
        }
    }
    offset.push_back(order.size());
    
    spdlog::info("Partition created: {} substructures, {} interface nodes", 
                 num_substructures, interface_nodes.size());
                 
    return cms_partition(order, offset);
}

}
