#pragma once
#include "interface_modes.hpp"
#include <vector>
namespace zcy {
struct cms_res_map {
    size_t old_sub_id;
    size_t new_sub_id;
    // vecs_new = vecs_old(idmap, Eigen::all)
    std::vector<size_t> idmap;
    bool direct_copy;
};

/**
 * @brief 寻找可以直接复用旧结果的子结构
 * * @param order_full 旧网格的节点顺序
 * @param offset_full 旧网格的偏移量 (大小为 num_old_subs + 2)
 * @param order_new 新网格的节点顺序
 * @param offset_new 新网格的偏移量 (大小为 num_new_subs + 2)
 * @param ids_remain 映射表: ids_remain[new_node_id] = old_node_id (若为 -1 表示新增节点)
 * @param submaps [输出] 可复用的子结构映射信息
 * @param sub4up_ids [输出] 需要更新(重算)的子结构 ID 列表
 */
void find_sub_4_update(
    const std::vector<size_t>& order_origin, const std::vector<size_t>& offset_origin,
    const std::vector<size_t>& order_new, const std::vector<size_t>& offset_new,
    const std::vector<int>& ids_remain,
    std::vector<cms_res_map>& submaps,
    std::vector<size_t>& sub4up_ids);

void find_interface_modes_4_update_and_reorder(
    std::vector<interfaceModes>& iMs,
    const std::vector<int>& ids_remain,
    const std::vector<size_t>& primal_sub4up_ids,
    const std::vector<size_t>& dual_sub4up_ids,
    std::vector<size_t>& interface_modes_4up_ids, int fd);

void update_interface_modes(const std::vector<size_t>& iMs_4up_ids, std::vector<interfaceModes>& origin_iMs, const cms_partition& new_primal_part, const cms_partition& new_dual_part, const std::vector<Modes>& all_interior_modes, const Eigen::SparseMatrix<double>& K);
std::vector<Modes> couple_interface_modes_mark_dirty(
    const std::vector<interfaceModes>& decoupled_modes,
    const std::optional<std::vector<size_t>>& excitation_partitions, std::vector<size_t>& is_dirty);
}
