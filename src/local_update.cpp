#include "local_update.hpp"
#include "Eigen_ext.hpp"
#include <Eigen/CholmodSupport>
#include <fmt/ranges.h>
#include <map>
#include <numeric>
#include <set>
#include <spdlog/spdlog.h>
#include <stdexcept>
#include <unordered_map>
#include <vector>
namespace zcy {

void find_sub_4_update(
    const std::vector<size_t>& order_origin, const std::vector<size_t>& offset_origin,
    const std::vector<size_t>& order_new, const std::vector<size_t>& offset_new,
    const std::vector<int>& ids_remain, // New -> Old
    std::vector<cms_res_map>& submaps,
    std::vector<size_t>& sub4up_ids)
{
    submaps.clear();
    sub4up_ids.clear();

    if (order_new.size() % ids_remain.size() != 0) {
        throw std::runtime_error(fmt::format("ids_remain size = {}, order_new size = {}, can not be divided.", ids_remain.size(), order_new.size()));
    }
    // fd: degrees of freedom per node
    int fd = order_new.size() / ids_remain.size();
    size_t origin_nv = order_origin.size() / fd;

    std::vector<long int> old2new(origin_nv, -1);
    for (size_t new_id = 0; new_id < ids_remain.size(); ++new_id) {
        int old_id = ids_remain[new_id];
        if (old_id != -1) {
            if (static_cast<size_t>(old_id) < origin_nv) {
                old2new[old_id] = new_id;
            } else {
                throw std::runtime_error(fmt::format("Index out of bounds: old_id {} >= origin_nv {}", old_id, origin_nv));
            }
        }
    }

    size_t num_subs_origin = offset_origin.size() - 2;
    size_t num_subs_new = offset_new.size() - 2;

    if (num_subs_new != num_subs_origin) {
        throw std::runtime_error(fmt::format("number of substructures of origin mesh {} does not eqaul to new {}", num_subs_origin, num_subs_new));
    }

    for (size_t sub_id = 0; sub_id < num_subs_origin; ++sub_id) {
        size_t nv_of_sub = offset_origin[sub_id + 1] - offset_origin[sub_id];
        std::span<const size_t> substructure(order_origin.data() + offset_origin[sub_id], nv_of_sub);
        size_t nv_of_sub_new = offset_new[sub_id + 1] - offset_new[sub_id];

        if (nv_of_sub_new != nv_of_sub) {
            sub4up_ids.push_back(sub_id);
            continue;
        }

        bool is_dirty = false;

        std::unordered_map<size_t, size_t> new_gl_id_2_origin_lc_id;
        new_gl_id_2_origin_lc_id.reserve(nv_of_sub);

        // --- Loop 1: Build Map (Origin -> New) ---
        for (size_t lc_id = 0; lc_id < substructure.size(); ++lc_id) {
            size_t origin_dof_id = substructure[lc_id];

            // [FIX 1] 将 DOF ID 转换为 Node ID 和 Component Offset
            size_t origin_node_id = origin_dof_id / fd;
            size_t component = origin_dof_id % fd;

            // [FIX 2] 使用 Node ID 查表
            long int new_node_id = old2new[origin_node_id];

            if (new_node_id == -1) { // Node deleted
                sub4up_ids.push_back(sub_id);
                is_dirty = true;
                break;
            }

            // [FIX 3] 重组为新的 Global DOF ID 作为 Map 的 Key
            // 假设新旧网格的自由度排布规则一致（block 形式或 interleaved 形式，这里假设 order 数组已经是展开的 DOF）
            size_t new_gl_dof_id = (new_node_id * fd) + component;

            new_gl_id_2_origin_lc_id[new_gl_dof_id] = lc_id;
        }

        if (is_dirty) {
            continue;
        }

        // --- Loop 2: Check Match (New -> Origin) ---
        std::span<const size_t> substructure_new(order_new.data() + offset_new[sub_id], nv_of_sub_new);
        cms_res_map submap;
        submap.new_sub_id = sub_id;
        submap.old_sub_id = sub_id;
        submap.idmap.resize(substructure.size());
        submap.direct_copy = true;

        for (size_t new_lc_id = 0; new_lc_id < substructure_new.size(); ++new_lc_id) {
            size_t new_gl_dof_id = substructure_new[new_lc_id]; // 这里取出的是 DOF ID

            auto it = new_gl_id_2_origin_lc_id.find(new_gl_dof_id); // 现在 Key 也是 DOF ID 了，可以匹配

            if (it == new_gl_id_2_origin_lc_id.end()) { // does not match
                sub4up_ids.push_back(sub_id);
                is_dirty = true;
                break;
            } else {
                size_t old_lc_id = it->second;
                submap.idmap[new_lc_id] = old_lc_id;
                if (submap.direct_copy && (new_lc_id != old_lc_id)) {
                    submap.direct_copy = false;
                }
            }
        }

        if (is_dirty) {
            continue; // 这里不需要再 push_back，因为上面 break 前已经 push 过了
        } else {
            submaps.push_back(std::move(submap));
        }
    }
}

void find_interface_modes_4_update_and_reorder(
    std::vector<interfaceModes>& iMs,
    const std::vector<int>& ids_remain,
    const std::vector<size_t>& primal_sub4up_ids,
    const std::vector<size_t>& dual_sub4up_ids,
    std::vector<size_t>& interface_modes_4up_ids, int fd)
{
    interface_modes_4up_ids.clear();
    interface_modes_4up_ids.reserve(iMs.size() / 2);

    // [新增] 自动推断每个节点的自由度数量 (fd)
    // 注意：这里假设 iMs 非空且包含有效数据来推断，或者通过外部传入。
    // 为了稳健，最好从系统传入 fd。这里我们尝试推断，或者假设 fd=3 (如果是3D问题)。
    // *更好的方式是作为参数传入 int fd*。
    // 这里假设通过 ids_remain 和 iMs 的某种关系，但通常建议显式传入。
    // 假设：我们无法直接从 ids_remain 推断 fd，除非知道总 DOF 数。
    // 补救：观察 iMs 中的 ids 最大值和 ids_remain 的关系，或者硬编码/参数化。
    // **强烈建议将 fd 作为参数传入函数**。
    // 下面代码假设 fd = 3，请根据实际情况修改或传入参数！
    // int fd = 3;

    // Step A: 构建 Old ID -> New ID 的高效查找表 (Node Level)
    int max_old_id = -1;
    for (int old_id : ids_remain) {
        max_old_id = std::max(max_old_id, old_id);
    }

    std::vector<int> old2new(max_old_id + 1, -1);
    for (size_t new_id = 0; new_id < ids_remain.size(); ++new_id) {
        int old_id = ids_remain[new_id];
        if (old_id != -1) {
            old2new[old_id] = static_cast<int>(new_id);
        }
    }

    // Step B: 构建 Dirty 标记 (同原代码)
    size_t max_sub_id = 0;
    if (!primal_sub4up_ids.empty()) {
        max_sub_id = std::max(max_sub_id, *std::max_element(primal_sub4up_ids.begin(), primal_sub4up_ids.end()));
    }
    if (!dual_sub4up_ids.empty()) {
        max_sub_id = std::max(max_sub_id, *std::max_element(dual_sub4up_ids.begin(), dual_sub4up_ids.end()));
    }

    std::vector<uint8_t> primal_dirty(max_sub_id + 1, 0);
    std::vector<uint8_t> dual_dirty(max_sub_id + 1, 0);

    for (size_t id : primal_sub4up_ids) {
        primal_dirty[id] = 1;
    }
    for (size_t id : dual_sub4up_ids) {
        dual_dirty[id] = 1;
    }

    auto is_sub_dirty = [&](size_t part_id, size_t sub_id) -> bool {
        if (part_id == 0)
            return (sub_id < primal_dirty.size() && primal_dirty[sub_id]);
        else
            return (sub_id < dual_dirty.size() && dual_dirty[sub_id]);
    };

    // Step C: 遍历并处理
    for (size_t i = 0; i < iMs.size(); ++i) {
        auto& mode = iMs[i];

        if (is_sub_dirty(mode.excitation_partition_id_, mode.excitation_substructure_id_) || is_sub_dirty(mode.response_partition_id, mode.response_substructure_id)) {
            interface_modes_4up_ids.push_back(i);
            continue;
        }

        bool nodes_intact = true;

        // [Fix Logic] Helper lambda to update DOF IDs
        auto update_dof_ids = [&](std::vector<size_t>& ids) -> bool {
            for (size_t& id : ids) {
                size_t old_dof = id;
                size_t old_node = old_dof / fd; // Convert DOF -> Node
                size_t comp = old_dof % fd; // Component (x, y, z)

                if (old_node >= old2new.size() || old2new[old_node] == -1) {
                    return false; // Node deleted
                }

                int new_node = old2new[old_node];
                id = static_cast<size_t>(new_node) * fd + comp; // Reconstruct New DOF
            }
            return true;
        };

        // 更新 Inner IDs
        if (!update_dof_ids(mode.inner_ids_)) {
            interface_modes_4up_ids.push_back(i);
            continue;
        }

        // 更新 Boundary IDs
        if (!update_dof_ids(mode.boundary_ids_)) {
            interface_modes_4up_ids.push_back(i);
            // 注意：这里不用 continue，因为已经是最后一步，但加上逻辑更清晰
        }
    }
}

void update_interface_modes(const std::vector<size_t>& iMs_4up_ids, std::vector<interfaceModes>& origin_iMs, const cms_partition& new_primal_part, const cms_partition& new_dual_part, const std::vector<Modes>& interior_modes, const Eigen::SparseMatrix<double>& K)
{
    size_t num_primal_subs = new_primal_part.offset.size() - 2;
    for (const auto& id : iMs_4up_ids) {
        auto& iM = origin_iMs[id];
        const auto& exc_part = (iM.excitation_partition_id_ == 0) ? new_primal_part : new_dual_part;
        const auto& res_part = (iM.response_partition_id == 0) ? new_primal_part : new_dual_part;

        size_t exc_start = exc_part.offset[iM.excitation_substructure_id_];
        size_t exc_count = exc_part.offset[iM.excitation_substructure_id_ + 1] - exc_start;
        std::span<const size_t> es(exc_part.order.data() + exc_start, exc_count);
        size_t res_start = res_part.offset[iM.response_substructure_id];
        size_t res_count = res_part.offset[iM.response_substructure_id + 1] - res_start;
        std::span<const size_t> rs(res_part.order.data() + res_start, res_count);
        iM.inner_ids_.assign(rs.begin(), rs.end());
        const auto& rs_bd = res_part.blkwise_bd[iM.response_substructure_id];
        std::unordered_set<size_t> rs_bd_set(rs_bd.begin(), rs_bd.end());
        iM.boundary_ids_.clear();
        std::vector<size_t> bd_ids_in_es;
        bd_ids_in_es.reserve(rs_bd.size());
        for (size_t j = 0; j < es.size(); ++j) {
            size_t dof_id = es[j];
            if (rs_bd_set.count(dof_id)) { // C++20 contains, C++17 count
                bd_ids_in_es.push_back(j);
                iM.boundary_ids_.push_back(dof_id);
            }
        }

        size_t modes_idx = 0;
        if (iM.excitation_partition_id_ == 0) {
            modes_idx = iM.excitation_substructure_id_;
        } else {
            modes_idx = num_primal_subs + iM.excitation_substructure_id_;
        }

        iM.bnd_field_ = interior_modes[modes_idx].modes(bd_ids_in_es, Eigen::all);
    }

    // Optimization: Group interface modes by response substructure to reuse Cholmod factorization
    // Key: (response_partition_id, response_substructure_id) -> list of iMs indices
    std::map<std::pair<size_t, size_t>, std::vector<size_t>> response_groups;
    for (const auto& id : iMs_4up_ids) {
        const auto& iM = origin_iMs[id];
        auto key = std::make_pair(iM.response_partition_id, iM.response_substructure_id);
        response_groups[key].push_back(id);
    }

    // Process each group with shared Cholmod factorization
    std::vector<std::pair<std::pair<size_t, size_t>, std::vector<size_t>>> group_list(response_groups.begin(), response_groups.end());

#pragma omp parallel for schedule(dynamic)
    for (size_t g = 0; g < group_list.size(); ++g) {
        const auto& [key, indices] = group_list[g];
        if (indices.empty()) continue;

        // All modes in this group share the same inner_ids
        const auto& first_iM = origin_iMs[indices[0]];
        const auto& inner = first_iM.inner_ids_;

        // Factorize K_ii once for this group
        auto K_ii = Eigen::indexingSparseMatrix<Eigen::ColMajor, 1>(K, inner);
        Eigen::CholmodSupernodalLLT<Eigen::SparseMatrix<double>> chol(K_ii);

        // Process each interface mode in this group
        for (size_t id : indices) {
            auto& input = origin_iMs[id];
            auto Kib = extractSparseBlock<Eigen::ColMajor>(K, inner, input.boundary_ids_);
            Eigen::MatrixXd Kib_bnd = -Kib * input.bnd_field_;
            Eigen::MatrixXd xi = chol.solve(Kib_bnd);
            Eigen::MatrixXd modes(inner.size() + input.boundary_ids_.size(), input.bnd_field_.cols());
            modes.topRows(inner.size()) = xi;
            modes.bottomRows(input.boundary_ids_.size()) = input.bnd_field_;
            input.bnd_field_ = std::move(modes);
        }
    }
}

std::vector<Modes> couple_interface_modes_mark_dirty(
    const std::vector<interfaceModes>& decoupled_modes,
    const std::optional<std::vector<size_t>>& excitation_partitions, std::vector<size_t>& is_dirty) // In/Out Parameter
{
    // -------------------------------------------------------------
    // 1. 预处理 Dirty 标记 (Input Handling)
    // -------------------------------------------------------------
    // 将输入的 dirty indices 转换为 boolean lookup table，实现 O(1) 查询
    // is_dm_dirty[i] == true 表示 decoupled_modes[i] 是脏的
    std::vector<bool> is_dm_dirty(decoupled_modes.size(), false);
    for (size_t id : is_dirty) {
        if (id < is_dm_dirty.size()) {
            is_dm_dirty[id] = true;
        }
    }

    // 准备收集输出的 Dirty Indices
    std::vector<size_t> coupled_dirty_indices;

    std::vector<Modes> coupled_modes;

    // -------------------------------------------------------------
    // 2. 分组 (Grouping)
    // -------------------------------------------------------------
    // Key: <Excitation Partition, Excitation Substruct, Response Partition>
    // Value: List of indices in 'decoupled_modes'
    std::map<std::tuple<size_t, size_t, size_t>, std::vector<size_t>> excitation_to_decoupled_modes;

    for (size_t i = 0; i < decoupled_modes.size(); ++i) {
        const auto& im = decoupled_modes[i];
        excitation_to_decoupled_modes[{
                                          im.excitation_partition_id_,
                                          im.excitation_substructure_id_,
                                          im.response_partition_id }]
            .push_back(i);
    }

    std::set<size_t> eps_pool;
    if (excitation_partitions.has_value()) {
        eps_pool.insert(excitation_partitions.value().begin(), excitation_partitions.value().end());
    }

    // -------------------------------------------------------------
    // 3. 合并与构建 (Merging)
    // -------------------------------------------------------------
    for (const auto& [key, dms] : excitation_to_decoupled_modes) {
        // 过滤：如果指定了 excitation_partitions 且当前 key 不在其中，则跳过
        if (excitation_partitions.has_value() && !eps_pool.contains(std::get<0>(key))) {
            continue;
        }

        // --- 逻辑添加：检查当前组是否Dirty ---
        // 规则：只要组成它的任意一个 decoupled mode 是脏的，这个 coupled mode 就是脏的
        bool current_is_dirty = false;
        for (auto dm_id : dms) {
            if (is_dm_dirty[dm_id]) {
                current_is_dirty = true;
                break;
            }
        }

        Modes cm;
        cm.ids.clear();

        // --- 统计 DOF 和 处理边界去重 ---
        std::set<size_t> bd_set;
        // bd_2_lcid: Global Node ID -> { Decoupled Mode Index, Local Boundary Index }
        std::unordered_map<size_t, std::pair<size_t, size_t>> bd_2_lcid;

        size_t num_dof = 0;
        // 假设同一组内的模态数量必须一致 (列数一致)
        if (dms.empty())
            continue;
        size_t num_modes = decoupled_modes[dms[0]].bnd_field_.cols();

        for (auto dm_id : dms) {
            const auto& dm = decoupled_modes[dm_id];

            if (static_cast<size_t>(dm.bnd_field_.cols()) != num_modes) {
                throw std::runtime_error("modes number are not the same when merging interface modes!");
            }

            // 收集边界节点 (自动去重)
            for (size_t i = 0; i < dm.boundary_ids_.size(); ++i) {
                size_t global_id = dm.boundary_ids_[i];
                bd_set.insert(global_id);
                // 记录数据来源：第一次出现该边界点时，记录它在哪一个 dm 的哪个位置
                if (bd_2_lcid.find(global_id) == bd_2_lcid.end()) {
                    bd_2_lcid[global_id] = { dm_id, i };
                }
            }
            num_dof += dm.inner_ids_.size();
        }
        num_dof += bd_set.size();

        // --- 填充数据 ---
        cm.ids.reserve(num_dof);
        cm.modes.resize(num_dof, num_modes);

        size_t offset = 0;

        // 1. 填充内部节点 (Inner DOFs)
        for (auto dm_id : dms) {
            const auto& dm = decoupled_modes[dm_id];
            cm.ids.insert(cm.ids.end(), dm.inner_ids_.begin(), dm.inner_ids_.end());

            // 直接块拷贝
            cm.modes.middleRows(offset, dm.inner_ids_.size()) = dm.bnd_field_.topRows(dm.inner_ids_.size());
            offset += dm.inner_ids_.size();
        }

        // 2. 填充边界节点 (Boundary DOFs)
        cm.ids.insert(cm.ids.end(), bd_set.begin(), bd_set.end());
        for (auto bd_id : bd_set) {
            auto [dm_id, local_id] = bd_2_lcid[bd_id];
            const auto& dm = decoupled_modes[dm_id];
            // 边界数据在 bnd_field_ 中的位置通常在 inner 之后
            cm.modes.row(offset++) = dm.bnd_field_.row(dm.inner_ids_.size() + local_id);
        }

        // --- 排序与重排 (Reordering) ---
        // 为了保证矩阵稀疏结构的一致性，通常需要按 Global ID 排序
        std::vector<size_t> order(cm.ids.size());
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            return cm.ids[a] < cm.ids[b];
        });

        // 重排 Matrix Rows
        // 注意：Eigen 3.4+ 支持 modes(indices, all)，如果是旧版本需要 loop
        cm.modes = cm.modes(order, Eigen::all).eval();

        // 重排 IDs Vector
        // 修复原代码问题：直接操作 std::vector 避免 Eigen::VectorX<size_t> 的类型问题
        std::vector<size_t> sorted_ids(cm.ids.size());
        for (size_t k = 0; k < order.size(); ++k) {
            sorted_ids[k] = cm.ids[order[k]];
        }
        cm.ids = std::move(sorted_ids);

        // --- 记录 Output Dirty ---
        if (current_is_dirty) {
            // 当前 coupled_modes 即将 push 一个新元素，其索引为 coupled_modes.size()
            coupled_dirty_indices.push_back(coupled_modes.size());
        }

        coupled_modes.push_back(std::move(cm));
    }

    // -------------------------------------------------------------
    // 4. 更新输出参数 (Output Handling)
    // -------------------------------------------------------------
    is_dirty = std::move(coupled_dirty_indices);

    return coupled_modes;
}

} // namespace zcy
