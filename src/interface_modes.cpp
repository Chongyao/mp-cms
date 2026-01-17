#include "interface_modes.hpp"
#include "eig.hpp"
#include "cms_partition.hpp"
#include "Eigen_ext.hpp"
#include "tools.hpp"
#include <Eigen/CholmodSupport>
#include <Eigen/SparseCore>
#include <algorithm>
#include <numeric>
#include <omp.h>
#include <set>
#include <vector>
#include <map>
#include <fmt/format.h>
#include <spdlog/spdlog.h>

namespace zcy {

Eigen::MatrixXd solve_rhs_chunked(
    Eigen::CholmodSupernodalLLT<Eigen::SparseMatrix<double>>& solver,
    const Eigen::MatrixXd& B,
    size_t num_chunks)
{
    size_t nrhs = B.cols();
    Eigen::MatrixXd X = Eigen::MatrixXd::Zero(B.rows(), nrhs);

    if (nrhs == 0 || num_chunks == 0) {
        return X;
    }

    num_chunks = std::min(num_chunks, nrhs);
    size_t chunk_size = nrhs / num_chunks;

#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < num_chunks; ++i) {
        size_t col_start = i * chunk_size;
        size_t col_size = (i == num_chunks - 1) ? (nrhs - col_start) : chunk_size;
        if (col_size > 0) {
            X.middleCols(col_start, col_size) = solver.solve(B.middleCols(col_start, col_size));
        }
    }

    return X;
}

std::vector<interfaceModes> generate_interface_modes_input(const std::vector<cms_partition>& partitions, const std::vector<std::vector<Eigen::MatrixXd>>& modes)
{
    if (partitions.size() != modes.size()) {
        throw std::runtime_error(fmt::format("partitions size {} is not equal to modes size {}!", partitions.size(), modes.size()));
    }
    for (const auto& p : partitions) {
        if (p.blkwise_bd.empty()) {
            throw std::runtime_error("partitions blkwise_bd is empty, please call set_blockwise_boundary first!");
        }
    }
    std::vector<interfaceModes> inputs;
    for (size_t pid = 0; pid < partitions.size(); ++pid) {
        const auto& p = partitions[pid];
        for (size_t blk_p = 0; blk_p < p.offset.size() - 2; ++blk_p) {
            const auto& sub_bd = p.blkwise_bd[blk_p];
            std::span<const size_t> inner_ids_p(p.order.data() + p.offset[blk_p], p.order.data() + p.offset[blk_p + 1]);
            const std::unordered_set<size_t> sub_bd_set(sub_bd.begin(), sub_bd.end());

            for (size_t p2id = 0; p2id < partitions.size(); ++p2id) {
                const auto& p2 = partitions[p2id];
                if (pid == p2id) {
                    continue;
                }
                for (size_t blk2_i = 0; blk2_i < p2.offset.size() - 2; ++blk2_i) {
                    std::span<const size_t> inner_ids_p2(p2.order.data() + p2.offset[blk2_i], p2.order.data() + p2.offset[blk2_i + 1]);
                    std::vector<size_t> bd_ids_in_p2;
                    std::vector<size_t> intersection;
                    for (size_t j = 0; j < inner_ids_p2.size(); ++j) {
                        if (sub_bd_set.contains(inner_ids_p2[j])) {
                            bd_ids_in_p2.push_back(j);
                            intersection.push_back(inner_ids_p2[j]);
                        }
                    }
                    if (!bd_ids_in_p2.empty()) {
                        interfaceModes input;

                        input.boundary_ids_ = intersection;
                        input.inner_ids_ = std::vector<size_t>(inner_ids_p.begin(), inner_ids_p.end());
                        input.bnd_field_ = modes[p2id][blk2_i](bd_ids_in_p2, Eigen::all);
                        input.excitation_partition_id_ = p2id;
                        input.excitation_substructure_id_ = blk2_i;
                        input.response_substructure_id = blk_p;
                        input.response_partition_id = pid;
                        inputs.push_back(input);
                    }
                }
            }
        }
    }
    return inputs;
}

std::vector<interfaceModes> generate_interface_modes_input(const std::vector<cms_partition>& partitions, const std::vector<Modes>& modes)
{
    std::vector<std::vector<Eigen::MatrixXd>> mode_matrices(partitions.size());
    size_t cnt = 0;
    for (size_t i = 0; i < partitions.size(); i++) {
        size_t num_subs = partitions[i].offset.size() - 2;
        mode_matrices[i].resize(num_subs);
        for (size_t j = 0; j < num_subs; j++) {
            mode_matrices[i][j] = modes[cnt++].modes;
        }
    }
    return generate_interface_modes_input(partitions, mode_matrices);
}

Eigen::MatrixXd solve_boundary_modes(const std::vector<size_t>& inner, const std::vector<size_t>& boundary, const Eigen::SparseMatrix<double>& K, const Eigen::MatrixXd& bnd_field)
{
    auto K_ii = Eigen::indexingSparseMatrix<Eigen::ColMajor, 1>(K, inner);
    auto Kib = extractSparseBlock<Eigen::ColMajor>(K, inner, boundary);
    Eigen::MatrixXd Kib_bnd = -Kib * bnd_field;
    Eigen::CholmodSupernodalLLT<Eigen::SparseMatrix<double>> chol(K_ii);
    Eigen::MatrixXd xi = chol.solve(Kib_bnd);
    Eigen::MatrixXd modes(inner.size() + boundary.size(), bnd_field.cols());
    modes.topRows(inner.size()) = xi;
    modes.bottomRows(boundary.size()) = bnd_field;
    return modes;
}

std::vector<Modes> couple_interface_mdoes(const std::vector<interfaceModes>& decoupled_modes, const std::optional<std::vector<size_t>>& excitation_partitions)
{
    std::vector<Modes> coupled_modes;
    std::map<std::tuple<size_t, size_t, size_t>, std::vector<size_t>> excitation_to_decoupled_modes;
    for (size_t i = 0; i < decoupled_modes.size(); ++i) {
        const auto& im = decoupled_modes[i];
        excitation_to_decoupled_modes[{ im.excitation_partition_id_, im.excitation_substructure_id_, im.response_partition_id }].push_back(i);
    }
    std::set<size_t> eps_pool;
    if (excitation_partitions.has_value()) {
        eps_pool.insert(excitation_partitions.value().begin(), excitation_partitions.value().end());
    }
    for (const auto& [key, dms] : excitation_to_decoupled_modes) {
        if (excitation_partitions.has_value() && !eps_pool.contains(std::get<0>(key))) {
            continue;
        }

        Modes cm;
        cm.ids.clear();

        std::set<size_t> bd_set;
        std::unordered_map<size_t, std::pair<size_t, size_t>> bd_2_lcid;
        size_t num_dof = 0;
        size_t num_modes = decoupled_modes[dms[0]].bnd_field_.cols();
        for (auto dm_id : dms) {
            const auto& dm = decoupled_modes[dm_id];
            if (num_modes != dm.bnd_field_.cols()) {
                throw std::runtime_error("modes number are not the same when merging interface modes!");
            }
            bd_set.insert(dm.boundary_ids_.begin(), dm.boundary_ids_.end());
            for (size_t i = 0; i < dm.boundary_ids_.size(); ++i) {
                if (!bd_2_lcid.contains(dm.boundary_ids_[i])) {
                    bd_2_lcid[dm.boundary_ids_[i]] = { dm_id, i };
                }
            }
            num_dof += dm.inner_ids_.size();
        }
        num_dof += bd_set.size();
        cm.ids.reserve(num_dof);
        cm.modes.resize(num_dof, num_modes);
        size_t offset = 0;
        for (auto dm_id : dms) {
            const auto& dm = decoupled_modes[dm_id];
            cm.ids.insert(cm.ids.end(), dm.inner_ids_.begin(), dm.inner_ids_.end());
            cm.modes.middleRows(offset, dm.inner_ids_.size()) = dm.bnd_field_.topRows(dm.inner_ids_.size());
            offset += dm.inner_ids_.size();
        }
        cm.ids.insert(cm.ids.end(), bd_set.begin(), bd_set.end());
        for (auto bd_id : bd_set) {
            auto [dm_id, local_id] = bd_2_lcid[bd_id];
            const auto& dm = decoupled_modes[dm_id];
            cm.modes.row(offset++) = dm.bnd_field_.row(dm.inner_ids_.size() + local_id);
        }

        std::vector<size_t> order(cm.ids.size());
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return cm.ids[a] < cm.ids[b]; });
        cm.modes = cm.modes(order, Eigen::all).eval();
        Eigen::Map<Eigen::VectorX<size_t>> ids_map(cm.ids.data(), cm.ids.size());
        ids_map = ids_map(order).eval();

        coupled_modes.push_back(cm);
    }
    return coupled_modes;
}

void solve_boundary_modes_grouped(std::vector<interfaceModes>& iMs, const Eigen::SparseMatrix<double>& K)
{
    solve_boundary_modes_grouped_chunked(iMs, K, omp_get_max_threads());
}

void solve_boundary_modes_grouped_chunked(std::vector<interfaceModes>& iMs, const Eigen::SparseMatrix<double>& K, size_t num_chunks)
{
    std::map<std::pair<size_t, size_t>, std::vector<size_t>> groups;
    for (size_t i = 0; i < iMs.size(); ++i) {
        groups[{ iMs[i].response_partition_id, iMs[i].response_substructure_id }].push_back(i);
    }

    std::vector<std::pair<std::pair<size_t, size_t>, std::vector<size_t>>> group_vec(groups.begin(), groups.end());

#pragma omp parallel for schedule(dynamic)
    for (size_t g = 0; g < group_vec.size(); ++g) {
        const auto& indices = group_vec[g].second;
        if (indices.empty())
            continue;

        const auto& first = iMs[indices[0]];
        const auto& inner = first.inner_ids_;

        auto K_ii = Eigen::indexingSparseMatrix<Eigen::ColMajor, 1>(K, inner);
        Eigen::CholmodSupernodalLLT<Eigen::SparseMatrix<double>> chol(K_ii);

        if (chol.info() != Eigen::Success) {
            spdlog::error("Factorization failed for response sub {} part {}", first.response_substructure_id, first.response_partition_id);
            continue;
        }

        size_t total_cols = 0;
        std::vector<Eigen::MatrixXd> rhs_blocks;
        rhs_blocks.reserve(indices.size());

        for (size_t idx : indices) {
            const auto& input = iMs[idx];
            auto Kib = extractSparseBlock<Eigen::ColMajor>(K, inner, input.boundary_ids_);
            rhs_blocks.push_back(-Kib * input.bnd_field_);
            total_cols += rhs_blocks.back().cols();
        }

        Eigen::MatrixXd All_RHS(inner.size(), total_cols);
        size_t col_offset = 0;
        for (const auto& block : rhs_blocks) {
            All_RHS.middleCols(col_offset, block.cols()) = block;
            col_offset += block.cols();
        }

        Eigen::MatrixXd All_Xi = solve_rhs_chunked(chol, All_RHS, num_chunks);

        if (const char* env_p = std::getenv("CHECK_INTERFACE_MODES")) {
            spdlog::info("Verifying Interface Mode Equilibrium (Group {})...", g);
            Eigen::MatrixXd Residual = K_ii * All_Xi;
            Residual -= All_RHS;
            double error_norm = Residual.norm() / All_RHS.norm();
            if (error_norm > 1e-5) {
                spdlog::error("Interface Mode Equilibrium Check FAILED! Relative Residual: {}", error_norm);
            } else {
                spdlog::info("Interface Mode Equilibrium Check PASSED. Relative Residual: {}", error_norm);
            }
        }

        col_offset = 0;
        for (size_t idx : indices) {
            auto& input = iMs[idx];
            size_t ncols = input.bnd_field_.cols();
            
            Eigen::MatrixXd xi = All_Xi.middleCols(col_offset, ncols);
            col_offset += ncols;

            Eigen::MatrixXd modes(inner.size() + input.boundary_ids_.size(), ncols);
            modes.topRows(inner.size()) = xi;
            modes.bottomRows(input.boundary_ids_.size()) = input.bnd_field_;

            if (const char* env_p = std::getenv("CHECK_INTERFACE_MODES")) {
                 std::vector<size_t> full_indices = inner;
                 full_indices.insert(full_indices.end(), input.boundary_ids_.begin(), input.boundary_ids_.end());
                 
                 auto K_sub = extractSparseBlock<Eigen::ColMajor>(K, full_indices, full_indices);
                 Eigen::MatrixXd K_times_modes = K_sub * modes;
                 
                 Eigen::MatrixXd interior_force = K_times_modes.topRows(inner.size());
                 double force_norm = interior_force.norm();
                 double modes_norm = modes.norm();
                 
                 if (force_norm > 1e-5 * modes_norm && modes_norm > 1e-10) { 
                      spdlog::error("Stiffness Projection Check FAILED for mode {}! Interior Force Norm: {}", idx, force_norm);
                 } else {
                      spdlog::info("Stiffness Projection Check PASSED for mode {}. Interior Force Norm: {}", idx, force_norm);
                 }
            }

            input.bnd_field_ = std::move(modes);
        }
    }
}

}
