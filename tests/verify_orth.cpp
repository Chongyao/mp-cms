#include "cms_components.hpp"
#include "cms_io.hpp"
#include "cms_partition.hpp"
#include "interface_modes.hpp"
#include "save_spm.hpp"
#include "timer.hpp"
#include <spdlog/spdlog.h>
#include "Eigen_ext.hpp"
#include <tuple>
#include <algorithm>
#include <iostream>
#include <vector>
#include <filesystem>
#include <numeric>
#include <omp.h>
#include <map>
#include <set>
#include <Eigen/Sparse>

using namespace zcy;

void verify_global_orthogonality(
    const std::vector<Modes>& interface_modes, 
    const std::vector<interfaceModes>& decoupled_modes,
    const std::vector<std::vector<Eigen::MatrixXd>>& interior_modes_data, 
    const Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t>& K, 
    const std::vector<cms_partition>& partitions) 
{
    if (!std::getenv("CHECK_INTERFACE_MODES")) return;
    spdlog::info("Verifying Global Orthogonality (S_I^T * K * S_b == 0) per Partition...");

    std::map<std::tuple<size_t, size_t, size_t>, std::vector<size_t>> groups;
    for (size_t i = 0; i < decoupled_modes.size(); ++i) {
        const auto& im = decoupled_modes[i];
        groups[{ im.excitation_partition_id_, im.excitation_substructure_id_, im.response_partition_id }].push_back(i);
    }

    std::map<size_t, std::vector<size_t>> modes_by_resp_part;
    size_t cm_idx = 0;
    for (auto it = groups.begin(); it != groups.end(); ++it, ++cm_idx) {
        if (cm_idx >= interface_modes.size()) break;
        auto [ex_p, ex_s, resp_p] = it->first;
        modes_by_resp_part[resp_p].push_back(cm_idx);
    }

    for (size_t target_pid = 0; target_pid < partitions.size(); ++target_pid) {
        spdlog::info("--- Verifying Partition {} ---", target_pid);
        const auto& p = partitions[target_pid];
        
        size_t interior_modes_count = 0;
        const auto& modes_vec = interior_modes_data[target_pid];
        for(const auto& m : modes_vec) interior_modes_count += m.cols();
        
        std::vector<Eigen::Triplet<double>> triplets_SI;
        size_t col_idx = 0;
        
        for(size_t sub_id = 0; sub_id < modes_vec.size(); ++sub_id) {
            const auto& modes = modes_vec[sub_id]; 
            size_t start = p.offset[sub_id];
            
            for(int j=0; j<modes.cols(); ++j) {
                for(int i=0; i<modes.rows(); ++i) {
                    double val = modes(i, j);
                    if(std::abs(val) > 1e-14) {
                        size_t global_row = p.order[start + i];
                        triplets_SI.emplace_back(global_row, col_idx + j, val);
                    }
                }
            }
            col_idx += modes.cols();
        }
        
        Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> S_I(K.rows(), interior_modes_count);
        S_I.setFromTriplets(triplets_SI.begin(), triplets_SI.end());
        
        const auto& relevant_cm_indices = modes_by_resp_part[target_pid];
        size_t total_interface_modes = 0;
        for(size_t idx : relevant_cm_indices) {
             total_interface_modes += interface_modes[idx].modes.cols();
        }
        
        spdlog::info("  Constructed S_I (Part {}): {} x {}, NNZ: {}", target_pid, S_I.rows(), S_I.cols(), S_I.nonZeros());
        spdlog::info("  Constructing S_b (Part {}): {} modes from {} coupled sets", target_pid, total_interface_modes, relevant_cm_indices.size());

        std::vector<Eigen::Triplet<double>> triplets_Sb;
        size_t sb_col_idx = 0;
        for(size_t idx : relevant_cm_indices) {
            const auto& cm = interface_modes[idx];
            for(int j=0; j<cm.modes.cols(); ++j) {
                for(int i=0; i<cm.modes.rows(); ++i) {
                    double val = cm.modes(i, j);
                    if(std::abs(val) > 1e-14) {
                        triplets_Sb.emplace_back(cm.ids[i], sb_col_idx + j, val);
                    }
                }
            }
            sb_col_idx += cm.modes.cols();
        }
        
        Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> S_b(K.rows(), total_interface_modes);
        if (total_interface_modes > 0) {
            S_b.setFromTriplets(triplets_Sb.begin(), triplets_Sb.end());
        }

        spdlog::info("  Computing product S_I^T * K * S_b...");
        if (S_b.cols() == 0) {
             spdlog::info("  No interface modes for Partition {}. Skipping check.", target_pid);
             continue;
        }

        Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> K_Sb = K * S_b;
        Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> H = S_I.transpose() * K_Sb;
        
        double h_norm = H.norm();
        
        spdlog::info("  Orthogonality Check Result (Part {}): || S_I^T * K * S_b ||_F = {:.5e}", target_pid, h_norm);
        
        if (h_norm < 1e-4) {
             spdlog::info("  Partition {} Orthogonality Check PASSED.", target_pid);
        } else {
             spdlog::error("  Partition {} Orthogonality Check FAILED!", target_pid);
             double max_val = 0;
             for (int k=0; k<H.outerSize(); ++k)
                 for (Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t>::InnerIterator it(H,k); it; ++it)
                     max_val = std::max(max_val, std::abs(it.value()));
             spdlog::error("  Max Element in Cross-Term Matrix: {:.5e}", max_val);
        }
    }
}

void debug_coupled_modes(
    const std::vector<Modes>& coupled_modes, 
    const std::vector<interfaceModes>& decoupled_modes,
    const std::vector<cms_partition>& partitions,
    const Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t>& K) 
{
    spdlog::info("Debugging Coupled Modes construction...");

    std::map<std::tuple<size_t, size_t, size_t>, std::vector<size_t>> groups;
    for (size_t i = 0; i < decoupled_modes.size(); ++i) {
        const auto& im = decoupled_modes[i];
        groups[{ im.excitation_partition_id_, im.excitation_substructure_id_, im.response_partition_id }].push_back(i);
    }

    std::map<size_t, std::vector<size_t>> modes_by_resp_part;
    
    size_t cm_idx = 0;
    for (auto it = groups.begin(); it != groups.end(); ++it, ++cm_idx) {
        if (cm_idx >= coupled_modes.size()) break;
        auto [ex_p, ex_s, resp_p] = it->first;
        modes_by_resp_part[resp_p].push_back(cm_idx);
    }
    
    for (auto const& [resp_p, cm_indices] : modes_by_resp_part) {
         spdlog::info("Verifying Aggregated Interface Modes for Response Partition {}", resp_p);
         
         const auto& partition = partitions[resp_p];
         std::vector<size_t> interior_dofs;
         for(size_t i = 0; i < partition.offset.size() - 2; ++i) {
             size_t start = partition.offset[i];
             size_t end = partition.offset[i+1];
             for(size_t k = start; k < end; ++k) {
                 interior_dofs.push_back(partition.order[k]);
             }
         }
         
         std::set<size_t> involved_dofs_set;
         size_t total_cols = 0;
         for(size_t idx : cm_indices) {
             const auto& cm = coupled_modes[idx];
             involved_dofs_set.insert(cm.ids.begin(), cm.ids.end());
             total_cols += cm.modes.cols();
         }
         std::vector<size_t> involved_dofs(involved_dofs_set.begin(), involved_dofs_set.end());
         std::sort(involved_dofs.begin(), involved_dofs.end()); 
         
         std::unordered_map<size_t, size_t> global_to_local_S;
         for(size_t i=0; i<involved_dofs.size(); ++i) global_to_local_S[involved_dofs[i]] = i;
         
         Eigen::MatrixXd S_part = Eigen::MatrixXd::Zero(involved_dofs.size(), total_cols);
         size_t current_col = 0;
         for(size_t idx : cm_indices) {
             const auto& cm = coupled_modes[idx];
             size_t n_cols = cm.modes.cols();
             
             for(size_t r=0; r<cm.ids.size(); ++r) {
                 size_t global_id = cm.ids[r];
                 size_t local_row = global_to_local_S[global_id];
                 S_part.block(local_row, current_col, 1, n_cols) = cm.modes.row(r);
             }
             current_col += n_cols;
         }
         
         auto K_check = extractSparseBlock<Eigen::ColMajor>(K, interior_dofs, involved_dofs);
         
         Eigen::MatrixXd F = K_check * S_part;
         
         double F_norm = F.norm();
         double S_norm = S_part.norm();
         double relative_error = (S_norm > 1e-10) ? (F_norm / S_norm) : F_norm;
         
         if (relative_error > 1e-6) {
              spdlog::error("  Aggregated Check FAILED for Partition {}! Norm Ratio: {:.2e} (F_norm: {:.2e}, S_norm: {:.2e})", resp_p, relative_error, F_norm, S_norm);
         } else {
              spdlog::info("  Aggregated Check PASSED for Partition {}. Norm Ratio: {:.2e}", resp_p, relative_error);
         }
    }
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0] << " <matrix_dir> <partition_dir> <interior_modes_dir>" << std::endl;
        return 1;
    }

    std::string matrix_dir = argv[1];
    std::string part_dir = argv[2];
    std::string interior_dir = argv[3];

    spdlog::set_level(spdlog::level::info);

    Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> K;
    try {
        zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>((matrix_dir + "/K_ele.csc").c_str(), K);
    } catch (const std::exception& e) {
        spdlog::error("Failed to load matrix: {}", e.what());
        return 1;
    }

    std::string primal_path = part_dir + "/Partition_1_4_1_p.partition";
    std::string dual_path = part_dir + "/Partition_1_4_1_d.partition";
    
    cms_partition primal_part = read_partition(primal_path);
    cms_partition dual_part = read_partition(dual_path);
    primal_part.set_blockwise_boundary(K);
    dual_part.set_blockwise_boundary(K);

    auto interior_modes = read_all_modes(interior_dir);

    auto iMs = generate_interface_modes_input({primal_part, dual_part}, interior_modes);
    solve_boundary_modes_grouped(iMs, K);
    auto interface_modes = couple_interface_mdoes(iMs);

    debug_coupled_modes(interface_modes, iMs, {primal_part, dual_part}, K);
    
    std::vector<std::vector<Eigen::MatrixXd>> mode_matrices(2); 
    size_t cnt = 0;
    for (size_t i = 0; i < 2; i++) {
        size_t num_subs = (i==0 ? primal_part : dual_part).offset.size() - 2;
        mode_matrices[i].resize(num_subs);
        for (size_t j = 0; j < num_subs; j++) {
            mode_matrices[i][j] = interior_modes[cnt++].modes;
        }
    }

    verify_global_orthogonality(interface_modes, iMs, mode_matrices, K, {primal_part, dual_part});

    return 0;
}
