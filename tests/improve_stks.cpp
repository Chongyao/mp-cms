#include "cms_components.hpp"
#include "cms_io.hpp"
#include "cms_partition.hpp"
#include "interface_modes.hpp"
#include "timer.hpp"
#include "Eigen_ext.hpp"
#include "STKS_local_update.hpp"
#include "save_spm.hpp"
#include <spdlog/spdlog.h>
#include <iostream>
#include <vector>
#include <algorithm>
#include <numeric>
#include <omp.h>
#include <filesystem>

using namespace zcy;

class FastReducedMatrixUpdater {
public:
    std::tuple<Eigen::SparseMatrix<double>, Eigen::SparseMatrix<double>>
    compute(const Eigen::SparseMatrix<double>& K,
            const Eigen::SparseMatrix<double>& M,
            const std::vector<Modes>& modes) 
    {
        m_K_reduced.setZero();
        m_M_reduced.setZero();
        
        size_t num_blocks = modes.size();
        std::vector<size_t> block_offsets(num_blocks + 1, 0);
        for (size_t i = 0; i < num_blocks; ++i) {
            block_offsets[i + 1] = block_offsets[i] + modes[i].modes.cols();
        }
        size_t reduceSize = block_offsets.back();

        int max_threads = omp_get_max_threads();
        std::vector<std::vector<Eigen::Triplet<double>>> local_tripletsK(max_threads);
        std::vector<std::vector<Eigen::Triplet<double>>> local_tripletsM(max_threads);

        #pragma omp parallel for schedule(dynamic)
        for (size_t i = 0; i < num_blocks; ++i) {
            int thread_id = omp_get_thread_num();
            for (size_t j = i; j < num_blocks; ++j) {
                const auto& modes_i = modes[i];
                const auto& modes_j = modes[j];

                size_t start_row = block_offsets[i];
                size_t start_col = block_offsets[j];
                int rows = modes_i.modes.cols();
                int cols = modes_j.modes.cols();

                if (i == j) {
                    if (!modes_i.null_vals()) {
                        for (int k = 0; k < rows; ++k) {
                            local_tripletsK[thread_id].emplace_back(start_row + k, start_col + k, modes_i.vals(k));
                            local_tripletsM[thread_id].emplace_back(start_row + k, start_col + k, 1.0);
                        }
                    } else {
                        auto K_ii = extractSparseBlock(K, modes_i.ids, modes_i.ids);
                        auto M_ii = extractSparseBlock(M, modes_i.ids, modes_i.ids);
                        
                        Eigen::MatrixXd K_tilde = modes_i.modes.transpose() * (K_ii * modes_i.modes);
                        Eigen::MatrixXd M_tilde = modes_i.modes.transpose() * (M_ii * modes_i.modes);

                        for (int r = 0; r < rows; ++r) {
                            for (int c = 0; c < cols; ++c) {
                                if (std::abs(K_tilde(r, c)) > 1e-16)
                                    local_tripletsK[thread_id].emplace_back(start_row + r, start_col + c, K_tilde(r, c));
                                if (std::abs(M_tilde(r, c)) > 1e-16)
                                    local_tripletsM[thread_id].emplace_back(start_row + r, start_col + c, M_tilde(r, c));
                            }
                        }
                    }
                    continue;
                }

                bool i_is_interior = !modes_i.null_vals();
                bool j_is_interior = !modes_j.null_vals();

                bool skip_K = (i_is_interior != j_is_interior);

                auto M_ij = extractSparseBlock(M, modes_i.ids, modes_j.ids);
                if (M_ij.nonZeros() > 0) {
                     Eigen::MatrixXd M_tilde = modes_i.modes.transpose() * (M_ij * modes_j.modes);
                     for (int r = 0; r < rows; ++r) {
                        for (int c = 0; c < cols; ++c) {
                            if (std::abs(M_tilde(r, c)) > 1e-16) {
                                local_tripletsM[thread_id].emplace_back(start_row + r, start_col + c, M_tilde(r, c));
                                local_tripletsM[thread_id].emplace_back(start_col + c, start_row + r, M_tilde(r, c));
                            }
                        }
                    }
                }

                if (!skip_K) {
                    auto K_ij = extractSparseBlock(K, modes_i.ids, modes_j.ids);
                    if (K_ij.nonZeros() > 0) {
                        Eigen::MatrixXd K_tilde = modes_i.modes.transpose() * (K_ij * modes_j.modes);
                        for (int r = 0; r < rows; ++r) {
                            for (int c = 0; c < cols; ++c) {
                                if (std::abs(K_tilde(r, c)) > 1e-16) {
                                    local_tripletsK[thread_id].emplace_back(start_row + r, start_col + c, K_tilde(r, c));
                                    local_tripletsK[thread_id].emplace_back(start_col + c, start_row + r, K_tilde(r, c));
                                }
                            }
                        }
                    }
                } 
            }
        }

        Eigen::SparseMatrix<double> K_red(reduceSize, reduceSize);
        Eigen::SparseMatrix<double> M_red(reduceSize, reduceSize);
        
        std::vector<Eigen::Triplet<double>> tripletsK, tripletsM;
        for(const auto& v : local_tripletsK) tripletsK.insert(tripletsK.end(), v.begin(), v.end());
        for(const auto& v : local_tripletsM) tripletsM.insert(tripletsM.end(), v.begin(), v.end());

        K_red.setFromTriplets(tripletsK.begin(), tripletsK.end());
        M_red.setFromTriplets(tripletsM.begin(), tripletsM.end());
        
        K_red.makeCompressed();
        M_red.makeCompressed();

        return {K_red, M_red};
    }

private:
    Eigen::SparseMatrix<double> m_K_reduced, m_M_reduced;
};

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0] << " <matrix_dir> <partition_dir> <interior_modes_dir>" << std::endl;
        return 1;
    }

    std::string matrix_dir = argv[1];
    std::string part_dir = argv[2];
    std::string interior_dir = argv[3];

    spdlog::set_level(spdlog::level::info);

    // 1. Load Global K, M
    Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> K_long, M_long;
    try {
        zcy::io::read_spm((matrix_dir + "/K_ele.csc").c_str(), K_long);
        zcy::io::read_spm((matrix_dir + "/M_ele.csc").c_str(), M_long);
    } catch (const std::exception& e) {
        spdlog::error("Failed to load matrices: {}", e.what());
        return 1;
    }

    spdlog::info("Converting matrices to 32-bit indices for fair comparison...");
    
    // Explicit copy with index conversion
    Eigen::SparseMatrix<double> K_converted = K_long.cast<double>(); 
    Eigen::SparseMatrix<double> M_converted = M_long.cast<double>();
    
    // Check if conversion preserved non-zeros
    if (K_converted.nonZeros() != K_long.nonZeros()) {
        spdlog::error("Matrix conversion failed! NNZ mismatch.");
        return 1;
    }
    
    // Use K_converted (int indices) for rest
    auto& K_use = K_converted;
    auto& M_use = M_converted;

    // 2. Load Partitions & Modes (Simplified loading for test)
    std::vector<std::string> p_names, d_names;
    for(const auto& entry : std::filesystem::directory_iterator(part_dir)) {
        std::string path = entry.path().string();
        if(path.find("_p.partition") != std::string::npos) p_names.push_back(path);
        if(path.find("_d.partition") != std::string::npos) d_names.push_back(path);
    }
    std::sort(p_names.begin(), p_names.end());
    std::sort(d_names.begin(), d_names.end());

    if(p_names.empty()) { spdlog::error("No partitions found"); return 1; }

    std::vector<cms_partition> parts;
    for(const auto& p : p_names) parts.push_back(read_partition(p));
    for(const auto& d : d_names) parts.push_back(read_partition(d));
    
    for(auto& p : parts) p.set_blockwise_boundary(K_long); // Partition needs K for boundary. Use original K_long to be safe? 
    // Partition uses K for connectivity check. K_long is safer if Partition uses size_t.

    auto interior_modes = read_all_modes(interior_dir);
    
    // Assign IDs to interior modes using partitions
    size_t int_idx = 0;
    for (size_t pid = 0; pid < parts.size(); ++pid) {
        const auto& p = parts[pid];
        size_t num_subs = p.offset.size() - 2; // Last one is boundary
        for (size_t sid = 0; sid < num_subs; ++sid) {
            if (int_idx >= interior_modes.size()) break;
            
            // Extract global IDs for this substructure's interior
            size_t start = p.offset[sid];
            size_t end = p.offset[sid+1];
            std::vector<size_t> ids;
            ids.reserve(end - start);
            for(size_t k=start; k<end; ++k) ids.push_back(p.order[k]);
            
            interior_modes[int_idx].ids = std::move(ids);
            int_idx++;
        }
    }

    auto iMs = generate_interface_modes_input(parts, interior_modes);
    solve_boundary_modes_grouped(iMs, K_long); // Solver needs K
    auto interface_modes = couple_interface_mdoes(iMs);

    std::vector<Modes> all_modes;
    for(const auto& m : interior_modes) all_modes.push_back(m);
    for(const auto& m : interface_modes) all_modes.push_back(m);

    spdlog::info("Total Mode Blocks: {}", all_modes.size());

    // 3. Baseline: Original STKS
    ReducedMatrixUpdater baseline_updater;
    std::vector<bool> is_dirty(all_modes.size(), true);
    
    spdlog::info(">>> Running Baseline STKS Assembly...");
    zcy::TIMING::TIC("Baseline STKS");
    auto [K_base, M_base] = baseline_updater.compute(K_use, M_use, all_modes, is_dirty);
    double t_base = zcy::TIMING::TOC("Baseline STKS");
    spdlog::info("Baseline Time: {:.4f} s, NNZ(K): {}", t_base, K_base.nonZeros());

    // 4. Fast STKS
    FastReducedMatrixUpdater fast_updater;
    
    spdlog::info(">>> Running Fast STKS Assembly...");
    zcy::TIMING::TIC("Fast STKS");
    auto [K_fast, M_fast] = fast_updater.compute(K_use, M_use, all_modes);
    double t_fast = zcy::TIMING::TOC("Fast STKS");
    spdlog::info("Fast Time: {:.4f} s, NNZ(K): {}", t_fast, K_fast.nonZeros());
    
    spdlog::info("Speedup: {:.2f}x", t_base / t_fast);
    spdlog::info("Sparsity Improvement: {:.2f}% fewer non-zeros", 100.0 * (1.0 - (double)K_fast.nonZeros()/K_base.nonZeros()));

    // 4.5 Check Matrix Error (K_base vs K_fast)
    // The difference arises because we dropped terms that should theoretically be zero.
    // This metric confirms how "small" those dropped terms actually were.
    spdlog::info("Calculating Matrix Differences...");
    Eigen::SparseMatrix<double> K_diff = K_base - K_fast;
    Eigen::SparseMatrix<double> M_diff = M_base - M_fast;
    
    double k_diff_norm = K_diff.norm();
    double k_base_norm = K_base.norm();
    double m_diff_norm = M_diff.norm();
    double m_base_norm = M_base.norm();

    spdlog::info("STKS Stiffness Error (||K_base - K_fast||_F): {:.6e}", k_diff_norm);
    spdlog::info("STKS Stiffness Relative Error: {:.6e}", k_diff_norm / k_base_norm);
    spdlog::info("STKS Mass Error (||M_base - M_fast||_F): {:.6e}", m_diff_norm);

    // 5. Compare Eigenvalues
    auto solve_eig = [](const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M) {
        Eigen::VectorXd vals;
        Eigen::MatrixXd vecs;
        double t_solve, mu=0, sigma=0;
        solve_reduced_system_with_regularization_opt(K, M, 10, 1e-6, vals, vecs, t_solve, mu, sigma);
        return vals;
    };

    // spdlog::info("Solving Baseline Eigenvalues...");
    // Eigen::VectorXd evals_base = solve_eig(K_base, M_base);
    
    spdlog::info("Solving Fast Eigenvalues...");
    Eigen::VectorXd evals_fast = solve_eig(K_fast, M_fast);

    // Ground Truth from pdcms-origin.log (Global/Full CMS Result)
    std::vector<double> ground_truth = {
        0.568413, 4.17539, 6.08155, 6.47336, 9.72866, 
        12.6582, 14.1853, 16.1703, 17.0642, 19.6633
    };

    spdlog::info("--- Comparison with Ground Truth (First 10 Eigenvalues) ---");
    spdlog::info("{:<5} {:<15} {:<15} {:<15}", "Idx", "Truth", "Fast", "Diff");
    double max_diff = 0.0;
    for(int i=0; i< std::min((long)10, (long)evals_fast.size()); ++i) {
        double diff = std::abs(ground_truth[i] - evals_fast(i));
        max_diff = std::max(max_diff, diff);
        spdlog::info("{:<5} {:<15.6f} {:<15.6f} {:<15.1e}", i, ground_truth[i], evals_fast(i), diff);
    }
    
    if(max_diff < 1e-4) {
        spdlog::info("SUCCESS: Accuracy check passed. Max Diff: {:.1e}", max_diff);
    } else {
        spdlog::error("FAILURE: Accuracy check failed. Max Diff: {:.1e}", max_diff);
    }

    return 0;
}
