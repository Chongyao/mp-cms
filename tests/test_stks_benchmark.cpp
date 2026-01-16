#include "eigen_solver/STKS_local_update.hpp"
#include "eigen_solver/cms_io.hpp"
#include "eigen_solver/interface_modes.hpp"
#include "io/save_spm.hpp"
#include "tools/timer.hpp"
#include <spdlog/spdlog.h>
#include <iostream>
#include <filesystem>

using namespace zcy;

int main(int argc, char** argv) {
    // Hardcoded path based on user instructions
    std::string data_root = "/home/zcy/workspace/projects/arborecence/pipline/cms_local_update/falcon9_simp_small";
    
    // 1. Load Matrices K, M
    Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> K, M;
    zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>((data_root + "/elas_origin/K_ele.csc").c_str(), K);
    zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>((data_root + "/elas_origin/M_ele.csc").c_str(), M);
    spdlog::info("Loaded K: {}x{}, NNZ: {}", K.rows(), K.cols(), K.nonZeros());

    // 2. Load Modes
    // Interior
    auto interior_modes = read_all_modes(data_root + "/origin/interior-modes-dir");
    spdlog::info("Loaded {} interior modes", interior_modes.size());
    
    // Interface
    auto iMs = read_all_interface_modes(data_root + "/origin/interface-modes-dir");
    auto interface_modes = couple_interface_mdoes(iMs);
    spdlog::info("Loaded {} interface modes (coupled)", interface_modes.size());
    
    // Combine
    std::vector<Modes> modes;
    modes.reserve(interior_modes.size() + interface_modes.size());
    modes.insert(modes.end(), interior_modes.begin(), interior_modes.end());
    modes.insert(modes.end(), interface_modes.begin(), interface_modes.end());
    
    // 3. Load Ground Truth Reduced Matrix
    ReducedMatrixUpdater loader;
    loader.load(data_root + "/origin/reduced_mat.bin");
    // To get the matrix, we call compute with no dirty flags
    std::vector<bool> no_dirty(modes.size(), false);
    auto [K_gt, M_gt] = loader.compute(K, M, modes, no_dirty);
    spdlog::info("Loaded Ground Truth Reduced K: {}x{}, NNZ: {}", K_gt.rows(), K_gt.cols(), K_gt.nonZeros());

    // 4. Compute New Reduced Matrix (Force Full Compute)
    ReducedMatrixUpdater computer;
    std::vector<bool> all_dirty(modes.size(), true);
    
    spdlog::info("Starting STKS Full Compute...");
    zcy::TIMING::TIC("STKS_Compute");
    // First call triggers full_compute because m_is_initialized is false
    auto [K_new, M_new] = computer.compute(K, M, modes, all_dirty);
    double time = zcy::TIMING::TOC("STKS_Compute");
    spdlog::info("STKS Compute finished in {:.4f} s", time);

    // 5. Compare
    double diff_K = (K_new - K_gt).norm();
    double diff_M = (M_new - M_gt).norm();
    
    spdlog::info("Difference K: {:.2e}", diff_K);
    spdlog::info("Difference M: {:.2e}", diff_M);
    
    if (diff_K < 1e-8 && diff_M < 1e-8) {
        spdlog::info("SUCCESS: Results match.");
    } else {
        spdlog::error("FAILURE: Results mismatch.");
        return 1;
    }

    // 6. Verify Interface Mode Orthogonality
    spdlog::info("Verifying Interface Mode Orthogonality...");
    
    std::vector<bool> is_interior(K.rows(), false);
    for (const auto& im : interior_modes) {
        for (size_t id : im.ids) {
            if(id < is_interior.size()) is_interior[id] = true;
        }
    }
    
    double max_residual = 0.0;
    for (const auto& m : interface_modes) {
        for(int c=0; c<m.modes.cols(); ++c) {
            Eigen::VectorXd phi = Eigen::VectorXd::Zero(K.rows());
            for(size_t i=0; i<m.ids.size(); ++i) {
                phi(m.ids[i]) = m.modes(i, c);
            }
            
            Eigen::VectorXd K_phi = K * phi;
            
            double residual = 0.0;
            for(size_t i=0; i<K.rows(); ++i) {
                if (is_interior[i]) {
                    residual += K_phi(i) * K_phi(i);
                }
            }
            residual = std::sqrt(residual);
            if(residual > max_residual) max_residual = residual;
        }
    }
    spdlog::info("Max Interior Residual for Interface Modes: {:.2e}", max_residual);
    
    if(max_residual > 1e-3) {
        spdlog::warn("WARNING: Interface modes are NOT orthogonal to Interior (K*phi_b != 0 on Interior). Max Res: {:.2e}", max_residual);
    } else {
        spdlog::info("SUCCESS: Interface modes are orthogonal (Constraint Modes).");
    }

    return 0;
}
