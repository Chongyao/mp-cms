#include "cms_components.hpp"

#include "eig.hpp"
#include "timer.hpp"
#include <Eigen/CholmodSupport>

namespace zcy {
void cms_sub_schur(
    const Eigen::SparseMatrix<double>& Kii,
    const Eigen::SparseMatrix<double>& Mii,
    const Eigen::SparseMatrix<double>& Kib_sparse, // full boundary
    const Eigen::SparseMatrix<double>& Mib_sparse, // full boundary
    Eigen::MatrixXd& Kbb,
    Eigen::MatrixXd& Mbb,
    Eigen::MatrixXd& Mib_tilde,
    std::vector<size_t>& non_zero_cols, size_t sub_id)
{
    zcy::TIMING::TIC("sub-schur", false, sub_id);

    Eigen::MatrixXd Kib, Mib;
    non_zero_cols.clear();
    {
        zcy::TIMING::TIC("extract and prune Kib/Mib", false, sub_id);

        zcy::TIMING::TIC("prune zero columns (CSC)", false, sub_id);

        non_zero_cols.reserve(Kib_sparse.cols());

        const auto* Kib_outerStarts = Kib_sparse.outerIndexPtr();
        const size_t num_cols = Kib_sparse.cols();

        for (size_t j = 0; j < num_cols; ++j) {
            bool kib_has_nnz = (Kib_outerStarts[j + 1] > Kib_outerStarts[j]);
            if (kib_has_nnz) {
                non_zero_cols.push_back(j);
            }
        }

        spdlog::info("Pruned boundary columns: {} -> {}", Kib_sparse.cols(), non_zero_cols.size());
        zcy::TIMING::TOC("prune zero columns (CSC)", true, sub_id);

        Kib.resize(Kib_sparse.rows(), non_zero_cols.size());
        Mib.resize(Mib_sparse.rows(), non_zero_cols.size());
#pragma omp parallel for
        for (size_t i = 0; i < non_zero_cols.size(); ++i) {
            size_t sparse_col_idx = non_zero_cols[i];
            Kib.col(i) = Kib_sparse.col(sparse_col_idx);
            Mib.col(i) = Mib_sparse.col(sparse_col_idx);
        }

        zcy::TIMING::TOC("extract and prune Kib/Mib", true, sub_id);
    }
    zcy::TIMING::TIC("factorization", false, sub_id);
    Eigen::CholmodSupernodalLLT<Eigen::SparseMatrix<double>> solver;
    solver.compute(Kii);
    zcy::TIMING::TOC("factorization", true, sub_id);

    zcy::TIMING::TIC("Kiiinv_Kib", false, sub_id);

    size_t nrhs = Kib.cols();
    Eigen::MatrixXd Kii_inv_Kib = Eigen::MatrixXd::Zero(Kii.rows(), nrhs);
    // Kii_inv_Kib.resize(Kii.rows(), nrhs);
    const int n_threads = omp_get_max_threads();
#pragma omp parallel for schedule(static)
    for (int k = 0; k < n_threads; ++k) {
        const size_t col_start = (nrhs * k) / n_threads;
        const size_t col_end = (nrhs * (k + 1)) / n_threads;

        if (col_start < col_end) {
            const size_t num_cols_in_chunk = col_end - col_start;
            Kii_inv_Kib.middleCols(col_start, num_cols_in_chunk) = solver.solve(Kib.middleCols(col_start, num_cols_in_chunk));
        }
    }
    zcy::TIMING::TOC("Kiiinv_Kib", true, sub_id);

    zcy::TIMING::TIC("matrix-multiplication", false, sub_id);

    Eigen::MatrixXd Kbb_local = Eigen::MatrixXd::Zero(non_zero_cols.size(), non_zero_cols.size());
    Eigen::MatrixXd Mbb_local = Eigen::MatrixXd::Zero(non_zero_cols.size(), non_zero_cols.size());

    Kbb_local -= Kib.transpose() * Kii_inv_Kib;

    Eigen::MatrixXd MibT_Kiiinv_Kib = Mib.transpose() * Kii_inv_Kib;
    Eigen::MatrixXd Mii_times_Kii_inv_Kib = Mii * Kii_inv_Kib;
    Mib_tilde = Mib - Mii_times_Kii_inv_Kib;

    Mbb_local -= (MibT_Kiiinv_Kib + MibT_Kiiinv_Kib.transpose());
    Mbb_local += Kii_inv_Kib.transpose() * Mii_times_Kii_inv_Kib;

    Kbb = Kbb_local;
    Mbb = Mbb_local;
    zcy::TIMING::TOC("matrix-multiplication", true, sub_id);
    zcy::TIMING::TOC("sub-schur", true, sub_id);
}
// PARALLELIZED function implementation
void cms_assemble_schur(
    const Eigen::SparseMatrix<double>& Kbb_global,
    const Eigen::SparseMatrix<double>& Mbb_global,
    const std::vector<Eigen::MatrixXd>& Kbb_tilde_list,
    const std::vector<Eigen::MatrixXd>& Mbb_tilde_list,
    const std::vector<Eigen::MatrixXd>& Mib_tilde_list,
    const std::vector<std::vector<size_t>>& interface_dof_list,
    const std::vector<Eigen::MatrixXd>& eig_vecs_list,
    const std::vector<Eigen::VectorXd>& eig_vals_list,
    Eigen::SparseMatrix<double>& reduced_K,
    Eigen::SparseMatrix<double>& reduced_M)
{
    std::vector<Eigen::MatrixXd> PhiT_Mib_tilde_list(Mib_tilde_list.size());
    for (size_t i = 0; i < Mib_tilde_list.size(); ++i) {
        PhiT_Mib_tilde_list[i] = eig_vecs_list[i].transpose() * Mib_tilde_list[i];
    }

    // check interface dof list
    for (size_t i = 0; i < interface_dof_list.size(); ++i) {
        for (auto id : interface_dof_list[i]) {
            if (id >= Kbb_global.rows()) {
                spdlog::error("interface dof {} in substructure {} exceeds global interface dof {}", id, i, Kbb_global.rows());
                throw std::runtime_error("Invalid interface dof");
            }
        }
    }

    size_t num_subs = eig_vecs_list.size();
    size_t total_interface_dof = Kbb_global.rows();

    // 1. Calculate total size (This is fast, leave serial)
    size_t total_internal_dof = 0;
    std::vector<size_t> internal_dof_offsets(num_subs + 1);
    internal_dof_offsets[0] = 0;
    for (size_t i = 0; i < num_subs; ++i) {
        size_t num_modes_i = eig_vals_list[i].size();
        total_internal_dof += num_modes_i;
        internal_dof_offsets[i + 1] = total_internal_dof;
    }
    size_t total_reduced_dof = total_internal_dof + total_interface_dof;
    size_t interface_offset = total_internal_dof;

    // 2. Assemble dense Interface-Interface (K_bb, M_bb) in parallel
    // This is a reduction. We parallelize the loop over substructures and use
    // 'atomic' operations to safely add to the shared dense matrices.
    Eigen::MatrixXd Kbb_reduced = Eigen::MatrixXd(Kbb_global);
    Eigen::MatrixXd Mbb_reduced = Eigen::MatrixXd(Mbb_global);

    zcy::TIMING::TIC("assemble_schur (dense reduction)");
    for (size_t i = 0; i < num_subs; ++i) {
        const auto& K_tilde_i = Kbb_tilde_list[i];
        const auto& M_tilde_i = Mbb_tilde_list[i];
        const auto& dof_map_i = interface_dof_list[i]; // Map from local-dense to global-sparse

        Mbb_reduced(dof_map_i, dof_map_i) += M_tilde_i;
        Kbb_reduced(dof_map_i, dof_map_i) += K_tilde_i;
    }
    zcy::TIMING::TOC("assemble_schur (dense reduction)", true);

    // 3. Assemble Triplets in Parallel
    // We use a per-thread vector pattern because std::vector::push_back is not thread-safe.
    // Each thread writes to its own local vector, and we merge them all at the end.

    int max_threads = omp_get_max_threads();
    std::vector<std::vector<Eigen::Triplet<double>>> K_triplets_local(max_threads);
    std::vector<std::vector<Eigen::Triplet<double>>> M_triplets_local(max_threads);

    zcy::TIMING::TIC("assemble_schur (triplet generation)");
#pragma omp parallel
    {
        int thread_id = omp_get_thread_num();
        auto& K_local = K_triplets_local[thread_id];
        auto& M_local = M_triplets_local[thread_id];

// --- Task A: Assemble block-diagonal Internal-Internal (modal) parts ---
// --- and off-diagonal Internal-Interface (coupling) parts.      ---
// We use a dynamic schedule because substructures may have different
// numbers of modes or interface DOFs, leading to unbalanced work.
#pragma omp for schedule(dynamic)
        for (size_t i = 0; i < num_subs; ++i) {
            // Part A.1: Internal-Internal (K_ii, M_ii)
            size_t num_modes_i = eig_vals_list[i].size();
            size_t offset = internal_dof_offsets[i];
            for (size_t j = 0; j < num_modes_i; ++j) {
                K_local.emplace_back(offset + j, offset + j, eig_vals_list[i](j));
                M_local.emplace_back(offset + j, offset + j, 1.0); // Mass-normalize
            }

            // Part A.2: Internal-Interface (M_ib, M_bi)
            const auto& PhiT_Mib_i = PhiT_Mib_tilde_list[i];
            const auto& dof_map_i = interface_dof_list[i];
            size_t internal_offset_i = internal_dof_offsets[i];

            for (size_t r = 0; r < PhiT_Mib_i.rows(); ++r) { // local internal mode index
                size_t global_r = internal_offset_i + r;
                for (size_t c = 0; c < PhiT_Mib_i.cols(); ++c) { // local interface index
                    size_t global_c = interface_offset + dof_map_i[c];
                    double val = PhiT_Mib_i(r, c);

                    if (global_c >= total_reduced_dof) {
                        spdlog::error("global_c {} exceeds total_reduced_dof {}", global_c, total_reduced_dof);
                        throw std::runtime_error("Index out of bounds in triplet assembly");
                    }
                    if (global_r >= total_reduced_dof) {
                        spdlog::error("global_r {} exceeds total_reduced_dof {}", global_r, total_reduced_dof);
                        spdlog::error("eig_vals_list[{}].size() = {}, PhiT_Mib_i.rows() = {}, PhiT_Mib_i.cols() = {}",
                            i, eig_vals_list[i].size(), PhiT_Mib_i.rows(), PhiT_Mib_i.cols());
                        throw std::runtime_error("Index out of bounds in triplet assembly");
                    }
                    if (val != 0.0) {
                        M_local.emplace_back(global_r, global_c, val); // Top-right
                        M_local.emplace_back(global_c, global_r, val); // Bottom-left
                    }
                }
            }
        } // --- End of substructure loop (implicit barrier) ---

// --- Task B: Add dense Interface-Interface (K_bb, M_bb) triplets ---
// We use a static schedule here because each row 'r' has
// exactly the same amount of work (looping c), so no load balancing is needed.
#pragma omp for schedule(static)
        for (size_t r = 0; r < total_interface_dof; ++r) {
            for (size_t c = 0; c < total_interface_dof; ++c) {
                double K_val = Kbb_reduced(r, c);
                if (K_val != 0.0) {
                    K_local.emplace_back(interface_offset + r, interface_offset + c, K_val);
                }

                double M_val = Mbb_reduced(r, c);
                if (M_val != 0.0) {
                    M_local.emplace_back(interface_offset + r, interface_offset + c, M_val);
                }
            }
        }

    } // --- End of parallel region ---
    zcy::TIMING::TOC("assemble_schur (triplet generation)", true);

    // 4. Merge Triplet Vectors (Serial)
    // This part is serial but is just vector concatenation. It's very fast.
    zcy::TIMING::TIC("assemble_schur (merge triplets)");
    std::vector<Eigen::Triplet<double>> K_triplets_global;
    std::vector<Eigen::Triplet<double>> M_triplets_global;

    // Pre-reserve space to avoid multiple reallocations
    size_t total_K_triplets = 0;
    size_t total_M_triplets = 0;
    for (int i = 0; i < max_threads; ++i) {
        total_K_triplets += K_triplets_local[i].size();
        total_M_triplets += M_triplets_local[i].size();
    }
    K_triplets_global.reserve(total_K_triplets);
    M_triplets_global.reserve(total_M_triplets);
    spdlog::info("Total K triplets: {}, Total M triplets: {}", total_K_triplets, total_M_triplets);

    // Concatenate all local vectors into the global ones
    for (int i = 0; i < max_threads; ++i) {
        K_triplets_global.insert(K_triplets_global.end(), K_triplets_local[i].begin(), K_triplets_local[i].end());
        M_triplets_global.insert(M_triplets_global.end(), M_triplets_local[i].begin(), M_triplets_local[i].end());
    }
    zcy::TIMING::TOC("assemble_schur (merge triplets)", true);

    // 5. Finalize the sparse matrices (Serial)
    // setFromTriplets is a serial operation.
    zcy::TIMING::TIC("assemble_schur (setFromTriplets)");
    reduced_K.resize(total_reduced_dof, total_reduced_dof);
    reduced_M.resize(total_reduced_dof, total_reduced_dof);
    { // check triplets whether i, j outer bound
        for (const auto& triplet : K_triplets_global) {
            if (triplet.row() >= total_reduced_dof || triplet.col() >= total_reduced_dof) {
                throw std::runtime_error("K triplet index out of bounds");
            }
        }
        for (const auto& triplet : M_triplets_global) {
            if (triplet.row() >= total_reduced_dof || triplet.col() >= total_reduced_dof) {
                spdlog::error("triplet row: {}, col: {}, total_reduced_dof: {}", triplet.row(), triplet.col(), total_reduced_dof);
                throw std::runtime_error("M triplet index out of bounds");
            }
        }
    }
    reduced_K.setFromTriplets(K_triplets_global.begin(), K_triplets_global.end());
    reduced_M.setFromTriplets(M_triplets_global.begin(), M_triplets_global.end());
    zcy::TIMING::TOC("assemble_schur (setFromTriplets)", true);
}
bool solve_reduced_system_with_regularization(
    const Eigen::MatrixXd& K_dense,
    const Eigen::MatrixXd& M_dense,
    size_t neig_target,
    double threshold,
    Eigen::VectorXd& eig_vals,
    Eigen::MatrixXd& eig_vecs,
    double& t_solve,
    double& mu_io, // In/Out
    double& sigma_io // In/Out
)
{
    zcy::TIMING::TIC("solve_reduced_system", true);

    const double alpha = 2.0;
    const double beta = 0.1;
    const int max_retries = 10;

    double mu_val = mu_io;
    double sigma_val = sigma_io;
    int retry_count = 0;

    while (retry_count <= max_retries) {
        Eigen::MatrixXd K_reg = K_dense;
        Eigen::MatrixXd M_reg = M_dense;

        if (mu_val != 0.0) {
            K_reg.diagonal().array() += mu_val;
        }
        if (sigma_val != 0.0) {
            M_reg.diagonal().array() += sigma_val;
        }

        bool solve_success = false;
        try {
            solve_minimal_eig(K_reg, M_reg, neig_target, eig_vals, eig_vecs, 0.0, 10000, threshold);
            if (eig_vals.size() > 0) {
                solve_success = true;
            }
        } catch (const std::exception& e) {
            spdlog::warn("Solve failed (try {}): {}", retry_count, e.what());
            solve_success = false;
        }

        if (!solve_success) {
            if (retry_count == 0 && mu_io == 0.0 && sigma_io == 0.0) {
                spdlog::warn("Initial solve (μ=0, σ=0) failed. Applying regularization.");
                mu_val = 1e-3;
                sigma_val = 1e-6;
            } else {
                spdlog::warn("Solve with cached μ/σ failed. Retrying with σ/10.");
                // Ensure sigma doesn't become too small or zero incorrectly
                if (sigma_val > std::numeric_limits<double>::min() * 10.0) {
                    sigma_val /= 10.0;
                } else {
                    spdlog::error("Sigma value became too small during retry. Aborting.");
                    t_solve = zcy::TIMING::TOC("solve_reduced_system", true);
                    return false; // Abort if sigma gets too small
                }
            }
            retry_count++;
            continue;
        }

        if (mu_val == 0.0 && sigma_val == 0.0) {
            break;
        }

        if (retry_count == 0 && mu_val == mu_io && sigma_val == sigma_io) {
            spdlog::debug("Solve successful with cached μ={:.1e}, σ={:.1e}", mu_val, sigma_val);
            break;
        }

        // Ensure we have eigenvalues to check
        if (eig_vals.size() == 0) {
            spdlog::error("Solver succeeded but returned 0 eigenvalues. Cannot check regularization.");
            t_solve = zcy::TIMING::TOC("solve_reduced_system", true);
            return false;
        }

        double lambda_min = eig_vals[0];
        double lambda_max = eig_vals[eig_vals.size() - 1];

        // Add check for non-positive eigenvalues which can cause issues
        if (lambda_min <= 0) {
            spdlog::warn("lambda_min ({:.2e}) is non-positive. Regularization checks might be unreliable.", lambda_min);
            // Decide how to handle: either proceed cautiously or fail
            // For now, let's proceed but adjust mu condition if needed
            if (beta * lambda_min >= 0) { // Avoid comparing mu with zero or negative if lambda_min <= 0
                // Skip the mu check or adjust logic if necessary
                spdlog::warn("Skipping mu check due to non-positive lambda_min.");
            } else if (mu_val >= beta * lambda_min) { // Only check if beta*lambda_min is negative
                spdlog::warn("Regularization check fail (μ): μ/λ_min = {:.2e} >= β={:.2e}. Retrying with μ/10.", mu_val / lambda_min, beta);
                mu_val /= 10.0;
                retry_count++;
                continue;
            }
        } else { // Standard mu check for positive lambda_min
            bool mu_ok = (mu_val < beta * lambda_min);
            if (!mu_ok) {
                spdlog::warn("Regularization check fail (μ): μ/λ_min = {:.2e} >= β={:.2e}. Retrying with μ/10.", mu_val / lambda_min, beta);
                mu_val /= 10.0;
                retry_count++;
                continue;
            }
        }

        bool sigma_ok = true;
        if (sigma_val > std::numeric_limits<double>::min()) { // Check sigma > 0 effectively
            double fake_eig = mu_val / sigma_val;
            if (fake_eig <= alpha * lambda_max) {
                sigma_ok = false;
            }
        } else if (mu_val > 0) { // Case: sigma is effectively zero, mu > 0 -> fake_eig is infinite
            sigma_ok = true;
        } else { // Case: mu and sigma are both effectively zero (already handled) or mu < 0 (problematic)
            // If mu < 0, the logic might need adjustment, but assume mu >= 0 based on initialization
            if (mu_val < 0) {
                spdlog::warn("Mu value is negative ({:.2e}), sigma check might be unreliable.", mu_val);
            }
            // Proceed assuming sigma check passes if sigma is ~0
            sigma_ok = true;
        }

        if (!sigma_ok) {
            spdlog::warn("Regularization check fail (σ): μ/σ = {:.2e} <= α*λ_max={:.2e}. Retrying with σ/10.", mu_val / sigma_val, alpha * lambda_max);
            if (sigma_val > std::numeric_limits<double>::min() * 10.0) {
                sigma_val /= 10.0;
            } else {
                spdlog::error("Sigma value became too small during retry while checking sigma condition. Aborting.");
                t_solve = zcy::TIMING::TOC("solve_reduced_system", true);
                return false; // Abort if sigma gets too small
            }
            retry_count++;
            continue;
        }

        spdlog::info("Found valid regularization: μ={:.1e}, σ={:.1e}", mu_val, sigma_val);
        break;
    }

    if (retry_count > max_retries) {
        spdlog::error("Failed to solve reduced system after {} retries.", max_retries);
        t_solve = zcy::TIMING::TOC("solve_reduced_system", true);
        return false;
    }

    mu_io = mu_val;
    sigma_io = sigma_val;

    t_solve = zcy::TIMING::TOC("solve_reduced_system", true);
    return true;
}




/**
 * @brief Solves a sparse generalized eigenvalue problem (K*x = lambda*M*x)
 * with iterative regularization adjustment based on Algorithm 1 from the paper.
 *
 * @param K_sparse The sparse stiffness matrix (input).
 * @param M_sparse The sparse mass matrix (input).
 * @param neig_target The desired number of eigenpairs.
 * @param threshold Convergence threshold for the eigensolver.
 * @param eig_vals Vector to store computed eigenvalues (output).
 * @param eig_vecs Matrix to store computed eigenvectors (output).
 * @param t_solve Variable to store the wall-clock time for the solve (output).
 * @param mu_io Regularization parameter for K (input/output - caches last successful value).
 * @param sigma_io Regularization parameter for M (input/output - caches last successful value).
 * @return true if the system was solved successfully within retries, false otherwise.
 */
bool solve_reduced_system_sparse_with_regularization(
    const Eigen::SparseMatrix<double>& K_sparse, // Input is Sparse
    const Eigen::SparseMatrix<double>& M_sparse, // Input is Sparse
    size_t neig_target,
    double threshold,
    Eigen::VectorXd& eig_vals,
    Eigen::MatrixXd& eig_vecs,
    double& t_solve,
    double& mu_io, // In/Out
    double& sigma_io // In/Out
)
{
    zcy::TIMING::TIC("solve_reduced_system_sparse"); // Renamed timer slightly

    // Constants from Algorithm 1 / Paper Section 6
    const double alpha = 2.0; //
    const double beta = 0.1; //
    const int max_retries = 10;

    double mu_val = mu_io; // Start with cached/initial value
    double sigma_val = sigma_io; // Start with cached/initial value
    int retry_count = 0;

    // Pre-create Identity matrix for efficiency if needed multiple times
    // Note: Creating inside loop might be okay if solves dominate time
    Eigen::SparseMatrix<double> I_K, I_M;
    bool identity_created = false;

    while (retry_count <= max_retries) {
        // Create sparse copies for regularization
        Eigen::SparseMatrix<double> K_reg = K_sparse;
        Eigen::SparseMatrix<double> M_reg = M_sparse;

        // Apply regularization using sparse identity addition
        if (mu_val != 0.0 || sigma_val != 0.0) {
            if (!identity_created) {
                // Create identity matrices matching the input dimensions
                I_K.resize(K_sparse.rows(), K_sparse.cols());
                I_K.setIdentity();
                I_M.resize(M_sparse.rows(), M_sparse.cols());
                I_M.setIdentity();
                identity_created = true;
            }
            if (mu_val != 0.0) {
                K_reg += mu_val * I_K; // Add scaled identity to K
            }
            if (sigma_val != 0.0) {
                M_reg += sigma_val * I_M; // Add scaled identity to M
            }
        }

        bool solve_success = false;
        try {
            // Use the sparse eigensolver from your project
            solve_minimal_eig_sparseB(K_reg, M_reg, neig_target, eig_vals, eig_vecs, 0.0, 10000, threshold);

            if (eig_vals.size() > 0 && eig_vecs.cols() == eig_vals.size()) { // Check consistency
                solve_success = true;
            } else {
                spdlog::warn("Sparse solve attempt {} reported success but returned inconsistent results ({} vals, {} vecs).",
                    retry_count, eig_vals.size(), eig_vecs.cols());
                solve_success = false;
            }
        } catch (const std::exception& e) {
            spdlog::warn("Sparse solve failed (try {}): {}", retry_count, e.what());
            solve_success = false;
        }

        // --- Retry and Adjustment Logic (Identical to dense version) ---
        if (!solve_success) {
            if (retry_count == 0 && mu_io == 0.0 && sigma_io == 0.0) {
                spdlog::warn("Initial sparse solve (μ=0, σ=0) failed. Applying regularization.");
                // Initial regularization values
                mu_val = 1e-3;
                sigma_val = 1e-6;
            } else {
                spdlog::warn("Sparse solve with μ={:.1e}, σ={:.1e} failed. Retrying with σ/10.", mu_val, sigma_val);
                // Ensure sigma doesn't become too small or zero incorrectly
                if (sigma_val > std::numeric_limits<double>::min() * 10.0) {
                    sigma_val /= 10.0;
                } else {
                    spdlog::error("Sigma value became too small during retry. Aborting sparse solve.");
                    t_solve = zcy::TIMING::TOC("solve_reduced_system_sparse", true);
                    return false; // Abort if sigma gets too small
                }
            }
            retry_count++;
            continue; // Go to next iteration with adjusted parameters
        }

        // --- Checks for Eigenvalues (Identical to dense version) ---

        // If solve worked without regularization, we are done.
        if (mu_val == 0.0 && sigma_val == 0.0) {
            spdlog::info("Sparse solve successful without regularization.");
            break;
        }

        // If it worked with the initially provided cached values, also done.
        if (retry_count == 0 && mu_val == mu_io && sigma_val == sigma_io && (mu_val != 0 || sigma_val != 0)) {
            spdlog::debug("Sparse solve successful with cached μ={:.1e}, σ={:.1e}", mu_val, sigma_val);
            break; // Assume cached values are valid if solve succeeds immediately
        }

        // Ensure we have eigenvalues to check conditions
        if (eig_vals.size() == 0) {
            spdlog::error("Sparse solver succeeded but returned 0 eigenvalues. Cannot check regularization.");
            t_solve = zcy::TIMING::TOC("solve_reduced_system_sparse", true);
            return false;
        }

        double lambda_min = eig_vals[0]; // Assumes eigenvalues are sorted ascendingly
        double lambda_max = eig_vals[eig_vals.size() - 1];

        // Check mu condition: mu < beta * lambda_min
        bool mu_ok = true;
        if (lambda_min <= 0) {
            spdlog::warn("lambda_min ({:.2e}) is non-positive. Mu check (μ < β*λ_min) is skipped or adapted.", lambda_min);
            // If mu needs to be small relative to positive eigenvalues,
            // perhaps compare against the smallest *positive* eigenvalue if one exists?
            // Or simply skip if lambda_min <= 0, assuming μ is small enough.
            // For now, let's allow it to pass if lambda_min <= 0, assuming mu > 0 isn't inherently bad here.
            mu_ok = true;
        } else {
            mu_ok = (mu_val < beta * lambda_min);
        }

        if (!mu_ok) {
            spdlog::warn("Regularization check fail (μ): μ/λ_min = {:.2e} >= β={:.2e}. Retrying with μ/10.", mu_val / lambda_min, beta);
            mu_val /= 10.0; // Reduce mu
            retry_count++;
            continue; // Retry with new mu
        }

        // Check sigma condition: mu / sigma > alpha * lambda_max
        bool sigma_ok = true;
        if (sigma_val > std::numeric_limits<double>::min()) { // Check sigma > 0 effectively
            double fake_eig = mu_val / sigma_val;
            if (fake_eig <= alpha * lambda_max) {
                sigma_ok = false;
            }
        } else if (mu_val > std::numeric_limits<double>::min()) {
            // sigma is ~0, mu > 0 -> fake_eig is ~infinity, condition holds
            sigma_ok = true;
        } else {
            // Both mu and sigma are ~0 (handled earlier) or mu <= 0
            if (mu_val < 0) {
                spdlog::warn("Mu value is negative ({:.2e}), sigma check might be unreliable.", mu_val);
            }
            sigma_ok = true; // Assume ok if sigma is ~0
        }

        if (!sigma_ok) {
            spdlog::warn("Regularization check fail (σ): μ/σ = {:.2e} <= α*λ_max = {:.2e}. Retrying with σ/10.", mu_val / sigma_val, alpha * lambda_max);
            if (sigma_val > std::numeric_limits<double>::min() * 10.0) {
                sigma_val /= 10.0; // Reduce sigma
            } else {
                spdlog::error("Sigma value became too small during retry while checking sigma condition. Aborting sparse solve.");
                t_solve = zcy::TIMING::TOC("solve_reduced_system_sparse", true);
                return false; // Abort if sigma gets too small
            }
            retry_count++;
            continue; // Retry with new sigma
        }

        // If both mu and sigma checks passed
        spdlog::info("Found valid regularization for sparse solve: μ={:.1e}, σ={:.1e}", mu_val, sigma_val);
        break; // Exit the while loop successfully
    } // End while loop

    // Check if loop exited due to max retries
    if (retry_count > max_retries) {
        spdlog::error("Failed to solve sparse reduced system after {} retries.", max_retries);
        t_solve = zcy::TIMING::TOC("solve_reduced_system_sparse", true);
        return false;
    }

    // Cache the successful regularization parameters for next time
    mu_io = mu_val;
    sigma_io = sigma_val;

    t_solve = zcy::TIMING::TOC("solve_reduced_system_sparse", true);
    return true; // Success
}
}
