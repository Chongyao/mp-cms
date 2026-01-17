#include "cms.hpp"
#include "cms_components.hpp"
#include "eig.hpp"
#include "cms_components.hpp"
#include "cms_partition.hpp"
#include "Eigen_ext.hpp"
#include "macro.h"
#include "memory_tracker.hpp"
#include "timer.hpp"
#include "tools.hpp"
#include <Eigen/CholmodSupport>
#include <Eigen/Eigenvalues>
#include <Eigen/QR>
#include <Eigen/SPQRSupport>
#include <Eigen/SparseCore>
#include <Eigen/SparseQR>

#include <algorithm>
#include <cstdlib>
#include <fmt/ranges.h>
#include <iostream>
#include <mpi.h>
// #include <slepc.h>
// #include <slepceps.h>
#include <spdlog/spdlog.h>
#ifdef I
#undef I
#endif
namespace zcy {
void cms_modes::shrink(size_t n)
{
    // assemble();
    // return;
    if (n >= num_eig_inner) {
        return;
    }
    num_eig_inner = n;
    for (auto& Phi : Phi_blk_) {
        Phi = Phi.leftCols(n).eval();
    }
    vals_blk_ = vals_blk_.topRows(n).eval();
    output_res();
    assemble();
}
cms_modes::cms_modes(const cms_modes& other)
    : num_block(other.num_block)
    , num_eig_inner(other.num_eig_inner)
    , num_eig_bd(other.num_eig_bd)
    , Phi_blk_(other.Phi_blk_)
    , part_(other.part_)
    , LTinvib_(other.LTinvib_)
    , order(other.order)
    , offset(other.offset)
    , K_(other.K_)
    , M_(other.M_)
    , permute_(other.permute_)
    , ni(other.ni)
    , nb(other.nb)
    , vals_blk_(other.vals_blk_)
    , Phi_bd_(other.Phi_bd_)
    , res_(other.res_)

{
}

Eigen::VectorXd cms_modes::get_time_cost_per_blk()
{
    return tc.time_cost_per_block + tc.schur_M_per_blk + tc.schur_K_per_blk; // time_cost_per_block is the time cost of eig of substructure, schur_M_per_blk and schur_K_per_blk are the time cost of Schur complement
}
cms_modes::cms_modes(const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M, const cms_partition& part, size_t num_eig_inner, int num_eig_bd)
    : num_block(part.num_block())
    , num_eig_inner(num_eig_inner)
    , num_eig_bd(num_eig_bd)
    , part_(part)
    , order(part_.order)
    , offset(part_.offset)
    , K_(K)
    , M_(M)
    , tc(part.num_block())
{
}

void cms_modes::permute_and_solve(double shift, double threshold)
{
    ScopedTimer func_timer(tc.data["permute_and_solve"]);
    ScopedMemoryTracter mem_tracker(mc.data["permute_and_solve"]);
    zcy::TIMING::TIC("permute");
    Eigen::Map<const Eigen::Matrix<size_t, Eigen::Dynamic, 1>> order_eigenvec(order.data(), order.size());
    permute_ = Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic>(order_eigenvec.cast<int>());
    Eigen::SparseMatrix<double> K_perm(K_.rows(), K_.cols()), M_perm(M_.rows(), M_.cols());
    K_perm = K_.twistedBy(permute_.transpose());
    M_perm = M_.twistedBy(permute_.transpose());

    ni = offset[offset.size() - 2], nb = offset.back() - ni;
    spdlog::info("ni {}, nb {}", ni, nb);
    if (num_eig_bd != -1 && nb <= num_eig_bd) {
        spdlog::warn("num_eig_bd {} is larger than nb {}, set num_eig_bd to -1 to disable boundary modes", num_eig_bd, nb);
        ENSURE_INPUT(num_eig_bd == -1 || nb > num_eig_bd);
    }

    zcy::TIMING::TOC("permute", true);

    std::vector<Eigen::SparseMatrix<double>> Kii(offset.size() - 2);
    Eigen::SparseMatrix<double> Kbb, Kib, Kbb_tilde;

    if (num_eig_bd != 0) {
        LTinvib_.resize(ni, nb);
        Kbb = K_perm.bottomRightCorner(nb, nb);
        Kib = K_perm.rightCols(nb).topRows(ni);

#pragma omp parallel for
        for (size_t i = 0; i < num_block; ++i) {
            ScopedTimer timer(tc.schur_K_per_blk(i));
            size_t start = offset[i], end = offset[i + 1];
            Kii[i] = K_perm.block(start, start, end - start, end - start);
            Eigen::SparseMatrix<double> Kib_i = Kib.middleRows(start, end - start);
            Eigen::CholmodSupernodalLLT<Eigen::SparseMatrix<double>> Kii_i_slv(Kii[i]);
            for (size_t j = 0; j < Kib_i.cols(); ++j) {
                LTinvib_.block(start, j, end - start, 1) = Kii_i_slv.solve(Kib_i.col(j));
            }
        }
        LTinvib_ *= -1;
        Kbb_tilde = Kbb + LTinvib_.transpose() * Kib;
        mc.data["LTinvib"] = LTinvib_.size() * sizeof(double) / (1024.0 * 1024.0);
    }

    //  eig of sub structure
    zcy::TIMING::TIC("solve eig of sub structure");
    Phi_blk_.resize(num_block);
    vals_blk_.resize(num_eig_inner, num_block);
    tc.time_cost_per_block.resize(num_block);
    tc.time_cost_per_block.setZero();

    std::vector<double> peak_memory_eig(num_block, 0);
    initialize_tracker();
#pragma omp parallel
    {

#pragma omp for
        for (size_t i = 0; i < num_block; ++i) {
            current_memory_usage = 0;
            peak_memory_usage = 0;
            double t_fac = 0;
            size_t krows = 0;
            {
                ScopedTimer timer(tc.time_cost_per_block(i));
                size_t start = offset[i], num = offset[i + 1] - offset[i];
                Eigen::SparseMatrix<double> Kii = K_perm.block(start, start, num, num);
                Eigen::SparseMatrix<double> Mii = M_perm.block(start, start, num, num);
                krows = Kii.rows();
                Eigen::VectorXd vals_i;

                size_t num_eig_inner_solve = std::min<size_t>(num_eig_inner, num - 2);
                Phi_blk_[i].resize(num, num_eig_inner_solve);
                solve_minimal_eig_sparseB(Kii, Mii, num_eig_inner_solve, vals_i, Phi_blk_[i], shift, 10000, threshold, &t_fac);
                vals_blk_.col(i).setZero();
                vals_blk_.col(i).topRows(num_eig_inner_solve) = vals_i;
            }
            peak_memory_eig[i] = peak_memory_usage;
            spdlog::info("{} rows of K {} fac cost {} substructure {}", i, krows, t_fac, tc.time_cost_per_block(i));
        }
        // record_thread_peak_memory();
    }
    std::cout << "max eig of each block:\n"
              << vals_blk_.colwise().maxCoeff() << "\n";
    for (size_t i = 0; i < vals_blk_.cols(); ++i)
        if (__TRACK_MEMORY__) {
            std::cout << "--- Peak Memory Usage per Thread ---\n";
            for (int i = 0; i < num_block; ++i) {
                double peak_mb = static_cast<double>(peak_memory_eig[i]) / (1024 * 1024);
                std::cout << "block " << i << ": " << peak_mb << " MB\n";
                mc.data["peak_eig_substructure"] = std::max(mc.data["peak_eig_substructure"], peak_mb);
            }
            spdlog::info("line {}, memory cost permute and solve now {}", __LINE__, g_peak_memory_usage());
        }

    tc.data["t_total_eig_substructures"] = zcy::TIMING::TOC("solve eig of sub structure", true);

    zcy::TIMING::TIC("solve eig of boundary");
    // eig of boundary
    Phi_bd_.resize(nb, 0);
    Eigen::VectorXd vals_bd;
    if (num_eig_bd != -1 && num_eig_bd != 0) {
        Eigen::SparseMatrix<double> Mbb_tilde;
        Eigen::MatrixXd Mbb_tilde_dense = M_perm.bottomRightCorner(nb, nb);
        std::vector<Eigen::MatrixXd> Mib_hat(num_block);
        tc.schur_M_per_blk.resize(num_block);
#pragma omp parallel for
        for (size_t i = 0; i < num_block; ++i) {
            ScopedTimer timer(tc.schur_M_per_blk(i));
            size_t start = offset[i], end = offset[i + 1];
            // Eigen::Map<const Eigen::MatrixXd> negative_Kiiinv_kib(&LTinvib_(start, 0), end - start, nb);
            auto negative_Kiiinv_kib = LTinvib_.middleRows(start, end - start);
            Eigen::SparseMatrix<double> Mib = M_perm.block(start, ni, end - start, nb);
            Eigen::SparseMatrix<double> Mii = M_perm.block(start, start, end - start, end - start);
            Eigen::MatrixXd Mbb_tilde_dense_i = negative_Kiiinv_kib.transpose() * Mib + Mib.transpose() * negative_Kiiinv_kib + negative_Kiiinv_kib.transpose() * Mii * negative_Kiiinv_kib;
#pragma omp critical
            {
                Mbb_tilde_dense += Mbb_tilde_dense_i;
            }
            // Mbb_tilde_dense += negative_Kiiinv_kib.transpose() * Mib + Mib.transpose() * negative_Kiiinv_kib + negative_Kiiinv_kib.transpose() * Mii * negative_Kiiinv_kib;
            Mib_hat[i] = Phi_blk_[i].transpose() * (Mib + Mii * negative_Kiiinv_kib);
        }
        Mbb_tilde = Mbb_tilde_dense.sparseView(0, 1e10);
        solve_minimal_eig_sparseB(Kbb_tilde, Mbb_tilde, num_eig_bd, vals_bd, Phi_bd_, -1e-6, 1e5, 1e-10);
        res_.evalue_bd = vals_bd;
        for (int i = 0; i < num_block; i++) {
            res_.M_red_blk.emplace_back(Mib_hat[i] * Phi_bd_);
        }
        res_.M_red_blk.emplace_back(Phi_bd_.transpose() * Mbb_tilde * Phi_bd_);
        res_.K_red_blk = Phi_bd_.transpose() * Kbb_tilde * Phi_bd_;
    }
    if (num_eig_bd == -1) {
        Eigen::SparseMatrix<double> Mbb_tilde;
        Eigen::MatrixXd Mbb_tilde_dense = M_perm.bottomRightCorner(nb, nb);
        std::vector<Eigen::MatrixXd> Mib_hat(num_block);
#pragma omp parallel for
        for (size_t i = 0; i < num_block; ++i) {
            ScopedTimer timer(tc.schur_M_per_blk(i));
            size_t start = offset[i], end = offset[i + 1];
            // Eigen::Map<const Eigen::MatrixXd> negative_Kiiinv_kib(&LTinvib_(start, 0), end - start, nb);
            auto negative_Kiiinv_kib = LTinvib_.middleRows(start, end - start);
            Eigen::SparseMatrix<double> Mib = M_perm.block(start, ni, end - start, nb);
            Eigen::SparseMatrix<double> Mii = M_perm.block(start, start, end - start, end - start);
            Eigen::MatrixXd Mbb_tilde_dense_i = negative_Kiiinv_kib.transpose() * Mib + Mib.transpose() * negative_Kiiinv_kib + negative_Kiiinv_kib.transpose() * Mii * negative_Kiiinv_kib;
#pragma omp critical
            {
                Mbb_tilde_dense += Mbb_tilde_dense_i;
            }
            // Mbb_tilde_dense += negative_Kiiinv_kib.transpose() * Mib + Mib.transpose() * negative_Kiiinv_kib + negative_Kiiinv_kib.transpose() * Mii * negative_Kiiinv_kib;
            Mib_hat[i] = Phi_blk_[i].transpose() * (Mib + Mii * negative_Kiiinv_kib);
        }
        Mbb_tilde = Mbb_tilde_dense.sparseView(0, 1e10);
        // solve_minimal_eig_sparseB(Kbb_tilde, Mbb_tilde, num_eig_bd, vals_bd, Phi_bd_, -1e-6, 1e5, 1e-10);
        // res_.evalue_bd = vals_bd;
        // std::cout << vals_bd.size() << std::endl;
        // getchar();
        for (int i = 0; i < num_block; i++) {
            res_.M_red_blk.emplace_back(Mib_hat[i]);
        }
        res_.M_red_blk.emplace_back(Mbb_tilde);
        res_.K_red_blk = Kbb_tilde;
    }
    zcy::TIMING::TOC("solve eig of boundary", true);
    spdlog::info("line {}, memory cost permute and solve now {}", __LINE__, g_peak_memory_usage());

    output_res();
    spdlog::info("line {}, memory cost permute and solve now {}", __LINE__, g_peak_memory_usage());

    mc.data["res_Kbb_Mbb"] = res_.memory_cost_of_bb_in_mb();
    mc.data["res_eig_substructure"] = res_.memory_cost_of_eig_substructure();
    spdlog::info("memory cost {}", mc.data);
}

void cms_modes::output_res()
{
    res_.phi = Phi_blk_;
    res_.evalue.resize(num_block);
    for (int i = 0; i < num_block; i++) {
        res_.evalue[i] = vals_blk_.col(i);
    }
}

Eigen::SparseMatrix<double> cms_modes::assemble()
{
    ScopedTimer func_timer(tc.data["assemble"]);
    size_t neig_blks = 0;
    for (const auto& P : Phi_blk_) {
        neig_blks += P.cols();
    }

    S_.resize(K_.rows(), neig_blks + (num_eig_bd == -1 ? nb : num_eig_bd));
    {
        std::vector<Eigen::Triplet<double>> trips;
        size_t offset_x = 0, offset_y = 0;
        for (size_t i = 0; i < num_block; ++i) {
            size_t Kii_rows = offset[i + 1] - offset[i];
            for (size_t j = 0; j < Phi_blk_[i].cols(); ++j) {
                for (size_t k = 0; k < Kii_rows; ++k) {
                    trips.emplace_back(offset_x + k, offset_y + j, Phi_blk_[i](k, j));
                }
            }
            offset_x += Kii_rows;
            offset_y += Phi_blk_[i].cols();
        }
        // size_t offset_y = num_block * num_eig_inner;
        if (num_eig_bd == -1) {
            // Ltinvib
            for (size_t i = 0; i < LTinvib_.rows(); ++i) {
                for (size_t j = 0; j < LTinvib_.cols(); ++j) {
                    trips.emplace_back(i, offset_y + j, LTinvib_(i, j));
                }
            }
            // I
            for (size_t i = 0; i < nb; ++i) {
                trips.emplace_back(offset_x + i, offset_y + i, 1.0);
            }
        } else if (num_eig_bd != 0) {
            // Ltinvib Phi_bd
            Eigen::MatrixXd LTinvib_Phi_bd = LTinvib_ * Phi_bd_;
            for (size_t i = 0; i < LTinvib_Phi_bd.rows(); ++i) {
                for (size_t j = 0; j < LTinvib_Phi_bd.cols(); ++j) {
                    trips.emplace_back(i, offset_y + j, LTinvib_Phi_bd(i, j));
                }
            }
            // Phi_bd
            for (size_t i = 0; i < nb; ++i) {
                for (size_t j = 0; j < num_eig_bd; ++j) {
                    trips.emplace_back(offset_x + i, offset_y + j, Phi_bd_(i, j));
                }
            }
        }
        S_.setFromTriplets(trips.begin(), trips.end());
        S_.makeCompressed();
    }
    S_ = permute_ * S_;
    return S_;
}

std::tuple<std::vector<Eigen::Triplet<double>>, std::vector<Eigen::Triplet<double>>>
computeOffDiagonalBlocksMultiPartition(
    const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M,
    const cms_partition& partitionA, const cms_res& resultA,
    const cms_partition& partitionB, const cms_res& resultB,
    const std::vector<size_t>& pgptr, const std::vector<size_t>& rgptr,
    int par_i, int par_j, bool adjoint)
{
    // Thread-local storage for collecting triplets in parallel
    std::vector<std::vector<Eigen::Triplet<double>>> local_tripletsK(omp_get_max_threads());
    std::vector<std::vector<Eigen::Triplet<double>>> local_tripletsM(omp_get_max_threads());

    const auto& offsetA = partitionA.offset;
    const auto& offsetB = partitionB.offset;

#pragma omp parallel for schedule(dynamic) collapse(2)
    for (size_t blk_i = 0; blk_i < offsetB.size() - 2; ++blk_i) {
        for (size_t blk_j = 0; blk_j < offsetA.size() - 2; ++blk_j) {
            int thread_id = omp_get_thread_num();
            std::span<const size_t> indexB_span(partitionB.order.data() + offsetB[blk_i], offsetB[blk_i + 1] - offsetB[blk_i]);
            const auto& indexBbd = partitionB.blkwise_bd[blk_i];

            std::span<const size_t> indexA_span(partitionA.order.data() + offsetA[blk_j], offsetA[blk_j + 1] - offsetA[blk_j]);
            const auto& indexAbd = partitionA.blkwise_bd[blk_j];

            if (!have_intersection(indexA_span, indexB_span) && !have_intersection(indexA_span, indexBbd) && !have_intersection(indexAbd, indexB_span)) {
                continue;
            }

            auto K_BA_sub = extractSparseBlock(K, indexB_span, indexA_span);
            auto M_BA_sub = extractSparseBlock(M, indexB_span, indexA_span);

            const auto& phiA_blk = resultA.phi[blk_j];
            const auto& phiB_blk = resultB.phi[blk_i];

            Eigen::MatrixXd K_tilde = phiB_blk.transpose() * K_BA_sub * phiA_blk;
            Eigen::MatrixXd M_tilde = phiB_blk.transpose() * M_BA_sub * phiA_blk;

            int strow = rgptr[pgptr[par_j] + blk_i];
            int stcol = rgptr[pgptr[par_i] + blk_j];

            for (int r = 0; r < K_tilde.rows(); ++r) {
                for (int c = 0; c < K_tilde.cols(); ++c) {
                    local_tripletsK[thread_id].emplace_back(strow + r, stcol + c, K_tilde(r, c));
                    local_tripletsM[thread_id].emplace_back(strow + r, stcol + c, M_tilde(r, c));
                    if (adjoint) {

                        local_tripletsK[thread_id].emplace_back(stcol + c, strow + r, K_tilde(r, c));

                        local_tripletsM[thread_id].emplace_back(stcol + c, strow + r, M_tilde(r, c));
                    }
                }
            }
        }
    }

    // --- Merge results from all threads (this part is serial) ---
    std::vector<Eigen::Triplet<double>> final_tripletsK;
    std::vector<Eigen::Triplet<double>> final_tripletsM;

    size_t total_K = 0, total_M = 0;
    for (const auto& vec : local_tripletsK) {
        total_K += vec.size();
    }
    for (const auto& vec : local_tripletsM) {
        total_M += vec.size();
    }

    final_tripletsK.reserve(total_K);
    final_tripletsM.reserve(total_M);

    for (const auto& vec : local_tripletsK) {
        final_tripletsK.insert(final_tripletsK.end(), vec.begin(), vec.end());
    }
    for (const auto& vec : local_tripletsM) {
        final_tripletsM.insert(final_tripletsM.end(), vec.begin(), vec.end());
    }

    return { final_tripletsK, final_tripletsM };
}

std::tuple<Eigen::SparseMatrix<double>, Eigen::SparseMatrix<double>> computeReduceMatrixByBlockMatrix(
    Eigen::SparseMatrix<double>& K,
    Eigen::SparseMatrix<double>& M,
    std::vector<cms_partition>& partitions,
    std::vector<cms_res>& results)
{
    if (partitions.size() != results.size()) {
        throw std::runtime_error("partitions size is not equal to results size!");
    }
    size_t reduceSize = 0;
    size_t partitionSize = partitions.size();
    size_t groupSize = 0;
    for (int i = 0; i < partitionSize; i++) {
        groupSize += partitions[i].offset.size() - 2;
    }

    std::vector<size_t> rgptr(groupSize + 1, 0);
    std::vector<size_t> pgptr(partitionSize + 1, 0);

    int rpos = 0;
    int ppos = 0;
    for (int i = 0; i < results.size(); i++) {
        for (int j = 0; j < results[i].phi.size(); j++) {
            reduceSize += results[i].phi[j].cols();
            rgptr[++rpos] = reduceSize;
        }
        pgptr[ppos + 1] = pgptr[ppos] + results[i].phi.size();
        ppos++;
    }
    std::vector<std::vector<Eigen::Triplet<double>>> local_tripletsK(omp_get_max_threads());
    std::vector<std::vector<Eigen::Triplet<double>>> local_tripletsM(omp_get_max_threads());

    std::vector<Eigen::Triplet<double>> tripletsK;
    std::vector<Eigen::Triplet<double>> tripletsM;
    for (int par_i = 0; par_i < partitionSize; par_i++) {
        for (int par_j = par_i + 1; par_j < partitionSize; par_j++) {
            auto [tK, tM] = computeOffDiagonalBlocksMultiPartition(K, M, partitions[par_i], results[par_i], partitions[par_j], results[par_j], pgptr, rgptr, par_i, par_j);
            tripletsK.insert(tripletsK.end(), tK.begin(), tK.end());
            tripletsM.insert(tripletsM.end(), tM.begin(), tM.end());
        }
    }

    for (int p = 0; p < partitionSize; p++) {
        if (results[p].null_eigen_values()) {
            auto [tK, tM] = computeOffDiagonalBlocksMultiPartition(K, M, partitions[p], results[p], partitions[p], results[p], pgptr, rgptr, p, p, false);
            tripletsK.insert(tripletsK.end(), tK.begin(), tK.end());
            tripletsM.insert(tripletsM.end(), tM.begin(), tM.end());

        } else {
            for (int g = pgptr[p]; g < pgptr[p + 1]; g++) {
                for (int r = rgptr[g]; r < rgptr[g + 1]; r++) {
                    tripletsK.emplace_back(r, r, results[p].evalue[g - pgptr[p]](r - rgptr[g]));
                    tripletsM.emplace_back(r, r, 1.0);
                }
            }
        }
    }

    Eigen::SparseMatrix<double> K_final(reduceSize, reduceSize);
    Eigen::SparseMatrix<double> M_final(reduceSize, reduceSize);
    K_final.setFromTriplets(tripletsK.begin(), tripletsK.end());
    M_final.setFromTriplets(tripletsM.begin(), tripletsM.end());

    return { K_final, M_final };
}

// MPI版本的computeReduceMatrixByBlockMatrix - 优化通信版本
std::tuple<Eigen::SparseMatrix<double>, Eigen::SparseMatrix<double>> computeReduceMatrixByBlockMatrixMPI(
    Eigen::SparseMatrix<double>& K,
    Eigen::SparseMatrix<double>& M,
    std::vector<cms_partition>& partitions,
    std::vector<cms_res>& results)
{
    // 初始化MPI通信参数
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    if (partitions.size() != results.size()) {
        if (rank == 0) {
            throw std::runtime_error("partitions size is not equal to results size!");
        }
        MPI_Barrier(MPI_COMM_WORLD);
        return { Eigen::SparseMatrix<double>(), Eigen::SparseMatrix<double>() };
    }

    // 所有进程都计算这些基本信息
    size_t reduceSize = 0;
    size_t partitionSize = partitions.size();
    size_t groupSize = 0;
    for (int i = 0; i < partitionSize; i++) {
        groupSize += partitions[i].offset.size() - 2;
    }

    std::vector<size_t> rgptr(groupSize + 1, 0);
    std::vector<size_t> pgptr(partitionSize + 1, 0);

    int rpos = 0;
    int ppos = 0;
    for (int i = 0; i < results.size(); i++) {
        for (int j = 0; j < results[i].phi.size(); j++) {
            reduceSize += results[i].phi[j].cols();
            rgptr[++rpos] = reduceSize;
        }
        pgptr[ppos + 1] = pgptr[ppos] + results[i].phi.size();
        ppos++;
    }

    // 构建所有计算任务列表
    std::vector<std::pair<int, int>> partition_pairs;
    for (int par_i = 0; par_i < partitionSize; par_i++) {
        for (int par_j = par_i + 1; par_j < partitionSize; par_j++) {
            partition_pairs.emplace_back(par_i, par_j);
        }
    }

    size_t total_pairs = partition_pairs.size();

    if (rank == 0) {
        spdlog::info("Total {} partition pairs to compute, using {} processes", total_pairs, size);
    }

    // 每个进程计算分配给它的任务
    std::vector<Eigen::Triplet<double>> local_tripletsK;
    std::vector<Eigen::Triplet<double>> local_tripletsM;

    // 分配非对角块任务给各个进程
    for (size_t idx = rank; idx < total_pairs; idx += size) {
        int par_i = partition_pairs[idx].first;
        int par_j = partition_pairs[idx].second;

        auto [tK, tM] = computeOffDiagonalBlocksMultiPartition(
            K, M, partitions[par_i], results[par_i],
            partitions[par_j], results[par_j],
            pgptr, rgptr, par_i, par_j, false);

        local_tripletsK.insert(local_tripletsK.end(), tK.begin(), tK.end());
        local_tripletsM.insert(local_tripletsM.end(), tM.begin(), tM.end());
    }

    // 分配对角块任务给各个进程
    for (int p = rank; p < partitionSize; p += size) {
        if (results[p].null_eigen_values()) {
            auto [tK, tM] = computeOffDiagonalBlocksMultiPartition(
                K, M, partitions[p], results[p],
                partitions[p], results[p],
                pgptr, rgptr, p, p, false);
            local_tripletsK.insert(local_tripletsK.end(), tK.begin(), tK.end());
            local_tripletsM.insert(local_tripletsM.end(), tM.begin(), tM.end());
        } else {
            for (int g = pgptr[p]; g < pgptr[p + 1]; g++) {
                for (int r = rgptr[g]; r < rgptr[g + 1]; r++) {
                    local_tripletsK.emplace_back(r, r, results[p].evalue[g - pgptr[p]](r - rgptr[g]));
                    local_tripletsM.emplace_back(r, r, 1.0);
                }
            }
        }
    }

    spdlog::info("Rank {} computed {} K triplets and {} M triplets",
        rank, local_tripletsK.size(), local_tripletsM.size());

    Eigen::SparseMatrix<double> K_final, M_final;

    // 优化的通信策略：使用异步树形归约
    auto collectTripletsOptimized = [&]() -> std::tuple<std::vector<Eigen::Triplet<double>>, std::vector<Eigen::Triplet<double>>> {
        std::vector<Eigen::Triplet<double>> collected_K = local_tripletsK;
        std::vector<Eigen::Triplet<double>> collected_M = local_tripletsM;

        // 树形归约：每轮将进程数减半
        int step = 1;
        while (step < size) {
            if (rank % (2 * step) == 0) {
                // 接收进程
                int sender = rank + step;
                if (sender < size) {
                    // 先接收对方的数据大小
                    int recv_K_count, recv_M_count;
                    MPI_Recv(&recv_K_count, 1, MPI_INT, sender, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                    MPI_Recv(&recv_M_count, 1, MPI_INT, sender, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

                    if (recv_K_count > 0) {
                        std::vector<int> recv_K_rows(recv_K_count), recv_K_cols(recv_K_count);
                        std::vector<double> recv_K_vals(recv_K_count);

                        // 使用非阻塞接收
                        MPI_Request requests[3];
                        MPI_Irecv(recv_K_rows.data(), recv_K_count, MPI_INT, sender, 2, MPI_COMM_WORLD, &requests[0]);
                        MPI_Irecv(recv_K_cols.data(), recv_K_count, MPI_INT, sender, 3, MPI_COMM_WORLD, &requests[1]);
                        MPI_Irecv(recv_K_vals.data(), recv_K_count, MPI_DOUBLE, sender, 4, MPI_COMM_WORLD, &requests[2]);
                        MPI_Waitall(3, requests, MPI_STATUSES_IGNORE);

                        // 合并K数据
                        for (int i = 0; i < recv_K_count; i++) {
                            collected_K.emplace_back(recv_K_rows[i], recv_K_cols[i], recv_K_vals[i]);
                        }
                    }

                    if (recv_M_count > 0) {
                        std::vector<int> recv_M_rows(recv_M_count), recv_M_cols(recv_M_count);
                        std::vector<double> recv_M_vals(recv_M_count);

                        // 使用非阻塞接收
                        MPI_Request requests[3];
                        MPI_Irecv(recv_M_rows.data(), recv_M_count, MPI_INT, sender, 5, MPI_COMM_WORLD, &requests[0]);
                        MPI_Irecv(recv_M_cols.data(), recv_M_count, MPI_INT, sender, 6, MPI_COMM_WORLD, &requests[1]);
                        MPI_Irecv(recv_M_vals.data(), recv_M_count, MPI_DOUBLE, sender, 7, MPI_COMM_WORLD, &requests[2]);
                        MPI_Waitall(3, requests, MPI_STATUSES_IGNORE);

                        // 合并M数据
                        for (int i = 0; i < recv_M_count; i++) {
                            collected_M.emplace_back(recv_M_rows[i], recv_M_cols[i], recv_M_vals[i]);
                        }
                    }
                }
            } else if (rank % (2 * step) == step) {
                // 发送进程
                int receiver = rank - step;

                // 先发送数据大小
                int send_K_count = collected_K.size();
                int send_M_count = collected_M.size();
                MPI_Send(&send_K_count, 1, MPI_INT, receiver, 0, MPI_COMM_WORLD);
                MPI_Send(&send_M_count, 1, MPI_INT, receiver, 1, MPI_COMM_WORLD);

                if (send_K_count > 0) {
                    std::vector<int> send_K_rows(send_K_count), send_K_cols(send_K_count);
                    std::vector<double> send_K_vals(send_K_count);

                    for (size_t i = 0; i < collected_K.size(); i++) {
                        send_K_rows[i] = collected_K[i].row();
                        send_K_cols[i] = collected_K[i].col();
                        send_K_vals[i] = collected_K[i].value();
                    }

                    // 使用非阻塞发送
                    MPI_Request requests[3];
                    MPI_Isend(send_K_rows.data(), send_K_count, MPI_INT, receiver, 2, MPI_COMM_WORLD, &requests[0]);
                    MPI_Isend(send_K_cols.data(), send_K_count, MPI_INT, receiver, 3, MPI_COMM_WORLD, &requests[1]);
                    MPI_Isend(send_K_vals.data(), send_K_count, MPI_DOUBLE, receiver, 4, MPI_COMM_WORLD, &requests[2]);
                    MPI_Waitall(3, requests, MPI_STATUSES_IGNORE);
                }

                if (send_M_count > 0) {
                    std::vector<int> send_M_rows(send_M_count), send_M_cols(send_M_count);
                    std::vector<double> send_M_vals(send_M_count);

                    for (size_t i = 0; i < collected_M.size(); i++) {
                        send_M_rows[i] = collected_M[i].row();
                        send_M_cols[i] = collected_M[i].col();
                        send_M_vals[i] = collected_M[i].value();
                    }

                    // 使用非阻塞发送
                    MPI_Request requests[3];
                    MPI_Isend(send_M_rows.data(), send_M_count, MPI_INT, receiver, 5, MPI_COMM_WORLD, &requests[0]);
                    MPI_Isend(send_M_cols.data(), send_M_count, MPI_INT, receiver, 6, MPI_COMM_WORLD, &requests[1]);
                    MPI_Isend(send_M_vals.data(), send_M_count, MPI_DOUBLE, receiver, 7, MPI_COMM_WORLD, &requests[2]);
                    MPI_Waitall(3, requests, MPI_STATUSES_IGNORE);
                }

                // 发送完毕，该进程不再参与后续归约
                break;
            }
            step *= 2;
        }

        return { collected_K, collected_M };
    };

    auto [final_tripletsK, final_tripletsM] = collectTripletsOptimized();

    // 只有rank 0构建最终矩阵
    if (rank == 0) {
        K_final.resize(reduceSize, reduceSize);
        M_final.resize(reduceSize, reduceSize);
        K_final.setFromTriplets(final_tripletsK.begin(), final_tripletsK.end());
        M_final.setFromTriplets(final_tripletsM.begin(), final_tripletsM.end());

        spdlog::info("Rank 0 assembled final matrices: {}x{} with {} K triplets and {} M triplets",
            reduceSize, reduceSize, final_tripletsK.size(), final_tripletsM.size());
    }

    // 确保所有进程同步完成
    MPI_Barrier(MPI_COMM_WORLD);

    if (rank == 0) {
        spdlog::info("All processes completed optimized parallel computation and assembly");
    }

    return { K_final, M_final };
}

}
