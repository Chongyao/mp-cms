#pragma once
#include "eig.hpp"
#include "timer.hpp"
#include <Eigen/SparseCore>
#include <iostream>
#include <type_traits>
namespace zcy {
void cms_sub_schur(
    const Eigen::SparseMatrix<double>& Kii,
    const Eigen::SparseMatrix<double>& Mii,
    const Eigen::SparseMatrix<double>& Kib_sparse, // full boundary
    const Eigen::SparseMatrix<double>& Mib_sparse, // full boundary
    Eigen::MatrixXd& Kbb,
    Eigen::MatrixXd& Mbb,
    Eigen::MatrixXd& Mib_tilde,
    std::vector<size_t>& non_zero_cols, size_t sub_id = 0);

void cms_assemble_schur(
    const Eigen::SparseMatrix<double>& Kbb_global, // Added
    const Eigen::SparseMatrix<double>& Mbb_global, // Added
    const std::vector<Eigen::MatrixXd>& Kbb_tilde_list,
    const std::vector<Eigen::MatrixXd>& Mbb_tilde_list,
    const std::vector<Eigen::MatrixXd>& Mib_tilde_list,
    const std::vector<std::vector<size_t>>& interface_dof_list,
    const std::vector<Eigen::MatrixXd>& eig_vecs_list,
    const std::vector<Eigen::VectorXd>& eig_vals_list,
    // size_t total_dof, // Removed, can be derived from Kbb_global.rows()
    Eigen::SparseMatrix<double>& reduced_K,
    Eigen::SparseMatrix<double>& reduced_M);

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
);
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
);

/**
 * @brief (模板) 根据 TeX Algorithm 1 求解广义特征值问题 (密集或稀疏)。
 *
 * @tparam MatrixType 矩阵类型 (例如 Eigen::MatrixXd 或 Eigen::SparseMatrix<double>).
 * @param K_in 刚度矩阵 (输入).
 * @param M_in 质量矩阵 (输入).
 * @param neig_target 期望的特征值数量 (用于确定 lambda_cut-off).
 * @param threshold 求解器收敛阈值.
 * @param eig_vals 存储计算出的特征值 (输出).
 * @param eig_vecs 存储计算出的特征向量 (输出).
 * @param t_solve 存储求解所用时间 (输出).
 * @param mu_io 正则化参数 K (输入/输出 - 仅用于传出最终值).
 * @param sigma_io 正则化参数 M (输入/输出 - 仅用于传出最终值).
 * @return true 如果系统求解成功, 否则 false.
 */
template <typename MatrixType>
bool solve_reduced_system_with_regularization_opt(
    const MatrixType& K_in,
    const MatrixType& M_in,
    size_t neig_target,
    double threshold,
    Eigen::VectorXd& eig_vals,
    Eigen::MatrixXd& eig_vecs,
    double& t_solve,
    double& mu_io, // In/Out (仅用作 Out)
    double& sigma_io, // In/Out (仅用作 Out)
    size_t min_eig_id = 0,
    size_t maxits = 1000)
{
    // 使用 Eigen 的内置编译时检查
    constexpr bool is_sparse = std::is_base_of_v<Eigen::SparseMatrixBase<MatrixType>, MatrixType>;
    const char* matrix_type_str = is_sparse ? "Sparse" : "Dense";

    zcy::TIMING::TIC("solve_reduced_system_alg1", true);

    // Algorithm 1 中定义的常量
    const double alpha = 4.0;
    const double beta = 1e-6;
    const int max_search_retries = 10; // 增加一个安全限制

    // Algorithm 1 中的初始参数
    double mu = mu_io;
    double sigma = sigma_io;

    double lambda_min = 0.0;
    double lambda_cut_off = 0.0;

    // --- 仅在稀疏模式下预先创建单位矩阵 ---
    Eigen::SparseMatrix<double> I_K, I_M;
    if constexpr (is_sparse) {
        I_K.resize(K_in.rows(), K_in.cols());
        I_K.setIdentity();
        I_M.resize(M_in.rows(), M_in.cols());
        I_M.setIdentity();
    }

    // 内部求解函数 (lambda)，用于重复调用
    auto solve_reg = [&](double mu_val, double sigma_val) -> bool {
        // 复制输入矩阵以应用正则化
        MatrixType K_reg = K_in;
        MatrixType M_reg = M_in;

        // --- (编译时) 应用正则化 ---
        if (mu_val != 0.0) {
            if constexpr (is_sparse) {
                K_reg += mu_val * I_K;
            } else {
                K_reg.diagonal().array() += mu_val;
            }
        }
        if (sigma_val != 0.0) {
            if constexpr (is_sparse) {
                M_reg += sigma_val * I_M;
            } else {
                M_reg.diagonal().array() += sigma_val;
            }
        }

        try {
            // --- (编译时) 调用正确的求解器 ---

            if constexpr (is_sparse) {
                solve_minimal_eig_sparseB(K_reg, M_reg, neig_target, eig_vals, eig_vecs, 0.0, 100, threshold);
            } else {
                solve_minimal_eig(K_reg, M_reg, neig_target, eig_vals, eig_vecs, 0.0, 100, threshold);
            }

            if (eig_vals.size() < neig_target) {
                spdlog::warn("{} 求解器成功，但返回的特征值 ({}) 少于目标值 ({}).",
                    matrix_type_str, eig_vals.size(), neig_target);
                return false;
            }

            lambda_min = eig_vals[min_eig_id];
            lambda_cut_off = eig_vals[neig_target - 1];
            return true;

        } catch (const std::exception& e) {
            spdlog::warn("{} 求解失败 (μ={:.1e}, σ={:.1e}): {}",
                matrix_type_str, mu_val, sigma_val, e.what());
            return false;
        }
    };

    // --- Algorithm 1 逻辑 (现在是完全通用的) ---

    // 步骤 1: 初始尝试
    if (!solve_reg(mu, sigma)) {
        // 步骤 2: 初始失败，设置猜测值
        mu = 1e-3;
        sigma = 1e-7;
        spdlog::warn("μ=0, σ=0 求解失败。尝试 μ={:.1e}, σ={:.1e}", mu, sigma);

        // 步骤 3: 循环增大参数直到求解成功
        int retry_count = 0;
        while (!solve_reg(mu, sigma)) {
            if (retry_count++ > max_search_retries) {
                spdlog::error("在 {} 次尝试后仍未找到可行的正则化参数。", max_search_retries);
                t_solve = zcy::TIMING::TOC("solve_reduced_system_alg1", true);
                return false;
            }
            spdlog::warn("求解仍失败。增大参数: μ={:.1e}, σ={:.1e}", mu * 10.0, sigma * 10.0);
            mu *= 10.0;
            sigma *= 10.0;
        }
    }

    spdlog::info("找到可行解 (μ={:.1e}, σ={:.1e}). 开始调优.... (default number of zero eigen values = {})", mu, sigma, min_eig_id);

    spdlog::info("alpha = {}, beta = {}", alpha, beta);
    // 步骤 5: 调优 mu
    spdlog::info("adjust mu to < beta λ_min {}", beta * lambda_min);
    while (mu >= beta * lambda_min) {
        double old_mu = mu;
        mu /= 10.0;
        if (!solve_reg(mu, sigma)) {
            mu = old_mu;
            spdlog::info("调优 mu 失败 (μ={:.1e})。撤销并停止调优 mu。", mu);
            break;
        }
        spdlog::info("调优 mu 成功 (μ={:.1e}).", mu);
    }
    // 步骤 4: 调优 sigma
    spdlog::info("adjust mu/sigma to > alpha λ_cut_off {}", alpha * lambda_cut_off);
    while (sigma > std::numeric_limits<double>::min() && (mu / sigma <= alpha * lambda_cut_off)) {
        double old_sigma = sigma;
        sigma /= 10.0;
        if (!solve_reg(mu, sigma)) {
            sigma = old_sigma;
            spdlog::info("调优 sigma 失败 (σ={:.1e})。撤销并停止调优 sigma。", sigma);
            break;
        }
        spdlog::info("调优 sigma 成功 (σ={:.1e})。μ/σ={:.2e}", sigma, mu / sigma);
    }

    // 步骤 6: 返回结果
    spdlog::info("正则化调优完成。最终参数: μ={:.1e}, σ={:.1e}", mu, sigma);
    mu_io = mu;
    sigma_io = sigma;

    t_solve = zcy::TIMING::TOC("solve_reduced_system_alg1", true);
    return true;
}

}
