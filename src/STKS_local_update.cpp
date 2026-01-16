#include "STKS_local_update.hpp"
#include "spdlog/spdlog.h"
#include "Eigen_ext.hpp"
#include "timer.hpp"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <stdexcept>

// 假设 Modes 定义如下，请根据实际情况调整引用
// #include "modes.hpp"
struct Modes {
    std::vector<size_t> ids;
    Eigen::MatrixXd modes;
    Eigen::VectorXd vals;
    bool null_vals() const { return (vals.array() == -1).all(); }
};

// 假设你有辅助函数 extractSparseBlock，这里声明一下以通过编译
// Eigen::SparseMatrix<double, Eigen::RowMajor> extractSparseBlock(const Eigen::SparseMatrix<double>& mat, const std::vector<size_t>& rows, const std::vector<size_t>& cols);
// 这里为了代码完整，我不提供 extractSparseBlock 的具体实现，假定它已存在。

namespace zcy {

// -----------------------------------------------------------------------------
// 快速更新核心逻辑 (借鉴 fill_blk 思路)
// -----------------------------------------------------------------------------
void ReducedMatrixUpdater::update_sparse_block_fast(
    Eigen::SparseMatrix<double>& sparse_mat,
    const Eigen::MatrixXd& dense_block,
    size_t start_row,
    size_t start_col,
    bool is_transpose)
{
    if (!sparse_mat.isCompressed()) {
        throw std::runtime_error("Sparse matrix must be compressed for fast update.");
    }

    double* values = sparse_mat.valuePtr();
    int* innerIndices = sparse_mat.innerIndexPtr();
    int* outerStarts = sparse_mat.outerIndexPtr();

    int rows = is_transpose ? dense_block.cols() : dense_block.rows();
    int cols = is_transpose ? dense_block.rows() : dense_block.cols();

    // 遍历 Dense Block 的每一列
    for (int c = 0; c < cols; ++c) {
        int global_col = static_cast<int>(start_col) + c;
        
        int col_start_idx = outerStarts[global_col];
        int col_end_idx = outerStarts[global_col + 1];

        // 1. 先定位到该列中 Block 的起始位置 (二分查找)
        //    找到第一个 >= start_row 的元素
        int* current_row_ptr = std::lower_bound(
            innerIndices + col_start_idx,
            innerIndices + col_end_idx,
            static_cast<int>(start_row)
        );

        // 获取当前在 values 数组中的偏移量
        int current_val_offset = static_cast<int>(std::distance(innerIndices, current_row_ptr));

        // 2. 遍历 Dense Block 该列的所有行
        for (int r = 0; r < rows; ++r) {
            int target_row = static_cast<int>(start_row) + r;
            
            // 获取要写入的值
            double val = is_transpose ? dense_block(c, r) : dense_block(r, c);

            // 3. 安全检查：稀疏矩阵中是否存在该位置？
            //    检查指针是否越界，以及行索引是否匹配
            if (current_row_ptr < innerIndices + col_end_idx && *current_row_ptr == target_row) {
                // [命中] 结构存在，直接更新值
                values[current_val_offset] = val;
                
                // 指针后移，准备检查下一行
                current_row_ptr++;
                current_val_offset++;
            } else {
                // [未命中] 稀疏矩阵中缺失了该元素（即该位置是 Structural Zero）
                // 这种情况发生于 full_compute 时该值为 0 被 prune 掉了。
                
                // 如果我们现在试图写入一个非零值，这不仅是 mismatch，更是逻辑错误（结构变了）
                if (std::abs(val) > 1e-12) {
                    // 可以在这里加个断点或日志，这说明初始化时的稀疏结构无法容纳新的非零值
                     spdlog::error("Structural mismatch at ({}, {})! Init was 0, New is {}", target_row, global_col, val);
                }
                // 如果 val 是 0，则直接跳过，符合逻辑
            }
        }
    }
}


// -----------------------------------------------------------------------------
// 主计算入口
// -----------------------------------------------------------------------------
std::tuple<const Eigen::SparseMatrix<double>&, const Eigen::SparseMatrix<double>&>
ReducedMatrixUpdater::compute(
    const Eigen::SparseMatrix<double>& K,
    const Eigen::SparseMatrix<double>& M,
    const std::vector<Modes>& modes,
    const std::vector<bool>& is_dirty)
{
    size_t num_blocks = modes.size();

    // 检查是否需要全量重算：
    // 1. 尚未初始化
    // 2. 块的数量发生了变化（拓扑改变）
    // 3. m_block_offsets 为空
    bool need_full_compute = !m_is_initialized || m_block_offsets.size() != num_blocks + 1;

    if (need_full_compute) {
        full_compute(K, M, modes);
    } else {
        // 部分更新
        spdlog::info("partial update STKS");
        partial_update(K, M, modes, is_dirty);
    }

    return { m_K_reduced, m_M_reduced };
}

// -----------------------------------------------------------------------------
// 全量计算 (初始化结构 + 数值)
// -----------------------------------------------------------------------------
void ReducedMatrixUpdater::full_compute(
    const Eigen::SparseMatrix<double>& K,
    const Eigen::SparseMatrix<double>& M,
    const std::vector<Modes>& modes)
{
    size_t num_blocks = modes.size();

    // 1. 计算 Offsets
    m_block_offsets.assign(num_blocks + 1, 0);
    for (size_t i = 0; i < num_blocks; ++i) {
        m_block_offsets[i + 1] = m_block_offsets[i] + modes[i].modes.cols();
    }
    size_t reduceSize = m_block_offsets.back();

    // 2. 准备 Triplets (Thread-local)
    int max_threads = omp_get_max_threads();
    std::vector<std::vector<Eigen::Triplet<double>>> local_tripletsK(max_threads);
    std::vector<std::vector<Eigen::Triplet<double>>> local_tripletsM(max_threads);

// 3. 并行计算
#pragma omp parallel for schedule(dynamic)
    for (size_t i = 0; i < num_blocks; ++i) {
        int thread_id = omp_get_thread_num();
        for (size_t j = i; j < num_blocks; ++j) {
            const auto& modes_i = modes[i];
            const auto& modes_j = modes[j];

            size_t start_row = m_block_offsets[i];
            size_t start_col = m_block_offsets[j];
            int rows = modes_i.modes.cols();
            int cols = modes_j.modes.cols();

            // Case A: 对角块且有特征值 (Inner Modes)
            if (i == j && !modes_i.null_vals()) {
                for (int k = 0; k < rows; ++k) {
                    local_tripletsK[thread_id].emplace_back(start_row + k, start_col + k, modes_i.vals(k));
                    local_tripletsM[thread_id].emplace_back(start_row + k, start_col + k, 1.0);
                }
                // 重要：即使是对角阵，我们也要把非对角位置填0占位吗？
                // 通常 CMS 中 Internal Modes 是正交的，所以这里只填对角线即可。
                // 如果为了极致的通用性，防止未来 update 变成非对角，这里需要填满 dense block 的 0。
                // 但根据你的场景，Internal Modes 的正交性通常是保持的。这里保持只填对角线。
                continue;
            }

            // Case B: 投影计算
            // 提取子矩阵
            // 注意：这里需要调用你自己的 extractSparseBlock 函数
            Eigen::SparseMatrix<double, Eigen::RowMajor> K_ij = extractSparseBlock(K, modes_i.ids, modes_j.ids);
            Eigen::SparseMatrix<double, Eigen::RowMajor> M_ij = extractSparseBlock(M, modes_i.ids, modes_j.ids);

            // 投影: Phi_i^T * K_ij * Phi_j
            // 即使 K_ij 为空，我们也要计算（结果为0矩阵），并把这些0加入 Triplet，
            // 这样 Sparse Matrix 就会分配空间，方便后续 update_sparse_block_fast 写入非0值。
            // 这是一个策略选择：
            // 策略1 (Compact): 只存非0。如果update变非0，无法快速写入。
            // 策略2 (Reserved): 只要有物理连接 (extractBlock非空 或者 逻辑上相邻)，就存全Dense块。

            // 这里采用策略2的变体：如果 extractBlock 结果非空（意味着物理上有重叠/连接），
            // 则预留整个 Dense Block 的空间。

            bool physically_connected = (K_ij.nonZeros() > 0 || M_ij.nonZeros() > 0);

            if (physically_connected) {
                Eigen::MatrixXd K_tilde = modes_i.modes.transpose() * (K_ij * modes_j.modes);
                Eigen::MatrixXd M_tilde = modes_i.modes.transpose() * (M_ij * modes_j.modes);

                // 添加到 Triplet (Dense Fill)
                for (int r = 0; r < rows; ++r) {
                    for (int c = 0; c < cols; ++c) {
                        // 即使是 0 也添加 (Explicit Zeros)，为了占位
                        // 优化：如果非零元数量真的很少，可以加个阈值判断。
                        // 但为了 Fast Update 安全，建议全部添加。
                        local_tripletsK[thread_id].emplace_back(start_row + r, start_col + c, K_tilde(r, c));
                        local_tripletsM[thread_id].emplace_back(start_row + r, start_col + c, M_tilde(r, c));

                        if (i != j) { // 对称部分
                            local_tripletsK[thread_id].emplace_back(start_col + c, start_row + r, K_tilde(r, c));
                            local_tripletsM[thread_id].emplace_back(start_col + c, start_row + r, M_tilde(r, c));
                        }
                    }
                }
            }
        }
    }

    // 4. 合并并构建矩阵
    std::vector<Eigen::Triplet<double>> tripletsK, tripletsM;
    size_t total_K = 0, total_M = 0;
    for (const auto& v : local_tripletsK)
        total_K += v.size();
    for (const auto& v : local_tripletsM)
        total_M += v.size();
    tripletsK.reserve(total_K);
    tripletsM.reserve(total_M);

    for (const auto& local_K : local_tripletsK)
        tripletsK.insert(tripletsK.end(), local_K.begin(), local_K.end());
    for (const auto& local_M : local_tripletsM)
        tripletsM.insert(tripletsM.end(), local_M.begin(), local_M.end());

    m_K_reduced.resize(reduceSize, reduceSize);
    m_M_reduced.resize(reduceSize, reduceSize);

    m_K_reduced.setFromTriplets(tripletsK.begin(), tripletsK.end());
    m_M_reduced.setFromTriplets(tripletsM.begin(), tripletsM.end());

    m_K_reduced.makeCompressed();
    m_M_reduced.makeCompressed();

    m_is_initialized = true;
}

// -----------------------------------------------------------------------------
// 增量更新 (利用 Fast Block Update)
// -----------------------------------------------------------------------------
void ReducedMatrixUpdater::partial_update(
    const Eigen::SparseMatrix<double>& K,
    const Eigen::SparseMatrix<double>& M,
    const std::vector<Modes>& modes,
    const std::vector<bool>& is_dirty)
{
    size_t num_blocks = modes.size();

    // Count dirty blocks for logging
    size_t dirty_count = std::count(is_dirty.begin(), is_dirty.end(), true);
    size_t pairs_updated = 0;
    size_t pairs_skipped_zero = 0;

#pragma omp parallel for schedule(dynamic) reduction(+:pairs_updated, pairs_skipped_zero)
    for (size_t i = 0; i < num_blocks; ++i) {
        for (size_t j = i; j < num_blocks; ++j) {

            // 只有当两个块中至少有一个是脏的，才需要更新连接关系
            if (!is_dirty[i] && !is_dirty[j]) {
                continue;
            }

            const auto& modes_i = modes[i];
            const auto& modes_j = modes[j];

            // Case A: 对角块且有特征值
            if (i == j && !modes_i.null_vals()) {
                // 对于 Internal Modes，如果子结构变了，特征值变了，直接更新对角线
                size_t start = m_block_offsets[i];
                for (int k = 0; k < modes_i.vals.size(); ++k) {
                    m_K_reduced.coeffRef(start + k, start + k) = modes_i.vals(k);
                    m_M_reduced.coeffRef(start + k, start + k) = 1.0;
                }
                pairs_updated++;
                continue;
            }

            // Case B: 投影更新
            Eigen::SparseMatrix<double, Eigen::RowMajor> K_ij = extractSparseBlock(K, modes_i.ids, modes_j.ids);
            Eigen::SparseMatrix<double, Eigen::RowMajor> M_ij = extractSparseBlock(M, modes_i.ids, modes_j.ids);

            Eigen::MatrixXd K_tilde, M_tilde;
            int rows = modes_i.modes.cols();
            int cols = modes_j.modes.cols();

            if (K_ij.nonZeros() == 0 && M_ij.nonZeros() == 0) {
                // Skip zero blocks - no need to update
                pairs_skipped_zero++;
                continue;
            } else {
                K_tilde = modes_i.modes.transpose() * (K_ij * modes_j.modes);
                M_tilde = modes_i.modes.transpose() * (M_ij * modes_j.modes);
            }

            // 写入 Global Sparse Matrix
            size_t start_row = m_block_offsets[i];
            size_t start_col = m_block_offsets[j];

            update_sparse_block_fast(m_K_reduced, K_tilde, start_row, start_col, false);
            update_sparse_block_fast(m_M_reduced, M_tilde, start_row, start_col, false);

            if (i != j) {
                update_sparse_block_fast(m_K_reduced, K_tilde, start_col, start_row, true);
                update_sparse_block_fast(m_M_reduced, M_tilde, start_col, start_row, true);
            }
            pairs_updated++;
        }
    }
    spdlog::info("partial_update: {} dirty blocks, {} pairs updated, {} zero blocks skipped", dirty_count, pairs_updated, pairs_skipped_zero);
}

// -----------------------------------------------------------------------------
// 序列化 (示例实现)
// -----------------------------------------------------------------------------
void ReducedMatrixUpdater::save(const std::string& path) const
{
    // 这是一个简单的二进制 dump 示例，实际请使用更健壮的库
    std::ofstream out(path, std::ios::binary);
    if (!out) {
        spdlog::error("open {} fail.", path);
        return;
    }

    // 1. 保存 offsets
    size_t size = m_block_offsets.size();
    out.write((char*)&size, sizeof(size_t));
    out.write((char*)m_block_offsets.data(), size * sizeof(size_t));

    // 2. 保存 Sparse Matrix (Rows, Cols, NNZ, Outer, Inner, Values)
    auto save_mat = [&](const Eigen::SparseMatrix<double>& mat) {
        long rows = mat.rows();
        long cols = mat.cols();
        long nnz = mat.nonZeros();
        out.write((char*)&rows, sizeof(long));
        out.write((char*)&cols, sizeof(long));
        out.write((char*)&nnz, sizeof(long));
        out.write((char*)mat.outerIndexPtr(), (cols + 1) * sizeof(int));
        out.write((char*)mat.innerIndexPtr(), nnz * sizeof(int));
        out.write((char*)mat.valuePtr(), nnz * sizeof(double));
    };

    save_mat(m_K_reduced);
    save_mat(m_M_reduced);

    // 保存初始化状态
    out.write((char*)&m_is_initialized, sizeof(bool));
    out.close();
}

void ReducedMatrixUpdater::load(const std::string& path)
{
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        spdlog::error("load {} to STKS fail.", path);
        return;
    }

    // 1. 加载 offsets
    size_t size;
    in.read((char*)&size, sizeof(size_t));
    m_block_offsets.resize(size);
    in.read((char*)m_block_offsets.data(), size * sizeof(size_t));

    // 2. 加载 Sparse Matrix
    auto load_mat = [&](Eigen::SparseMatrix<double>& mat) {
        long rows, cols, nnz;
        in.read((char*)&rows, sizeof(long));
        in.read((char*)&cols, sizeof(long));
        in.read((char*)&nnz, sizeof(long));

        mat.resize(rows, cols);
        mat.makeCompressed(); // 分配默认大小
        mat.resizeNonZeros(nnz); // 重新分配非零元空间

        in.read((char*)mat.outerIndexPtr(), (cols + 1) * sizeof(int));
        in.read((char*)mat.innerIndexPtr(), nnz * sizeof(int));
        in.read((char*)mat.valuePtr(), nnz * sizeof(double));
        mat.finalize();
    };

    load_mat(m_K_reduced);
    load_mat(m_M_reduced);

    in.read((char*)&m_is_initialized, sizeof(bool));
}

} // namespace zcy
