#pragma once

#include "interface_modes.hpp"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <string>
#include <tuple>
#include <vector>

namespace zcy {

class ReducedMatrixUpdater {
public:
    ReducedMatrixUpdater() = default;
    ~ReducedMatrixUpdater() = default;

    /**
     * @brief 计算或更新归缩矩阵 (Thread-Safe parallel execution)
     * * @param K 全局稀疏刚度矩阵
     * @param M 全局稀疏质量矩阵
     * @param modes 所有子结构的模态列表
     * @param is_dirty 脏标记列表 (true 表示该子结构发生了变化)
     * @return std::tuple<const Eigen::SparseMatrix<double>&, const Eigen::SparseMatrix<double>&> 返回更新后的 K 和 M 的引用
     */
    std::tuple<const Eigen::SparseMatrix<double>&, const Eigen::SparseMatrix<double>&>
    compute(
        const Eigen::SparseMatrix<double>& K,
        const Eigen::SparseMatrix<double>& M,
        const std::vector<Modes>& modes,
        const std::vector<bool>& is_dirty);

    // 序列化接口 (示例，需要根据你的具体序列化库实现)
    void save(const std::string& path) const;
    void load(const std::string& path);

private:
    // 状态数据
    bool m_is_initialized = false;
    Eigen::SparseMatrix<double> m_K_reduced;
    Eigen::SparseMatrix<double> m_M_reduced;
    std::vector<size_t> m_block_offsets;

    // 内部函数：全量计算并构建稀疏结构
    void full_compute(
        const Eigen::SparseMatrix<double>& K,
        const Eigen::SparseMatrix<double>& M,
        const std::vector<Modes>& modes);

    // 内部函数：增量更新数值
    void partial_update(
        const Eigen::SparseMatrix<double>& K,
        const Eigen::SparseMatrix<double>& M,
        const std::vector<Modes>& modes,
        const std::vector<bool>& is_dirty);

    // 内部静态函数：快速将 Dense Block 写入已压缩的 Sparse Matrix
    static void update_sparse_block_fast(
        Eigen::SparseMatrix<double>& sparse_mat,
        const Eigen::MatrixXd& dense_block,
        size_t start_row,
        size_t start_col,
        bool is_transpose = false // 是否需要转置写入 (用于对称块)
    );
};

} // namespace zcy
