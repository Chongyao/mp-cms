#pragma once
#include "cms_partition.hpp"
#include <Eigen/SparseCore>
namespace zcy {

class cms_modes {
public:
    cms_modes() = default;
    cms_modes(const cms_modes& other);
    cms_modes(const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M, const cms_partition& part, size_t num_eig_inner, int num_eig_bd);
    void permute_and_solve(double shift = 0, double threshold = 1e-10);
    void output_res();

    Eigen::SparseMatrix<double> assemble();

    Eigen::SparseMatrix<double> S_;
    std::vector<Eigen::MatrixXd> Phi_blk_;
    cms_partition part_;
    cms_res res_;
    Eigen::VectorXd get_time_cost_per_blk();

    struct memory_cost {
        memory_cost() = default;
        std::unordered_map<std::string, double> data;
    };
    memory_cost mc;
    struct time_cost {
        time_cost() = default;
        std::unordered_map<std::string, double> data;
        Eigen::VectorXd time_cost_per_block, schur_M_per_blk, schur_K_per_blk;
        time_cost(size_t num_block)
        {
            time_cost_per_block = Eigen::VectorXd::Zero(num_block);
            schur_M_per_blk = Eigen::VectorXd::Zero(num_block);
            schur_K_per_blk = Eigen::VectorXd::Zero(num_block);
        }
    };
    time_cost tc;

    size_t num_block, num_eig_inner, num_eig_bd;

    void shrink(size_t n);

private:
    std::vector<size_t> order, offset;
    Eigen::SparseMatrix<double> K_, M_;
    Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic> permute_;

    size_t ni, nb;
    Eigen::MatrixXd vals_blk_;
    Eigen::MatrixXd Phi_bd_;
    Eigen::MatrixXd LTinvib_;
};

std::tuple<Eigen::SparseMatrix<double>, Eigen::SparseMatrix<double>> computeReduceMatrixByBlockMatrix(
    Eigen::SparseMatrix<double>& K,
    Eigen::SparseMatrix<double>& M,
    std::vector<cms_partition>& partitions,
    std::vector<cms_res>& results);

std::tuple<std::vector<Eigen::Triplet<double>>, std::vector<Eigen::Triplet<double>>>
computeOffDiagonalBlocksMultiPartition(
    const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M,
    const cms_partition& partitionA, const cms_res& resultA,
    const cms_partition& partitionB, const cms_res& resultB,
    const std::vector<size_t>& pgptr, const std::vector<size_t>& rgptr,
    int par_i, int par_j, bool adjoint = true);

std::tuple<Eigen::SparseMatrix<double>, Eigen::SparseMatrix<double>> computeReduceMatrixByBlockMatrixMPI(
    Eigen::SparseMatrix<double>& K,
    Eigen::SparseMatrix<double>& M,
    std::vector<cms_partition>& partitions,
    std::vector<cms_res>& results);

}
