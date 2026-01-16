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
// int component_mode_synthesis(

//     const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M,
//     const cms_partition& part,
//     size_t num_eig_inner, int num_eig_bd,
//     size_t num_eig_target,
//     Eigen::VectorXd& cms_vals, Eigen::MatrixXd& cms_vecs);

Eigen::SparseMatrix<double>
component_mode_synthesis_subspace(
    const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M,
    const cms_partition& part,
    size_t num_eig_inner, int num_eig_bd);

int solve_eig_by_subspace(
    const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M,
    const Eigen::SparseMatrix<double>& T,
    size_t num_eig_target,
    Eigen::VectorXd& cms_vals, Eigen::MatrixXd& cms_vecs,
    double threshold,
    double shift = 0);

int solve_eig_by_subspace(
    const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M,
    const Eigen::MatrixXd& T,
    size_t num_eig_target,
    Eigen::VectorXd& cms_vals, Eigen::MatrixXd& cms_vecs,
    double threshold,
    double shift = 0, bool isOrth = true);

int solve_eig_for_single_part(
    const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M,
    cms_modes& cm, size_t num_eig_target,
    Eigen::VectorXd& cms_vals, Eigen::MatrixXd& cms_vecs,
    double threshold, double shift);

// Assyme ids in blk are sorted
std::tuple<Eigen::SparseMatrix<double>, Eigen::SparseMatrix<double>> computeReduceMatrixByBlockMatrix(
    Eigen::SparseMatrix<double>& K,
    Eigen::SparseMatrix<double>& M,
    std::vector<cms_partition>& partitions,
    std::vector<cms_res>& results);

// Assyme ids in blk are sorted
// std::vector<Eigen::Triplet<double>> computeOffDiagonalBlocksMultiPartition(
//     cms_partition partitionA,
//     cms_res resultA,
//     cms_partition partitionB,
//     cms_res resultB);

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

int solve_eig_by_subspace_filter_zero(const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M,
    const Eigen::MatrixXd& T,
    size_t num_eig_target,
    Eigen::VectorXd& cms_vals, Eigen::MatrixXd& cms_vecs,
    double threshold, double shift);

int solve_eig_by_subspace_compensate_nullspace(const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M,
    const Eigen::MatrixXd& T,
    size_t num_eig_target,
    Eigen::VectorXd& cms_vals, Eigen::MatrixXd& cms_vecs,
    double threshold, double shift);

Eigen::SparseMatrix<double> combine_subspace(const Eigen::SparseMatrix<double>& S0, const Eigen::SparseMatrix<double>& S1);
Eigen::SparseMatrix<double> Gram_Schmidt_orthogonalization_zcy(const Eigen::SparseMatrix<double>& A);
Eigen::MatrixXd Gram_Schmidt_orthogonalization(const Eigen::MatrixXd& A);
Eigen::SparseMatrix<double> Gram_Schmidt_orthogonalization(const Eigen::SparseMatrix<double>& A);

Eigen::MatrixXd Gram_Schmidt_orthogonalization_2(const Eigen::SparseMatrix<double>& A);

Eigen::MatrixXd LapackOrth(Eigen::MatrixXd& A);
std::tuple<Eigen::MatrixXd, Eigen::MatrixXd> computeReduceMatrixByDirectProduct(
    Eigen::SparseMatrix<double>& K,
    Eigen::SparseMatrix<double>& M,
    std::vector<cms_partition>& partitions,
    std::vector<cms_res>& results);
}
