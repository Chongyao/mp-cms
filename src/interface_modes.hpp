#pragma once
#include "cms.hpp"
#include "cms_partition.hpp"
#include <Eigen/CholmodSupport>
#include <Eigen/SparseCore>
#include <optional>
#include <vector>
namespace zcy {

struct interfaceModes{
    std::vector<size_t> inner_ids_, boundary_ids_;
    Eigen::MatrixXd bnd_field_;
    size_t excitation_partition_id_, excitation_substructure_id_;
    size_t response_partition_id, response_substructure_id;
};
struct Modes {
    std::vector<size_t> ids;
    Eigen::MatrixXd modes;
    Eigen::VectorXd vals;
    bool null_vals() const
    {
        return (vals.array() == -1).all();
    }
};

Eigen::MatrixXd solve_rhs_chunked(
    Eigen::CholmodSupernodalLLT<Eigen::SparseMatrix<double>>& solver,
    const Eigen::MatrixXd& B,
    size_t num_chunks = 24);

/* solve boundary modes
 * Kii^{-1} * Kib * bnd_field
 */
Eigen::MatrixXd solve_boundary_modes(const std::vector<size_t>& inner, const std::vector<size_t>& boundary, const Eigen::SparseMatrix<double>& K, const Eigen::MatrixXd& bnd_field);
Eigen::MatrixXd solve_boundary_modes_dynamic_expansion(const std::vector<size_t>& inner, const std::vector<size_t>& boundary, const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M, const Eigen::MatrixXd& bnd_field, const Eigen::VectorXd& eigen_values);

// decoupled
std::vector<interfaceModes> generate_interface_modes_input(const std::vector<cms_partition>& partitions, const std::vector<std::vector<Eigen::MatrixXd>>& modes);
std::vector<interfaceModes> generate_interface_modes_input(const std::vector<cms_partition>& partitions, const std::vector<Modes>& modes);
std::vector<Modes> gen_decoupled_interface_Modes(std::vector<cms_partition>& partitions, std::vector<std::vector<Eigen::MatrixXd>>& modes, const Eigen::SparseMatrix<double>& K);

// solve boundary modes by global eigen modes
Eigen::SparseMatrix<double> gen_boundary_modes_by_global_modes(const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M, const std::vector<cms_partition>& partitions, const Eigen::MatrixXd& gl_modes, const Eigen::VectorXd& eig_vals, std::vector<interfaceModes>& iMs);

// coupled interface modes
std::vector<Modes> couple_interface_mdoes(const std::vector<interfaceModes>& decoupled_modes, const std::optional<std::vector<size_t>>& excitation_partitions = std::nullopt);
std::vector<Modes> gen_coupled_interface_Modes(std::vector<cms_partition>& partitions, std::vector<std::vector<Eigen::MatrixXd>>& modes, const Eigen::SparseMatrix<double>& K, const std::optional<std::vector<size_t>>& excitation_partitions = std::nullopt);


// yjz
Eigen::SparseMatrix<double> get_interface_modes_globally(const std::vector<cms_partition>& partitions, const std::vector<cms_res>& results, const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M);

// tools
Eigen::SparseMatrix<double> assemble_modes(const std::vector<Modes>& ms, size_t num_dof);
void add_modes(std::vector<cms_partition>& partitions, std::vector<cms_res>& results, const std::vector<Modes>& ms, size_t ndof);
}
