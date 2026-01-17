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

// decoupled
std::vector<interfaceModes> generate_interface_modes_input(const std::vector<cms_partition>& partitions, const std::vector<std::vector<Eigen::MatrixXd>>& modes);
std::vector<interfaceModes> generate_interface_modes_input(const std::vector<cms_partition>& partitions, const std::vector<Modes>& modes);

// coupled interface modes
std::vector<Modes> couple_interface_mdoes(const std::vector<interfaceModes>& decoupled_modes, const std::optional<std::vector<size_t>>& excitation_partitions = std::nullopt);

// Grouped solver to reuse factorization
void solve_boundary_modes_grouped(std::vector<interfaceModes>& iMs, const Eigen::SparseMatrix<double>& K);

// Grouped solver using chunked solve strategy
void solve_boundary_modes_grouped_chunked(std::vector<interfaceModes>& iMs, const Eigen::SparseMatrix<double>& K, size_t num_chunks = 8);

}
