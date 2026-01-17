/**
 * @file apply_boundary_condition.cpp
 * @brief Utility to apply boundary conditions to existing matrix pencil (K, M)
 *
 * This program reads K and M matrices from files, applies boundary conditions
 * using the penalty method, and writes the modified matrices back.
 *
 * Supports:
 * - Penalty method: Add large value to diagonal of K for fixed DOFs
 * - Geometric boundary condition: Fix DOFs where coordinate < or > threshold
 */

#include "save_spm.hpp"
#include "read_mesh_with_origin_ids.hpp"
#include "vtk.h"
#include <Eigen/Core>
#include <Eigen/Sparse>
#include <boost/program_options.hpp>
#include <fmt/core.h>
#include <iostream>
#include <spdlog/spdlog.h>
#include <vector>

namespace po = boost::program_options;

// Boundary condition types
enum class BCType {
    NONE,       // No boundary condition
    PENALTY,    // Penalty method: add large value to diagonal
};

BCType parse_bc_type(const std::string& s) {
    if (s == "none") return BCType::NONE;
    if (s == "penalty") return BCType::PENALTY;
    throw std::runtime_error("Unknown BC type: " + s + ". Use 'none' or 'penalty'.");
}

// Find fixed DOF indices based on vertex positions
// axis: 0=x, 1=y, 2=z
// comparison: "lt" (x < threshold), "gt" (x > threshold)
std::vector<size_t> find_fixed_dofs(
    const Eigen::Matrix<double, 3, Eigen::Dynamic>& verts,
    int axis,
    const std::string& comparison,
    double threshold,
    int dofs_per_node  // 1 for Laplace, 3 for elasticity
) {
    std::vector<size_t> fixed_dofs;
    fixed_dofs.reserve(verts.cols() * dofs_per_node / 10);  // Estimate 10% fixed

    for (Eigen::Index i = 0; i < verts.cols(); ++i) {
        bool is_fixed = false;
        if (comparison == "lt") {
            is_fixed = verts(axis, i) < threshold;
        } else if (comparison == "gt") {
            is_fixed = verts(axis, i) > threshold;
        } else {
            throw std::runtime_error("Unknown comparison: " + comparison + ". Use 'lt' or 'gt'.");
        }

        if (is_fixed) {
            for (int d = 0; d < dofs_per_node; ++d) {
                fixed_dofs.push_back(i * dofs_per_node + d);
            }
        }
    }

    return fixed_dofs;
}

// Apply penalty method to fix DOFs
void apply_penalty_bc(
    Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t>& K,
    Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t>& M,
    const std::vector<size_t>& fixed_dofs,
    double penalty_factor = 1e10
) {
    if (fixed_dofs.empty()) {
        spdlog::warn("No DOFs to fix. Boundary condition not applied.");
        return;
    }

    // Find maximum diagonal element of K for scaling
    double max_diag = 0.0;
    for (int i = 0; i < K.outerSize(); ++i) {
        for (Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t>::InnerIterator it(K, i); it; ++it) {
            if (it.row() == it.col()) {
                max_diag = std::max(max_diag, std::abs(it.value()));
            }
        }
    }

    double penalty = max_diag * penalty_factor;
    spdlog::info("Applying penalty BC: {} fixed DOFs, penalty = {:.2e}", fixed_dofs.size(), penalty);

    for (size_t dof : fixed_dofs) {
        if (dof < static_cast<size_t>(K.rows())) {
            K.coeffRef(dof, dof) += penalty;
            // Keep M diagonal as is for eigenvalue problem
            // The large K diagonal will push eigenvalue to very high value
        }
    }
}

template <int nv>
void read_mesh_vertices(
    const std::string& vtk_path,
    Eigen::Matrix<double, 3, Eigen::Dynamic>& verts
) {
    Eigen::Matrix<int, nv, Eigen::Dynamic> ele;
    if constexpr (nv == 8) {
        mesh_read_from_vtk<8>(vtk_path.c_str(), verts, ele);
    } else if constexpr (nv == 4) {
        mesh_read_from_vtk<4>(vtk_path.c_str(), verts, ele);
    } else if constexpr (nv == 3) {
        mesh_read_from_vtk<3>(vtk_path.c_str(), verts, ele);
    }
}

int main(int argc, char** argv)
{
    po::options_description desc("Apply Boundary Condition - Allowed options");
    desc.add_options()
        ("help,h", "produce help message")
        ("matrix-path", po::value<std::string>()->required(), "path to matrix directory containing K_ele.csc and M_ele.csc")
        ("vtk-path", po::value<std::string>()->required(), "path to the VTK mesh file (for geometry)")
        ("element-type,t", po::value<std::string>()->required(), "element type: hex, tet, or tri")
        ("problem-type,p", po::value<std::string>()->default_value("elas"), "problem type: elas or lap")
        ("bc-type", po::value<std::string>()->default_value("penalty"), "boundary condition type: none or penalty")
        ("bc-axis", po::value<int>()->default_value(0), "axis for BC: 0=x, 1=y, 2=z")
        ("bc-comparison", po::value<std::string>()->default_value("lt"), "comparison for BC: lt (less than) or gt (greater than)")
        ("bc-threshold", po::value<double>()->required(), "threshold value for BC (e.g., x < threshold)")
        ("penalty-factor", po::value<double>()->default_value(1e10), "penalty factor for penalty method")
        ("output-suffix", po::value<std::string>()->default_value("_bc"), "suffix for output matrix files (e.g., K_ele_bc.csc)");

    po::variables_map vm;
    try {
        po::store(po::parse_command_line(argc, argv, desc), vm);
        if (vm.count("help")) {
            std::cout << desc << "\n";
            return 0;
        }
        po::notify(vm);
    } catch (const po::error& e) {
        std::cerr << "Error: " << e.what() << "\n";
        std::cerr << desc << "\n";
        return 1;
    }

    std::string matrix_path = vm["matrix-path"].as<std::string>();
    std::string vtk_path = vm["vtk-path"].as<std::string>();
    std::string element_type = vm["element-type"].as<std::string>();
    std::string problem_type = vm["problem-type"].as<std::string>();
    BCType bc_type = parse_bc_type(vm["bc-type"].as<std::string>());
    int bc_axis = vm["bc-axis"].as<int>();
    std::string bc_comparison = vm["bc-comparison"].as<std::string>();
    double bc_threshold = vm["bc-threshold"].as<double>();
    double penalty_factor = vm["penalty-factor"].as<double>();
    std::string output_suffix = vm["output-suffix"].as<std::string>();

    // Validate inputs
    if (element_type != "hex" && element_type != "tet" && element_type != "tri") {
        throw std::runtime_error("Element type must be hex, tet, or tri.");
    }
    if (problem_type != "elas" && problem_type != "lap") {
        throw std::runtime_error("Problem type must be elas or lap.");
    }
    if (bc_axis < 0 || bc_axis > 2) {
        throw std::runtime_error("bc-axis must be 0 (x), 1 (y), or 2 (z).");
    }
    if (bc_comparison != "lt" && bc_comparison != "gt") {
        throw std::runtime_error("bc-comparison must be 'lt' or 'gt'.");
    }

    // Print configuration
    const char* axis_names[] = {"x", "y", "z"};
    spdlog::info("Apply Boundary Condition Utility");
    spdlog::info("Matrix path: {}", matrix_path);
    spdlog::info("VTK path: {}", vtk_path);
    spdlog::info("Element type: {}", element_type);
    spdlog::info("Problem type: {}", problem_type);
    if (bc_type != BCType::NONE) {
        spdlog::info("Boundary condition: {} ({} {} {})",
                     vm["bc-type"].as<std::string>(),
                     axis_names[bc_axis], bc_comparison, bc_threshold);
        spdlog::info("Penalty factor: {:.2e}", penalty_factor);
    }
    spdlog::info("Output suffix: {}", output_suffix);

    // Read mesh vertices
    Eigen::Matrix<double, 3, Eigen::Dynamic> verts;
    if (element_type == "hex") {
        read_mesh_vertices<8>(vtk_path, verts);
    } else if (element_type == "tet") {
        read_mesh_vertices<4>(vtk_path, verts);
    } else {
        read_mesh_vertices<3>(vtk_path, verts);
    }
    spdlog::info("Read mesh with {} vertices", verts.cols());

    // Read K and M matrices
    Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> K, M;
    std::string K_path = fmt::format("{}/K_ele.csc", matrix_path);
    std::string M_path = fmt::format("{}/M_ele.csc", matrix_path);

    spdlog::info("Reading K from: {}", K_path);
    zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>(K_path.c_str(), K);
    spdlog::info("Reading M from: {}", M_path);
    zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>(M_path.c_str(), M);

    spdlog::info("K matrix size: {} x {}, nnz: {}", K.rows(), K.cols(), K.nonZeros());
    spdlog::info("M matrix size: {} x {}, nnz: {}", M.rows(), M.cols(), M.nonZeros());

    // Apply boundary conditions
    if (bc_type == BCType::PENALTY) {
        int dofs_per_node = (problem_type == "elas") ? 3 : 1;
        auto fixed_dofs = find_fixed_dofs(verts, bc_axis, bc_comparison, bc_threshold, dofs_per_node);
        spdlog::info("Found {} fixed DOFs ({}% of total)",
                     fixed_dofs.size(),
                     100.0 * fixed_dofs.size() / K.rows());
        apply_penalty_bc(K, M, fixed_dofs, penalty_factor);
    }

    // Write modified matrices
    std::string K_out_path = fmt::format("{}/K_ele{}.csc", matrix_path, output_suffix);
    std::string M_out_path = fmt::format("{}/M_ele{}.csc", matrix_path, output_suffix);

    spdlog::info("Writing K to: {}", K_out_path);
    zcy::io::write_large_spm(K_out_path.c_str(), K);
    spdlog::info("Writing M to: {}", M_out_path);
    zcy::io::write_large_spm(M_out_path.c_str(), M);

    spdlog::info("Boundary condition applied successfully!");
    return 0;
}
