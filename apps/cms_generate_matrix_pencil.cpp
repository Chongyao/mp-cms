#include "fem_mesh_io.hpp"
#include "save_spm.hpp"
#include "laplace_3d.h"
#include "linear_elasticity_tet.hpp"
#include "vtk.h"
#include <Eigen/Core>
#include <boost/program_options.hpp>
#include <fmt/core.h>
#include <iostream>

#define YOUNG_MODULE 1e8
#define POISSON_RATIO 0.3
#define DENSITY 8e2

using namespace std;
namespace po = boost::program_options;

template <int nv>
void process_mesh_matrix(const std::string& out_path,
    const std::string vtk_path,
    bool use_consistent_mass,
    const std::string& problem_type)
{
    Eigen::Matrix<double, 3, Eigen::Dynamic> verts;
    Eigen::Matrix<size_t, nv, Eigen::Dynamic> ele;

    if constexpr (nv == 8) {
        zcy::read_hex_mesh_from_vtk(verts, ele, vtk_path);
    } else if constexpr (nv == 4) {
        zcy::read_tet_mesh_from_vtk(verts, ele, vtk_path);
    } else if constexpr (nv == 3) {
        zcy::read_tri_mesh_from_vtk(verts, ele, vtk_path);
    } else {
        throw std::runtime_error("Unsupported element type with " + std::to_string(nv) + " vertices.");
    }

    Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> K, M;

    if (problem_type == "elas") {
        if constexpr (nv == 4) {
            // Use lightweight tet elasticity implementation
            zcy::LinearElasticityTet<std::ptrdiff_t>(
                verts, ele, YOUNG_MODULE, POISSON_RATIO, DENSITY,
                use_consistent_mass, K, M);
        } else if constexpr (nv == 3) {
            // For triangle mesh, use Laplace-Beltrami (scaled)
            LaplaceBeltrami3DTriangleMesh<Eigen::ColMajor, std::ptrdiff_t>(verts, ele.template cast<int>(), K, M);
            K *= 1e2;
        } else {
            throw std::runtime_error("Hex elasticity not yet implemented in lightweight version.");
        }
    } else { // lap
        if constexpr (nv == 4) {
            Eigen::VectorXd mtr = Eigen::VectorXd::Ones(ele.cols());
            LaplaceBeltrami3DTetrahedonMesh<Eigen::ColMajor, std::ptrdiff_t>(
                verts, ele.template cast<int>(), mtr, K, M);
        } else if constexpr (nv == 3) {
            LaplaceBeltrami3DTriangleMesh<Eigen::ColMajor, std::ptrdiff_t>(verts, ele.template cast<int>(), K, M);
        } else {
            throw std::runtime_error("Hex laplace not yet implemented.");
        }
    }

    zcy::io::write_large_spm(fmt::format("{}/K_ele.csc", out_path).c_str(), K);
    zcy::io::write_large_spm(fmt::format("{}/M_ele.csc", out_path).c_str(), M);

    {
        Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> K_test, M_test;
        zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>(fmt::format("{}/K_ele.csc", out_path).c_str(), K_test);
        zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>(fmt::format("{}/M_ele.csc", out_path).c_str(), M_test);
        spdlog::info("error of K = {}, of M = {}", (K - K_test).norm(), (M - M_test).norm());
    }

    std::cout << "Generated " << problem_type << " matrix files:\n";
    std::cout << "  K matrix: " << out_path << "/K_ele.csc\n";
    std::cout << "  M matrix: " << out_path << "/M_ele.csc\n";
}

int main(int argc, char** argv)
{
    po::options_description desc("Matrix Pencil Generator - Allowed options");
    desc.add_options()("help,h", "produce help message")("out-dir,o", po::value<std::string>()->required(), "set output directory")("vtk-dir", po::value<std::string>()->required(), "set input *.vtk path")("type,t", po::value<std::string>()->required(), "set element type: hex, tet, or tri")("problem-type,p", po::value<std::string>()->default_value("lap"), "set problem type: elas or lap")("consistent-mass", po::bool_switch()->default_value(false), "use consistent mass matrix (default: lumped mass)");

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

    string out_path = vm["out-dir"].as<string>();
    string vtk_path = vm["vtk-dir"].as<string>();
    string type = vm["type"].as<string>();
    string problem_type = vm["problem-type"].as<string>();
    bool use_consistent_mass = vm["consistent-mass"].as<bool>();

    if (type != "hex" && type != "tet" && type != "tri") {
        throw std::runtime_error("only support hex, tet or tri.");
    }
    if (problem_type != "elas" && problem_type != "lap") {
        throw std::runtime_error("only support elas or lap.");
    }

    std::cout << "Generating matrix pencil from VTK file: " << vtk_path << "\n";
    std::cout << "Problem type: " << problem_type << "\n";
    std::cout << "Element type: " << type << "\n";
    std::cout << "Mass matrix type: " << (use_consistent_mass ? "consistent" : "lumped") << "\n";
    if (problem_type == "elas") {
        std::cout << "Elastic constants: E=" << YOUNG_MODULE << ", nu=" << POISSON_RATIO << ", rho=" << DENSITY << "\n";
    }
    std::cout << "Output directory: " << out_path << "\n\n";

    if (type == "hex") {
        process_mesh_matrix<8>(out_path, vtk_path, use_consistent_mass, problem_type);
    } else if (type == "tet") {
        process_mesh_matrix<4>(out_path, vtk_path, use_consistent_mass, problem_type);
    } else if (type == "tri") {
        process_mesh_matrix<3>(out_path, vtk_path, use_consistent_mass, problem_type);
    }

    std::cout << "Matrix generation completed successfully!\n";
    return 0;
}
