/**
 * @file global_eigen_solver.cpp
 * @brief Global eigenvalue solver using Spectra library for performance comparison
 *
 * This program solves the generalized eigenvalue problem K*x = lambda*M*x
 * for the full system without CMS decomposition. Used for benchmarking CMS local update.
 */

#include "eig.hpp"
#include "save_spm.hpp"
#include "boost_program_options_helper.hpp"
#include "timer.hpp"
#include "vtk.h"
#include <boost/program_options.hpp>
#include <filesystem>
#include <fmt/core.h>
#include <spdlog/spdlog.h>

using namespace zcy;
namespace po = boost::program_options;

struct arg_options {
    std::string matrix_path;
    int neig = 20;
    double shift = -1e-4;
    double threshold = 1e-8;
    int maxits = 10000;

    arg_options(int argc, char** argv)
    {
        po::options_description desc("Global Eigenvalue Solver - Allowed options");
        desc.add_options()
            ("help,h", "produce help message")
            ("matrix-path", po::value<std::string>(&matrix_path)->required(), "path to matrix directory containing K_ele.csc and M_ele.csc")
            ("neig", po::value<int>(&neig)->default_value(20), "number of eigenvalues to compute")
            ("shift,s", po::value<double>(&shift)->default_value(-1e-4), "shift for eigenvalue solver")
            ("threshold,t", po::value<double>(&threshold)->default_value(1e-8), "convergence threshold")
            ("maxits", po::value<int>(&maxits)->default_value(10000), "maximum iterations");

        po::variables_map vm;
        try {
            po::store(po::parse_command_line(argc, argv, desc), vm);
            if (vm.count("help")) {
                std::cout << desc << "\n";
                std::exit(0);
            }
            po::notify(vm);
        } catch (const po::error& e) {
            std::cerr << "Error: " << e.what() << "\n";
            std::cerr << desc << "\n";
            std::exit(1);
        }
    }
};

int main(int argc, char** argv)
{
    arg_options args(argc, argv);

    spdlog::info("Global Eigenvalue Solver");
    spdlog::info("Matrix path: {}", args.matrix_path);
    spdlog::info("Number of eigenvalues: {}", args.neig);
    spdlog::info("Shift: {}", args.shift);

    // Load matrices
    Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> K, M;

    zcy::TIMING::TIC("load matrices", true);
    zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>(
        fmt::format("{}/K_ele.csc", args.matrix_path).c_str(), K);
    zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>(
        fmt::format("{}/M_ele.csc", args.matrix_path).c_str(), M);
    zcy::TIMING::TOC("load matrices", true);

    spdlog::info("K matrix size: {} x {}, nnz: {}", K.rows(), K.cols(), K.nonZeros());
    spdlog::info("M matrix size: {} x {}, nnz: {}", M.rows(), M.cols(), M.nonZeros());

    // Solve eigenvalue problem
    Eigen::VectorXd eigenvalues;
    Eigen::MatrixXd eigenvectors;

    zcy::TIMING::TIC("solve global eigenvalue problem", true);
    double t_fac = 0;
    size_t nsolve = 0;
    solve_minimal_eig_sparseB(K, M, args.neig, eigenvalues, eigenvectors,
                               args.shift, args.maxits, args.threshold, &t_fac, &nsolve);
    double t_total = zcy::TIMING::TOC("solve global eigenvalue problem", true);

    // Output results
    spdlog::info("Factorization time: {} seconds", t_fac);
    spdlog::info("Number of solves: {}", nsolve);
    spdlog::info("Total solve time: {} seconds", t_total);

    std::cout << "Eigenvalues:\n" << eigenvalues.transpose() << "\n";

    spdlog::info("Total time cost: {} seconds", zcy::TIMING::total_time_cost());

    return 0;
}
