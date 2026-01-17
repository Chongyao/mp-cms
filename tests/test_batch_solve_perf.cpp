#include "eig.hpp"
#include "cms_components.hpp"
#include "cms_io.hpp"
#include "save_spm.hpp"
#include "timer.hpp"
#include "interface_modes.hpp"
#include <spdlog/spdlog.h>
#include <iostream>
#include <vector>
#include <numeric>
#include <omp.h>
#include <Eigen/CholmodSupport>

using namespace zcy;

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <matrix_file>" << std::endl;
        return 1;
    }

    std::string matrix_path = argv[1];

    // 1. Load Matrix A
    Eigen::SparseMatrix<double> A;
    try {
        zcy::io::read_spm<Eigen::ColMajor>(matrix_path.c_str(), A);
    } catch (const std::exception& e) {
        spdlog::error("Failed to load matrix: {}", e.what());
        return 1;
    }
    
    // Ensure A is positive definite for LLT
    A.diagonal().array() += 1e-3;
    
    spdlog::info("Matrix A: {} x {}, nnz: {}", A.rows(), A.cols(), A.nonZeros());

    // 2. Factorize
    zcy::TIMING::TIC("factorize");
    Eigen::CholmodSupernodalLLT<Eigen::SparseMatrix<double>> solver;
    solver.compute(A);
    if(solver.info() != Eigen::Success) {
        spdlog::error("Factorization failed");
        return 1;
    }
    zcy::TIMING::TOC("factorize");

    // 3. Prepare RHS
    int nrhs = 200; // Simulate 200 interface modes
    Eigen::MatrixXd B = Eigen::MatrixXd::Random(A.rows(), nrhs);
    
    // --- Method 1: Chunked Solve (OpenMP over chunks) ---
    zcy::TIMING::TIC("solve_chunked");
    Eigen::MatrixXd X_chunked = solve_rhs_chunked(solver, B, 8); // 8 chunks
    double t_chunked = zcy::TIMING::TOC("solve_chunked");
    
    // --- Method 2: Single Batch Solve (BLAS Level 3) ---
    zcy::TIMING::TIC("solve_batch");
    Eigen::MatrixXd X_batch = solver.solve(B);
    double t_batch = zcy::TIMING::TOC("solve_batch");

    // --- Method 3: Column-wise Loop (OpenMP) ---
    zcy::TIMING::TIC("solve_col_omp");
    Eigen::MatrixXd X_col_omp(A.rows(), nrhs);
    #pragma omp parallel for
    for(int i=0; i<nrhs; ++i) {
        X_col_omp.col(i) = solver.solve(B.col(i));
    }
    double t_col_omp = zcy::TIMING::TOC("solve_col_omp");

    spdlog::info("Time Chunked (8): {:.4f} s", t_chunked);
    spdlog::info("Time Batch:       {:.4f} s", t_batch);
    spdlog::info("Time Col OMP:     {:.4f} s", t_col_omp);
    
    return 0;
}
