#include "cms_io.hpp"
#include "save_spm.hpp"
#include "eig.hpp"
#include "timer.hpp"
#include <Eigen/Sparse>
#include <iostream>
#include <vector>
#include <fmt/core.h>

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <matrix_dir> [neig] [shift]" << std::endl;
        return 1;
    }
    std::string matrix_dir = argv[1];
    int neig = (argc > 2) ? std::stoi(argv[2]) : 20;
    double shift = (argc > 3) ? std::stod(argv[3]) : -0.1;
    
    Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> K, M;
    std::cout << "Loading matrices from " << matrix_dir << "..." << std::endl;
    
    zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>(fmt::format("{}/K_ele.csc", matrix_dir).c_str(), K);
    zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>(fmt::format("{}/M_ele.csc", matrix_dir).c_str(), M);
    
    std::cout << "K: " << K.rows() << "x" << K.cols() << ", nnz=" << K.nonZeros() << std::endl;
    std::cout << "M: " << M.rows() << "x" << M.cols() << ", nnz=" << M.nonZeros() << std::endl;
    
    Eigen::VectorXd vals;
    Eigen::MatrixXd vecs;
    
    std::cout << "Solving eigenvalue problem (neig=" << neig << ", shift=" << shift << ")..." << std::endl;
    zcy::TIMING::TIC("Full Solve");
    
    solve_minimal_eig_sparseB(K, M, neig, vals, vecs, shift, 10000, 1e-8);
    
    zcy::TIMING::TOC("Full Solve");
    
    std::cout << "Eigenvalues:\n" << vals.transpose() << std::endl;
    
    zcy::TIMING::print();
    return 0;
}
