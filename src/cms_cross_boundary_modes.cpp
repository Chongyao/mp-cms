#include "cms_cross_boundary_modes.hpp"
#include "eig.hpp"
#include "Eigen_ext.hpp"
#include <Eigen/CholmodSupport>
#include <Eigen/Eigenvalues>
#include <iostream>
#include <numeric>
#include <vector>
namespace zcy {
Eigen::MatrixXi impact_zone_field(const impact_zone& iz, size_t num_verts)
{
    Eigen::MatrixXi field(num_verts, 1);
    field.setZero();
    for (auto v : iz.gl_vertIds) {
        field(v) = 1;
    }
    for (auto v : iz.lc_bdIds) {
        field(iz.gl_vertIds[v]) = 2;
    }

    return field;
}

Eigen::SparseMatrix<double> get_modes_of_impact_zone(const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M, const impact_zone& iz, int neig)
{
    const std::vector<size_t>& gl_vertIds = iz.gl_vertIds;
    Eigen::SparseMatrix<double> K_impactZone = Eigen::indexingSparseMatrix(K, gl_vertIds);
    Eigen::SparseMatrix<double> M_impactZone = Eigen::indexingSparseMatrix(M, gl_vertIds);

    // permute
    std::vector<size_t> order;
    {
        std::vector<size_t> all(K_impactZone.rows());
        std::iota(all.begin(), all.end(), 0);
        auto sorted_bdIds = iz.lc_bdIds;
        std::sort(sorted_bdIds.begin(), sorted_bdIds.end());
        std::set_difference(all.begin(), all.end(), sorted_bdIds.begin(), sorted_bdIds.end(), std::back_inserter(order));
        order.insert(order.end(), iz.lc_bdIds.begin(), iz.lc_bdIds.end());
    }

    Eigen::Map<const Eigen::Matrix<size_t, Eigen::Dynamic, 1>> order_eigenvec(order.data(), order.size());
    Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic> permute(order_eigenvec.cast<int>());
    Eigen::SparseMatrix<double> K_perm(K_impactZone.rows(), K_impactZone.cols()), M_perm(M.rows(), M.cols());
    K_perm = K_impactZone.twistedBy(permute.transpose());
    M_perm = M_impactZone.twistedBy(permute.transpose());

    // L
    size_t ni = order.size() - iz.lc_bdIds.size(), nb = iz.lc_bdIds.size();
    neig = std::min<int>(neig, nb - 1);
    Eigen::SparseMatrix<double> Kbb = K_perm.bottomRightCorner(nb, nb);
    Eigen::SparseMatrix<double> Kib = K_perm.rightCols(nb).topRows(ni);
    Eigen::SparseMatrix<double> Kii = K_perm.topLeftCorner(ni, ni);
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> LTinvib(ni, nb);
    {
        Eigen::CholmodSupernodalLLT<Eigen::SparseMatrix<double>> Kii_slv(Kii);
        if (Kii_slv.info() != Eigen::Success) {
            std::cout << Kii << "\n";
            Eigen::SelfAdjointEigenSolver<Eigen::SparseMatrix<double>> eig(Kii);
            if (eig.info() != Eigen::Success) {
                std::cout << "Kii eig failed.\n";
            } else {
                std::cout << "Kii eig success, eigenvalues:\n"
                          << eig.eigenvalues().transpose() << "\n";
            }
            throw std::runtime_error("Kii is not positive definite, cannot compute LTinvib.");
        }
        Eigen::SparseMatrix<double> Kib_i = Kib;
#pragma omp parallel for
        for (size_t j = 0; j < Kib_i.cols(); ++j) {
            LTinvib.col(j) = Kii_slv.solve(Kib_i.col(j));
        }
        LTinvib *= -1;
    }
    // Kbb_tilde
    Eigen::SparseMatrix<double> Kbb_tilde = Kbb + LTinvib.transpose() * Kib;

    // eig of boundary
    Eigen::MatrixXd Phi_bd;
    Eigen::VectorXd vals_bd;
    if (neig != -1 && neig != 0) {
        Eigen::MatrixXd Mbb_tilde_dense = M_perm.bottomRightCorner(nb, nb);
        Eigen::SparseMatrix<double> Mib = M_perm.rightCols(nb).topRows(ni);
        Eigen::SparseMatrix<double> Mii = M_perm.topLeftCorner(ni, ni);
        Mbb_tilde_dense += LTinvib.transpose() * Mib + Mib.transpose() * LTinvib + LTinvib.transpose() * Mii * LTinvib;
        Eigen::SparseMatrix<double> Mbb_tilde = Mbb_tilde_dense.sparseView(0, 1e10);
        solve_minimal_eig_sparseB(Kbb_tilde, Mbb_tilde, neig, vals_bd, Phi_bd, -1e-6, 1e5, 1e-10);
    }
    if (neig == 0) {
        Phi_bd.resize(nb, 0);
        vals_bd.resize(0);
    }
    Eigen::SparseMatrix<double> T(K_impactZone.rows(), neig == -1 ? nb : neig);
    std::vector<Eigen::Triplet<double>> trips;
    if (neig == -1) {
        // Ltinvib
        for (size_t i = 0; i < LTinvib.rows(); ++i) {
            for (size_t j = 0; j < LTinvib.cols(); ++j) {
                trips.emplace_back(i, j, LTinvib(i, j));
            }
        }
        // I
        for (size_t i = 0; i < nb; ++i) {
            trips.emplace_back(ni + i, i, 1.0);
        }
    } else {
        // Ltinvib Phi_bd
        Eigen::MatrixXd LTinvib_Phi_bd = LTinvib * Phi_bd;
        for (size_t i = 0; i < LTinvib_Phi_bd.rows(); ++i) {
            for (size_t j = 0; j < LTinvib_Phi_bd.cols(); ++j) {
                trips.emplace_back(i, j, LTinvib_Phi_bd(i, j));
            }
        }
        // Phi_bd
        for (size_t i = 0; i < nb; ++i) {
            for (size_t j = 0; j < neig; ++j) {
                trips.emplace_back(ni + i, j, Phi_bd(i, j));
            }
        }
    }
    T.setFromTriplets(trips.begin(), trips.end());
    T.makeCompressed();
    T = permute * T;

    Eigen::SparseMatrix<double> T_gl(K.rows(), T.cols());
    // fill zero for other places
    std::vector<Eigen::Triplet<double>> trips_gl;
    for (int k = 0; k < T.outerSize(); ++k) {
        for (Eigen::SparseMatrix<double>::InnerIterator it(T, k); it; ++it) {
            trips_gl.emplace_back(gl_vertIds[it.row()], it.col(), it.value());
        }
    }
    T_gl.setFromTriplets(trips_gl.begin(), trips_gl.end());
    T_gl.makeCompressed();
    return T_gl;
}
}
