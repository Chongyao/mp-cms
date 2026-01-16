#pragma once
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <vector>
#include <iostream>

namespace zcy {

// Compute 3D linear elasticity stiffness and mass matrices for tetrahedral mesh
// Template parameter INT controls sparse matrix index type (int32_t or int64_t)
//
// Input:
//   verts: 3 x num_verts vertex positions
//   tets: 4 x num_tets tetrahedral connectivity (0-indexed)
//   E: Young's modulus
//   nu: Poisson's ratio
//   rho: density
//   use_consistent_mass: true for consistent mass, false for lumped mass
//
// Output:
//   K: 3*num_verts x 3*num_verts stiffness matrix
//   M: 3*num_verts x 3*num_verts mass matrix

template <typename INT = std::ptrdiff_t>
void LinearElasticityTet(
    const Eigen::Matrix<double, 3, Eigen::Dynamic>& verts,
    const Eigen::Matrix<size_t, 4, Eigen::Dynamic>& tets,
    double E, double nu, double rho,
    bool use_consistent_mass,
    Eigen::SparseMatrix<double, Eigen::ColMajor, INT>& K,
    Eigen::SparseMatrix<double, Eigen::ColMajor, INT>& M)
{
    const INT num_verts = static_cast<INT>(verts.cols());
    const INT num_tets = static_cast<INT>(tets.cols());
    const INT num_dofs = num_verts * 3;

    std::cout << "[LinearElasticityTet] num_verts=" << num_verts
              << ", num_tets=" << num_tets
              << ", num_dofs=" << num_dofs << std::endl;

    // Lame parameters
    const double lambda = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    const double mu = E / (2.0 * (1.0 + nu));

    // 6x6 constitutive matrix (Voigt notation)
    Eigen::Matrix<double, 6, 6> D;
    D.setZero();
    D(0, 0) = D(1, 1) = D(2, 2) = lambda + 2.0 * mu;
    D(0, 1) = D(0, 2) = D(1, 0) = D(1, 2) = D(2, 0) = D(2, 1) = lambda;
    D(3, 3) = D(4, 4) = D(5, 5) = mu;

    // For large meshes, use chunked assembly to avoid memory explosion
    // Each chunk processes a subset of elements
    const INT chunk_size = std::min(static_cast<INT>(1000000), num_tets); // 1M elements per chunk
    const INT num_chunks = (num_tets + chunk_size - 1) / chunk_size;

    std::cout << "[LinearElasticityTet] Using " << num_chunks << " chunks of size " << chunk_size << std::endl;

    // Initialize sparse matrices with estimated nnz per column
    // For tet mesh, average ~24 neighbors per node (rough estimate)
    K.resize(num_dofs, num_dofs);
    M.resize(num_dofs, num_dofs);

    // For lumped mass, accumulate nodal masses
    Eigen::VectorXd lumped_mass;
    if (!use_consistent_mass) {
        lumped_mass.setZero(num_dofs);
    }

    // Process chunks
    for (INT chunk = 0; chunk < num_chunks; ++chunk) {
        const INT start_elem = chunk * chunk_size;
        const INT end_elem = std::min(start_elem + chunk_size, num_tets);
        const INT elems_in_chunk = end_elem - start_elem;

        std::cout << "[LinearElasticityTet] Processing chunk " << (chunk + 1)
                  << "/" << num_chunks << " (elements " << start_elem
                  << " to " << end_elem << ")" << std::endl;

        std::vector<Eigen::Triplet<double, INT>> K_triplets;
        std::vector<Eigen::Triplet<double, INT>> M_triplets;

        // Reserve space for this chunk only
        K_triplets.reserve(elems_in_chunk * 144);
        if (use_consistent_mass) {
            M_triplets.reserve(elems_in_chunk * 48); // 4*4*3 = 48 entries per tet
        }

        for (INT e = start_elem; e < end_elem; ++e) {
            // Get vertex indices
            const size_t i0 = tets(0, e);
            const size_t i1 = tets(1, e);
            const size_t i2 = tets(2, e);
            const size_t i3 = tets(3, e);

            // Get vertex positions
            const Eigen::Vector3d& x0 = verts.col(i0);
            const Eigen::Vector3d& x1 = verts.col(i1);
            const Eigen::Vector3d& x2 = verts.col(i2);
            const Eigen::Vector3d& x3 = verts.col(i3);

            // Compute Jacobian: [x1-x0, x2-x0, x3-x0]
            Eigen::Matrix3d J;
            J.col(0) = x1 - x0;
            J.col(1) = x2 - x0;
            J.col(2) = x3 - x0;

            const double detJ = J.determinant();
            const double volume = std::abs(detJ) / 6.0;

            // Inverse of Jacobian
            const Eigen::Matrix3d Jinv = J.inverse();

            // Shape function gradients in physical coordinates
            Eigen::Matrix<double, 3, 4> dNdx;
            dNdx.col(1) = Jinv.row(0).transpose();
            dNdx.col(2) = Jinv.row(1).transpose();
            dNdx.col(3) = Jinv.row(2).transpose();
            dNdx.col(0) = -dNdx.col(1) - dNdx.col(2) - dNdx.col(3);

            // Build B matrix (6 x 12)
            Eigen::Matrix<double, 6, 12> B;
            B.setZero();
            for (int n = 0; n < 4; ++n) {
                const int c = n * 3;
                const double dNx = dNdx(0, n);
                const double dNy = dNdx(1, n);
                const double dNz = dNdx(2, n);

                B(0, c + 0) = dNx;
                B(1, c + 1) = dNy;
                B(2, c + 2) = dNz;
                B(3, c + 1) = dNz; B(3, c + 2) = dNy;
                B(4, c + 0) = dNz; B(4, c + 2) = dNx;
                B(5, c + 0) = dNy; B(5, c + 1) = dNx;
            }

            // Element stiffness: Ke = volume * B^T * D * B
            const Eigen::Matrix<double, 12, 12> Ke = volume * B.transpose() * D * B;

            // Global indices for this element
            std::array<INT, 4> nodes = {
                static_cast<INT>(i0),
                static_cast<INT>(i1),
                static_cast<INT>(i2),
                static_cast<INT>(i3)
            };

            // Assemble stiffness
            for (int a = 0; a < 4; ++a) {
                for (int b = 0; b < 4; ++b) {
                    for (int di = 0; di < 3; ++di) {
                        for (int dj = 0; dj < 3; ++dj) {
                            const INT row = nodes[a] * 3 + di;
                            const INT col = nodes[b] * 3 + dj;
                            const double val = Ke(a * 3 + di, b * 3 + dj);
                            K_triplets.emplace_back(row, col, val);
                        }
                    }
                }
            }

            // Mass matrix
            if (use_consistent_mass) {
                const double m_diag = rho * volume / 10.0;
                const double m_off = rho * volume / 20.0;

                for (int a = 0; a < 4; ++a) {
                    for (int b = 0; b < 4; ++b) {
                        const double mval = (a == b) ? m_diag : m_off;
                        for (int d = 0; d < 3; ++d) {
                            const INT row = nodes[a] * 3 + d;
                            const INT col = nodes[b] * 3 + d;
                            M_triplets.emplace_back(row, col, mval);
                        }
                    }
                }
            } else {
                const double node_mass = rho * volume / 4.0;
                for (int a = 0; a < 4; ++a) {
                    for (int d = 0; d < 3; ++d) {
                        lumped_mass(nodes[a] * 3 + d) += node_mass;
                    }
                }
            }
        }

        // Add this chunk's triplets to the sparse matrix
        if (chunk == 0) {
            K.setFromTriplets(K_triplets.begin(), K_triplets.end());
            if (use_consistent_mass) {
                M.setFromTriplets(M_triplets.begin(), M_triplets.end());
            }
        } else {
            // For subsequent chunks, create temp matrix and add
            Eigen::SparseMatrix<double, Eigen::ColMajor, INT> K_chunk(num_dofs, num_dofs);
            K_chunk.setFromTriplets(K_triplets.begin(), K_triplets.end());
            K += K_chunk;

            if (use_consistent_mass) {
                Eigen::SparseMatrix<double, Eigen::ColMajor, INT> M_chunk(num_dofs, num_dofs);
                M_chunk.setFromTriplets(M_triplets.begin(), M_triplets.end());
                M += M_chunk;
            }
        }

        // Clear triplets to free memory
        K_triplets.clear();
        K_triplets.shrink_to_fit();
        M_triplets.clear();
        M_triplets.shrink_to_fit();
    }

    // For lumped mass, build diagonal matrix
    if (!use_consistent_mass) {
        std::vector<Eigen::Triplet<double, INT>> M_triplets;
        M_triplets.reserve(num_dofs);
        for (INT i = 0; i < num_dofs; ++i) {
            M_triplets.emplace_back(i, i, lumped_mass(i));
        }
        M.setFromTriplets(M_triplets.begin(), M_triplets.end());
    }

    std::cout << "[LinearElasticityTet] Done. K: " << K.rows() << "x" << K.cols()
              << ", nnz=" << K.nonZeros() << std::endl;
}

} // namespace zcy
