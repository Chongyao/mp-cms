#pragma once
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <array>
#include <cmath>
#include <cstdio>
#include <fmt/ranges.h>
#include <iostream>
#include <spdlog/spdlog.h>
#include <vector>

void computeTriangleGeometry(const Eigen::Vector3d& v1,
    const Eigen::Vector3d& v2,
    const Eigen::Vector3d& v3,
    double& area,
    std::array<double, 3>& cotangents);

void computeTetrahedronGeometry(
    Eigen::Ref<const Eigen::Matrix<double, 3, 4>> tet,
    double& volume,
    Eigen::Matrix<double, 3, 4>& gradients);
template <Eigen::StorageOptions Major, typename Index>
void LaplaceBeltrami3DTriangleMesh(
    const Eigen::Matrix<double, 3, Eigen::Dynamic>& pts,
    const Eigen::Matrix<int, 3, Eigen::Dynamic>& tris,
    Eigen::SparseMatrix<double, Major, Index>& stiffness,
    Eigen::SparseMatrix<double, Major, Index>& mass)
{
    int numVertices = pts.cols();

    std::vector<Eigen::Triplet<double>> stiffnessTriplets;
    std::vector<Eigen::Triplet<double>> massTriplets;

    stiffnessTriplets.reserve(tris.cols() * 9);
    massTriplets.reserve(tris.cols() * 9);

    size_t cnt = 0;
    for (const auto& face : tris.colwise()) {
        const Eigen::Vector3d& v1 = pts.col(face(0));
        const Eigen::Vector3d& v2 = pts.col(face(1));
        const Eigen::Vector3d& v3 = pts.col(face(2));

        double area = 0;
        std::array<double, 3> cotangents { 0, 0, 0 };
        computeTriangleGeometry(v1, v2, v3, area, cotangents);

        // Stiffness Matrix
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                if (i == j) {
                    double sum_cot = 0.0;
                    for (int k = 0; k < 3; k++) {
                        if (k != i) {

                            sum_cot += cotangents[3 - i - k];
                        }
                    }
                    stiffnessTriplets.emplace_back(
                        face(i), face(i), sum_cot / 2.0);
                } else {
                    int k = 3 - i - j;
                    stiffnessTriplets.emplace_back(
                        face(i), face(j), -cotangents[k] / 2.0);
                }
            }
        }
        // Mass Matrix
        double coeff = area / 12.0;
        for (int i = 0; i < 3; i++) {
            massTriplets.emplace_back(
                face(i), face(i), 2.0 * coeff);
            for (int j = i + 1; j < 3; j++) {
                massTriplets.emplace_back(
                    face(i), face(j), coeff);
                massTriplets.emplace_back(
                    face(j), face(i), coeff);
            }
        }
    }

    stiffness.resize(numVertices, numVertices);
    mass.resize(numVertices, numVertices);
    stiffness.setFromTriplets(stiffnessTriplets.begin(), stiffnessTriplets.end());
    mass.setFromTriplets(massTriplets.begin(), massTriplets.end());
}

template <Eigen::StorageOptions Major, typename Index>
void LaplaceBeltrami3DTetrahedonMesh(
    const Eigen::Matrix<double, 3, Eigen::Dynamic>& pts,
    const Eigen::Matrix<int, 4, Eigen::Dynamic>& tets,
    const Eigen::VectorXd& mtr,
    Eigen::SparseMatrix<double, Major, Index>& stiffness,
    Eigen::SparseMatrix<double, Major, Index>& mass)
{
    int numVertices = pts.cols();

    std::vector<Eigen::Triplet<double>> stiffnessTriplets;
    std::vector<Eigen::Triplet<double>> massTriplets;
    stiffnessTriplets.reserve(tets.cols() * 16);
    massTriplets.reserve(tets.cols() * 16);

    for (size_t i = 0; i < tets.cols(); ++i) {
        const auto& face = tets.col(i);
        const auto mi = mtr(i);
        Eigen::Matrix<double, 3, 4> tet = pts(Eigen::all, face), gradients;

        // const Eigen::Vector3d& v1 = vertices[face[0]];
        // const Eigen::Vector3d& v2 = vertices[face[1]];
        // const Eigen::Vector3d& v3 = vertices[face[2]];
        // const Eigen::Vector3d& v4 = vertices[face[3]];

        double volume = 0;
        // std::vector<Eigen::Vector3d> gradients;
        // computeTetrahedronGeometry(v1, v2, v3, v4, volume, gradients);
        computeTetrahedronGeometry(tet, volume, gradients);

        // int indices[4] = { face[0], face[1], face[2], face[3] };
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                double val = mi * volume * gradients.col(i).dot(gradients.col(j));
                stiffnessTriplets.emplace_back(face(i), face(j), val);
            }
        }

        const double diag_mass = volume / 10.0;
        const double off_diag_mass = volume / 20.0;

        for (int i = 0; i < 4; i++) {
            massTriplets.emplace_back(face(i), face(i), diag_mass);
            for (int j = i + 1; j < 4; j++) {
                massTriplets.emplace_back(face(i), face(j), off_diag_mass);
                massTriplets.emplace_back(face(j), face(i), off_diag_mass);
            }
        }
    }

    stiffness.resize(numVertices, numVertices);
    mass.resize(numVertices, numVertices);
    stiffness.setFromTriplets(stiffnessTriplets.begin(), stiffnessTriplets.end());
    mass.setFromTriplets(massTriplets.begin(), massTriplets.end());
}
