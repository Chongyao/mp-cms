#include "get_optimal_bdbox.hpp"
#include <Eigen/Dense>
#include <iostream>

namespace zcy {
Eigen::Matrix<double, 3, Eigen::Dynamic> rotate_to_axis_aligned(const Eigen::Matrix<double, 3, Eigen::Dynamic>& vertices)
{
    if (vertices.cols() == 0) return vertices;

    Eigen::Vector3d centroid = vertices.rowwise().mean();

    Eigen::Matrix<double, 3, Eigen::Dynamic> centered = vertices.colwise() - centroid;

    Eigen::Matrix3d covariance = (centered * centered.transpose()) / double(vertices.cols() - 1);

    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(covariance);
    Eigen::Matrix3d eigenVectors = solver.eigenvectors();

    if (eigenVectors.determinant() < 0) {
        eigenVectors.col(2) *= -1;
    }

    Eigen::Matrix<double, 3, Eigen::Dynamic> rotated = eigenVectors.transpose() * centered;

    return rotated;
}
}
