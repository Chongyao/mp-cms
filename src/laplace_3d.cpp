#include "laplace_3d.h"
#include <cmath>
void computeTriangleGeometry(const Eigen::Vector3d& v1,
    const Eigen::Vector3d& v2,
    const Eigen::Vector3d& v3,
    double& area,
    std::array<double, 3>& cotangents)
{
    Eigen::Vector3d e1 = v2 - v1;
    Eigen::Vector3d e2 = v3 - v2;
    Eigen::Vector3d e3 = v1 - v3;

    double l1_squared = e1.squaredNorm();
    double l2_squared = e2.squaredNorm();
    double l3_squared = e3.squaredNorm();

    area = 0.5 * (e1.cross(-e3)).norm();

    double l1 = std::sqrt(l1_squared);
    double l2 = std::sqrt(l2_squared);
    double l3 = std::sqrt(l3_squared);

    double cos_1 = (-l3_squared + l1_squared + l2_squared) / (2 * l1 * l2);
    double sin_1 = 2 * area / (l1 * l2);
    cotangents[0] = cos_1 / sin_1;

    double cos_2 = (-l1_squared + l2_squared + l3_squared) / (2 * l2 * l3);
    double sin_2 = 2 * area / (l2 * l3);
    cotangents[1] = cos_2 / sin_2;

    double cos_3 = (-l2_squared + l3_squared + l1_squared) / (2 * l3 * l1);
    double sin_3 = 2 * area / (l3 * l1);
    cotangents[2] = cos_3 / sin_3;
}
void computeTetrahedronGeometry(
    Eigen::Ref<const Eigen::Matrix<double, 3, 4>> tet,
    double& volume,
    Eigen::Matrix<double, 3, 4>& gradients)
{
    Eigen::Matrix3d D = tet.rightCols<3>() - tet.col(0).replicate(1, 3);
    volume = std::abs(D.col(0).dot(D.col(1).cross(D.col(2)))) / 6.0;
    gradients.rightCols<3>() = D.inverse();
    gradients.col(0) = -gradients.rightCols<3>().rowwise().sum();

    // Eigen::Vector3d e1 = tet.col(1) - tet.col(0);
    // Eigen::Vector3d e2 = tet.col(2) - tet.col(0);
    // Eigen::Vector3d e3 = tet.col(3) - tet.col(0);
    // Eigen::Matrix3d D;
    // D.col(0) = e1;
    // D.col(1) = e2;
    // D.col(2) = e3;

    // Eigen::Matrix3d Dinv = D.inverse();

    // gradients[1] = Dinv.col(0);
    // gradients[2] = Dinv.col(1);
    // gradients[3] = Dinv.col(2);
    // gradients[0] = -(gradients[1] + gradients[2] + gradients[3]);
}
