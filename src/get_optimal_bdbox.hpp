#pragma once
#include <Eigen/Core>

namespace zcy {

Eigen::Matrix<double, 3, Eigen::Dynamic> rotate_to_axis_aligned(const Eigen::Matrix<double, 3, Eigen::Dynamic>& vertices);

}
