// Header file for the state vector shared by the propagators
#pragma once  // include this header only once per .cpp file

#include <Eigen/Dense>

namespace orbit {

using State = Eigen::Matrix<double, 6, 1>;  ///< [km, km/s] position then velocity, s = [r; v]

}  // namespace orbit
