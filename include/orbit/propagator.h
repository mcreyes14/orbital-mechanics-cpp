// header file for the propagator
#pragma once // single compilation

#include <Eigen/Dense>

namespace orbit {

using State = Eigen::Matrix<double,6,1>;

State propagateRKF78(const State& s0, double mu, double Re, double J2, double tEnd, bool printPath=false);
} // namespace orbit
