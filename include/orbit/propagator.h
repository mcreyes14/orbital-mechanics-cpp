// header file for the propagator
#pragma once // single compilation
#include <vector>

#include <Eigen/Dense>

namespace orbit {

using State = Eigen::Matrix<double,6,1>;

State propagateRKF78(const State& s0, double mu, double Re, double J2, double tEnd, bool printPath=false);

struct Trajectory {
    std::vector<double> t;
    std::vector<State> s;
};

// Saves the state every dt seconds, starting at t = 0. If tEnd is not a multiple of dt, the last point is before tEnd.
Trajectory propagateRKF78Path(const State& s0, double mu, double Re, double J2, double tEnd, double dt);

}; // namespace orbit
