// header file for the propagator
#pragma once // single compilation
#include <vector>

#include <Eigen/Dense>

namespace orbit {

using State = Eigen::Matrix<double,6,1>;
using StateSTM = Eigen::Matrix<double,42,1>;
using Matrix6 = Eigen::Matrix<double,6,6>;

State propagateRKF78(const State& s0, double mu, double Re, double J2, double tEnd, bool printPath=false);

struct Trajectory {
    std::vector<double> t;
    std::vector<State> s;
};

struct StateAndSTM {
    State s;
    Matrix6 Phi;
};

StateAndSTM propagateRKF78STM(const State& s0, double mu, double tEnd);


// Saves the state every dt seconds, starting at t = 0. If tEnd is not a multiple of dt, the last point is before tEnd.
Trajectory propagateRKF78Path(const State& s0, double mu, double Re, double J2, double tEnd, double dt);

}; // namespace orbit
