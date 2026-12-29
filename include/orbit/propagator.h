// Header file for numerical orbit propagation
// All functions integrate with RKF7(8), with absolute and relative tolerances of 1e-12 (Boost.Odeint).
#pragma once // include this header only once per .cpp file

#include <vector>

#include <Eigen/Dense>

namespace orbit {

using State = Eigen::Matrix<double, 6, 1>;      ///< [km, km/s] position then velocity, s = [r; v]
using StateSTM = Eigen::Matrix<double, 42, 1>;  ///< State, then the 36 elements of Phi, column by column
using Matrix6 = Eigen::Matrix<double, 6, 6>;    ///< 6x6 matrix, such as the state transition matrix

/** @brief States sampled along an orbit: s[i] is the state at time t[i] */
struct Trajectory {
    std::vector<double> t;  ///< [s] time from the initial state
    std::vector<State> s;   ///< [km, km/s] state at each time, in the same frame as the initial state
};

/** @brief Final state and state transition matrix (STM) */
struct StateAndSTM {
    State s;      ///< [km, km/s] state at tEnd
    Matrix6 Phi;  ///< STM from 0 to tEnd. Units by 3x3 block: [-], [s] (top row); [1/s], [-] (bottom row)
};

/**
 * @brief Propagates a state to tEnd with two-body gravity and J2: r'' = accelTwoBody + accelJ2.
 *
 * Use J2 = 0 for two-body motion only.
 * Source: Fehlberg, NASA TR R-287, 1968 (RKF7(8) method). See forces.h for the accelerations.
 *
 * @param s0         [km, km/s] state at t = 0, in an inertial frame with z along the body's north pole
 * @param mu         [km^3/s^2] gravitational parameter, from the same gravity model as Re and J2
 * @param Re         [km] reference radius of the gravity model
 * @param J2         [-] unnormalized J2 zonal harmonic
 * @param tEnd       [s] time to propagate, tEnd >= 0 (backward propagation does not work yet)
 * @param printPath  true to print the time and position at each integration step
 * @return           [km, km/s] state at tEnd, in the same frame as s0
 */
State propagateRKF78(const State& s0, double mu, double Re, double J2, double tEnd, bool printPath = false);

/**
 * @brief Same propagation as propagateRKF78, but saves the state every dt seconds, starting at t = 0.
 *
 * If tEnd is not a multiple of dt, the last point is before tEnd.
 *
 * @param s0    [km, km/s] state at t = 0, in an inertial frame with z along the body's north pole
 * @param mu    [km^3/s^2] gravitational parameter, from the same gravity model as Re and J2
 * @param Re    [km] reference radius of the gravity model
 * @param J2    [-] unnormalized J2 zonal harmonic
 * @param tEnd  [s] time to propagate, tEnd >= 0 (backward propagation does not work yet)
 * @param dt    [s] time between saved points, dt > 0 (also the first and largest integration step)
 * @return      saved times and states, in the same frame as s0
 * @throws std::invalid_argument if dt <= 0
 */
Trajectory propagateRKF78Path(const State& s0, double mu, double Re, double J2, double tEnd, double dt);

/**
 * @brief Propagates a state and its STM to tEnd with two-body gravity only.
 *
 *   Phi' = A * Phi,  Phi(0) = I
 *   A    = [0, I; gradTwoBody(r), 0]
 *
 * Phi(i,j) = d s_i(tEnd) / d s0_j, so a small change ds0 in s0 changes the final state by about Phi * ds0.
 * J2 is not included, so Phi does not match a trajectory propagated with J2.
 * Source: Tapley, Schutz & Born, Statistical Orbit Determination, ch. 4.
 *
 * @param s0    [km, km/s] state at t = 0, in an inertial frame
 * @param mu    [km^3/s^2] gravitational parameter of the body
 * @param tEnd  [s] time to propagate, tEnd >= 0 (backward propagation does not work yet)
 * @return      state and STM at tEnd, in the same frame as s0
 */
StateAndSTM propagateRKF78STM(const State& s0, double mu, double tEnd);

} // namespace orbit
