// Header file for Kepler's problem: analytical propagation with two-body gravity only
// Angles in radians. a and mu in consistent units (e.g. km and km^3/s^2).
#pragma once  // include this header only once per .cpp file

#include "orbit/elements.h"

namespace orbit {

/**
 * @brief Solves Kepler's equation, M = E - ecc * sin(E), for E with Newton's method.
 *
 * Stops when the correction to E is below 1e-12 rad.
 * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 3.
 *
 * @param M    [rad] mean anomaly, already wrapped to 0 to 2*pi (see wrapTo2Pi)
 * @param ecc  [-] eccentricity, 0 <= ecc < 1
 * @return     [rad] eccentric anomaly E
 * @throws std::invalid_argument if M is not finite or ecc is outside [0, 1)
 * @throws std::runtime_error if it does not converge
 */
double solveKepler(double M, double ecc);

/**
 * @brief Two-body propagation with Kepler's equation: M = M0 + n * t. Only trueAnomaly changes.
 *
 * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 3.
 *
 * @param oe  elements at t = 0
 * @param t   [s] time to propagate, negative to go backward
 * @return    elements after t, with trueAnomaly from -pi to pi (not wrapped to 0 to 2*pi)
 * @throws std::invalid_argument if t is not finite
 * @throws std::runtime_error if solveKepler does not converge
 */
OE propagateKepler(const OE& oe, double t);

}  // namespace orbit
