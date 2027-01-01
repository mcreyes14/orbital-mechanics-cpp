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
 * @brief Solves the hyperbolic Kepler equation, M = ecc * sinh(H) - H, for H with Newton's method.
 *
 * Stops when the correction to H is below 1e-12 rad. If ecc - 1 is below about 1e-8, rounding error in H can be larger
 * than that (up to about 1e-10 rad for ecc - 1 = 1e-12).
 * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 3. First guess from Basilisk's N2H.
 *
 * @param M    [rad] hyperbolic mean anomaly, negative before periapsis. Never wrapped, because the orbit doesn't repeat
 * @param ecc  [-] eccentricity, ecc > 1
 * @return     [rad] hyperbolic anomaly H, with the same sign as M
 * @throws std::invalid_argument if M is not finite, or ecc is not finite or not greater than 1
 * @throws std::runtime_error if it does not converge, which includes overflow for |M| above about 1e307
 */
double solveKeplerHyperbolic(double M, double ecc);

/**
 * @brief Solves Barker's equation, M = B / 2 + B^3 / 6, for B. It is Kepler's equation for a parabola (ecc = 1).
 *
 * Exact solution, without iterations: B = 2 * sinh(asinh(3 * M) / 3).
 * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 3, for the equation. The solution comes from
 * sinh(3 * x) = 3 * sinh(x) + 4 * sinh(x)^3, with B = 2 * sinh(x).
 *
 * @param M  [rad] parabolic mean anomaly, sqrt(mu / p^3) * t, with t from periapsis. Negative before periapsis.
 *           Some sources (Vallado) use twice this value.
 * @return   [-] parabolic anomaly B = tan(trueAnomaly / 2), with the same sign as M. Infinite if |M| is above 6e307
 * @throws std::invalid_argument if M is not finite
 */
double solveKeplerParabolic(double M);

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
