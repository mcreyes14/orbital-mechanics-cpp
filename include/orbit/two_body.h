// Header file for Kepler's problem: analytical propagation with two-body gravity only
// Angles in radians. a and mu in consistent units (e.g. km and km^3/s^2).
#pragma once  // include this header only once per .cpp file

#include "orbit/elements.h"
#include "orbit/state.h"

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
 * @brief Stumpff function C(z), used by the universal Kepler equation.
 *
 *   z > 0 (ellipse):    C = (1 - cos(sqrt(z))) / z
 *   z < 0 (hyperbola):  C = (cosh(sqrt(-z)) - 1) / (-z)
 *   any z:              C = 1/2! - z/4! + z^2/6! - ...
 *
 * Uses the series for |z| < 1, as SPICE's STMP03 does, because the formulas lose precision near z = 0.
 * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 3.
 *
 * @param z  [-] X^2 / a, with X the universal anomaly and a the semi-major axis
 * @return   [-] C(z), which is 1/2 at z = 0. Infinite if z is below about -5e5
 * @throws std::invalid_argument if z is not finite
 */
double stumpffC(double z);

/**
 * @brief Stumpff function S(z), used by the universal Kepler equation.
 *
 *   z > 0 (ellipse):    S = (sqrt(z) - sin(sqrt(z))) / sqrt(z)^3
 *   z < 0 (hyperbola):  S = (sinh(sqrt(-z)) - sqrt(-z)) / sqrt(-z)^3
 *   any z:              S = 1/3! - z/5! + z^2/7! - ...
 *
 * Uses the series for |z| < 1, as SPICE's STMP03 does, because the formulas lose precision near z = 0.
 * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 3.
 *
 * @param z  [-] X^2 / a, with X the universal anomaly and a the semi-major axis
 * @return   [-] S(z), which is 1/6 at z = 0. Infinite if z is below about -5e5
 * @throws std::invalid_argument if z is not finite
 */
double stumpffS(double z);

/**
 * @brief Solves the universal Kepler equation for X with Newton's method, for any type of orbit.
 *
 *   sqrt(mu) * dt = (r0 * vr0 / sqrt(mu)) * X^2 * C(z) + (1 - alpha * r0) * X^3 * S(z) + r0 * X,  z = alpha * X^2
 *
 * Keeps X between two limits, and uses bisection when a Newton step leaves them or is too slow.
 * Unlike the other solvers, it also works for ecc very close to 1.
 * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 3. Limits and bisection as in SPICE's PROP2B.
 *
 * @param dt     [s] time from the initial position, negative to go backward
 * @param r0     [km] initial distance from the body's center, r0 > 0
 * @param vr0    [km/s] initial radial velocity, r.dot(v) / r0, negative if approaching the body
 * @param alpha  [1/km] 1 / a = 2 / r0 - v^2 / mu, positive for an ellipse, 0 for a parabola, negative for a hyperbola
 * @param mu     [km^3/s^2] gravitational parameter of the body
 * @return       [km^0.5] universal anomaly X, with the same sign as dt
 * @throws std::invalid_argument if an input is not finite, r0 or mu is not positive, no orbit has these values, or the
 *         orbit is almost a straight line (p / r0 < 1e-10)
 * @throws std::runtime_error if it does not converge
 */
double solveKeplerUniversal(double dt, double r0, double vr0, double alpha, double mu);

/**
 * @brief Two-body propagation with Kepler's equation, for any type of orbit. Only trueAnomaly changes.
 *
 *   ellipse (ecc < 1):    M = E - ecc * sin(E),   n = sqrt(mu / a^3)
 *   parabola (ecc = 1):   M = B / 2 + B^3 / 6,    n = sqrt(mu / p^3)
 *   hyperbola (ecc > 1):  M = ecc * sinh(H) - H,  n = sqrt(mu / (-a)^3)
 *
 * In all of them M = M0 + n * t, and the solver for that type of orbit gives the anomaly after t.
 * It loses precision if ecc is very close to 1, but not exactly 1. Compared with SPICE's prop2b_c over 1 day, with
 * periapsis at 8000 km, the largest relative position errors were:
 *   |ecc - 1| = 1e-6:  3e-7 for an ellipse, 5e-10 for a hyperbola
 *   |ecc - 1| = 1e-8:  7e-4 for an ellipse, 2e-8 for a hyperbola
 * Use propagateUniversal for those orbits.
 * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 3.
 *
 * @param oe  elements at t = 0
 * @param t   [s] time to propagate, negative to go backward
 * @return    elements after t, with trueAnomaly from -pi to pi (not wrapped to 0 to 2*pi)
 * @throws std::invalid_argument if t is not finite, or is so long that trueAnomaly rounds to the point where r is
 *         infinite (parabola and hyperbola)
 * @throws std::runtime_error if the solver does not converge, seen for ellipses with 1 - ecc of about 1e-8 or less
 */
OE propagateKepler(const OE& oe, double t);

/**
 * @brief Two-body propagation of a state with the f and g functions, for any type of orbit.
 *
 *   r = f * r0 + g * v0
 *   v = fdot * r0 + gdot * v0
 *
 * With d the change in trueAnomaly, which comes from propagateKepler, and h = sqrt(mu * p):
 *   f    = 1 - |r| / p * (1 - cos(d))
 *   g    = |r| * |r0| / h * sin(d)
 *   fdot = (r0.dot(v0) * (1 - cos(d)) - h * sin(d)) / (p * |r0|)
 *   gdot = 1 - |r0| / p * (1 - cos(d))
 *
 * It loses precision if ecc is very close to 1 and not exactly 1, as propagateKepler does. For those orbits, use
 * propagateUniversal.
 * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 2. fdot is written without dividing by sin(d).
 *
 * @param s0  [km, km/s] position and velocity at t = 0, in ECI
 * @param mu  [km^3/s^2] gravitational parameter of the body
 * @param t   [s] time to propagate, negative to go backward
 * @return    [km, km/s] position and velocity after t, in ECI
 * @throws std::invalid_argument if s0 or t is not finite, mu is not positive and finite, or the position is zero or the
 *         orbit almost a straight line (see state2OE), or t is too long for propagateKepler
 * @throws std::runtime_error if the solver in propagateKepler does not converge
 */
State propagateFG(const State& s0, double mu, double t);

/**
 * @brief Two-body propagation of a state with the universal anomaly X, for any type of orbit.
 *
 *   r = f * r0 + g * v0
 *   v = fdot * r0 + gdot * v0
 *
 * With X from solveKeplerUniversal, alpha = 2 / |r0| - |v0|^2 / mu, z = alpha * X^2, C = stumpffC(z), S = stumpffS(z):
 *   f    = 1 - X^2 * C / |r0|
 *   g    = t - X^3 * S / sqrt(mu)
 *   fdot = sqrt(mu) / (|r| * |r0|) * X * (z * S - 1)
 *   gdot = 1 - X^2 * C / |r|
 *
 * Unlike propagateKepler and propagateFG, it keeps its precision if ecc is very close to 1. Compared with SPICE's
 * prop2b_c over 1 day, with periapsis at 8000 km and |ecc - 1| from 1e-14 to 1e-2, the largest relative error was
 * about 7e-15.
 * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 3.
 *
 * @param s0  [km, km/s] position and velocity at t = 0, in ECI
 * @param mu  [km^3/s^2] gravitational parameter of the body
 * @param t   [s] time to propagate, negative to go backward
 * @return    [km, km/s] position and velocity after t, in ECI
 * @throws std::invalid_argument if s0 or t is not finite, mu is not positive and finite, the position is zero, or the
 *         orbit is almost a straight line (p / |r0| < 1e-10), which includes v0 = 0 and v0 parallel to r0
 * @throws std::runtime_error if solveKeplerUniversal does not converge
 */
State propagateUniversal(const State& s0, double mu, double t);

}  // namespace orbit
