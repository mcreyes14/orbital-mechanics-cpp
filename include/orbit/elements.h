// Header file for orbital elements
// Angles in radians. a and mu in consistent units (e.g. km and km^3/s^2).
#pragma once  // include this header only once per .cpp file

#include <Eigen/Dense>

namespace orbit {

/**
 * @brief Classical orbital elements of an elliptical two-body orbit, with the mu they were defined with.
 *
 * Units are km and s here, but any consistent set works. Angles are always in radians.
 * ECI is an Earth-centered inertial frame with z along the north pole.
 */
class OE {
  public:
    double a;             ///< [km] semi-major axis, a > 0
    double ecc;           ///< [-] eccentricity, 0 <= ecc < 1
    double inc;           ///< [rad] inclination
    double argPeriapsis;  ///< [rad] argument of periapsis
    double raan;          ///< [rad] right ascension of the ascending node
    double trueAnomaly;   ///< [rad] true anomaly
    double mu;            ///< [km^3/s^2] gravitational parameter of the central body

    /**
     * @brief Creates an orbit from its elements. Parameters are in the same order as the members above.
     *
     * Note: argPeriapsis comes before raan.
     *
     * @throws std::invalid_argument if a <= 0, ecc is outside [0, 1), mu <= 0, or any value is NaN or infinite
     */
    OE(double a_, double ecc_, double inc_, double argPeriapsis_, double raan_, double trueAnomaly_, double mu_);

    /**
     * @brief Orbital period: T = 2 * pi * sqrt(a^3 / mu).
     *
     * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 2.
     *
     * @return  [s] time to complete one orbit
     */
    double period() const;

    /**
     * @brief Specific orbital energy: energy = -mu / (2 * a).
     *
     * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 2.
     *
     * @return  [km^2/s^2] energy per unit mass, negative for an elliptical orbit
     */
    double orbitEnergy() const;

    /**
     * @brief Mean motion: n = 2 * pi / T.
     *
     * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 3.
     *
     * @return  [rad/s] average angular rate over one orbit
     */
    double meanMotion() const;

    /**
     * @brief Eccentric anomaly from true anomaly: tan(E/2) = sqrt((1 - ecc) / (1 + ecc)) * tan(trueAnomaly / 2).
     *
     * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 3.
     *
     * @return  [rad] eccentric anomaly E, from -pi to pi (not wrapped to 0 to 2*pi)
     */
    double eAnom() const;

    /**
     * @brief Magnitude of the specific angular momentum: h = |r x v|.
     *
     * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 2.
     *
     * @return  [km^2/s] angular momentum per unit mass
     */
    double angMom() const;

    /**
     * @brief Two-body propagation with Kepler's equation: M = M0 + n * t. Only trueAnomaly changes.
     *
     * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 3.
     *
     * @param t  [s] time from this orbit's current position, negative to go backward
     * @return   elements after t, with trueAnomaly from -pi to pi (not wrapped to 0 to 2*pi)
     * @throws std::invalid_argument if t is not finite
     * @throws std::runtime_error if solveKepler does not converge
     */
    OE propagateKepler(double t) const;

    /**
     * @brief Position: r_ECI = R3(-raan) * R1(-inc) * R3(-argPeriapsis) * r_PQW.
     *
     * PQW is the perifocal frame: P points to periapsis and W along the angular momentum.
     * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 4.
     *
     * @return  [km] position from the body's center, in ECI
     */
    Eigen::Vector3d r_ECI() const;

    /**
     * @brief Velocity: v_ECI = R3(-raan) * R1(-inc) * R3(-argPeriapsis) * v_PQW.
     *
     * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 4.
     *
     * @return  [km/s] inertial velocity, in ECI
     */
    Eigen::Vector3d v_ECI() const;

  private:
    Eigen::Vector3d r_PQW() const;
    Eigen::Vector3d v_PQW() const;
    Eigen::Matrix3d pqw2eci() const;
};

/**
 * @brief Converts degrees to radians: rad = deg * pi / 180.
 *
 * @param deg  [deg] angle
 * @return     [rad] angle
 */
double deg2rad(double deg);

/**
 * @brief Wraps an angle to the range 0 to 2*pi.
 *
 * @param angle  [rad] any angle, positive or negative
 * @return       [rad] equivalent angle, from 0 to 2*pi
 */
double wrapTo2Pi(double angle);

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
 * @brief Orbital elements from position and velocity.
 *
 *   h     = r x v
 *   node  = z x h / |h|
 *   e_vec = (v x h) / mu - r / |r|
 *   a     = |h|^2 / (mu * (1 - ecc^2)),  ecc = |e_vec|
 *
 * The angles come from atan2 of these vectors.
 * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 4.
 *
 * @param r   [km] position from the body's center, in ECI
 * @param v   [km/s] inertial velocity, in ECI
 * @param mu  [km^3/s^2] gravitational parameter of the body
 * @return    elements at this instant, with raan, argPeriapsis and trueAnomaly from 0 to 2*pi
 * @throws std::invalid_argument if the orbit is circular (ecc < 1e-10), equatorial (sin(inc) < 1e-10),
 *         or not elliptical (ecc >= 1)
 */
OE state2OE(const Eigen::Vector3d& r, const Eigen::Vector3d& v, double mu);

}  // namespace orbit
