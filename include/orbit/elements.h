// Header file for orbital elements
// Angles in radians. a and mu in consistent units (e.g. km and km^3/s^2).
#pragma once  // include this header only once per .cpp file

#include <Eigen/Dense>

namespace orbit {

/**
 * @brief Classical orbital elements of a two-body orbit, with the mu they were defined with.
 *
 * Units are km and s here, but any consistent set works. Angles are always in radians.
 * ECI is an Earth-centered inertial frame with z along the north pole.
 */
class OE {
  public:
    double a;             ///< [km] semi-major axis, a > 0 ellipse, a < 0 hyperbola, inf for parabola
    double ecc;           ///< [-] eccentricity, 0 <= ecc < 1 ellipse, ecc > 1 hyperbola, ecc = 1 for parabola
    double inc;           ///< [rad] inclination
    double argPeriapsis;  ///< [rad] argument of periapsis
    double raan;          ///< [rad] right ascension of the ascending node
    double trueAnomaly;   ///< [rad] true anomaly
    double mu;            ///< [km^3/s^2] gravitational parameter of the central body
    double p;             ///< [km] semi-latus rectum, p > 0, calculated from a and ecc or given to fromP

    /**
     * @brief Creates an orbit from its elements. Parameters are in the same order as the members above, without p.
     *
     * Note: argPeriapsis comes before raan.
     *
     * @throws std::invalid_argument if a <= 0 for ellipses or a >= 0 for hyperbolas, ecc < 0, ecc = 1 (parabola),
     * trueAnomaly is at or beyond asymptote of hyperbola, mu <= 0, or any value is NaN or infinite
     */
    OE(double a_, double ecc_, double inc_, double argPeriapsis_, double raan_, double trueAnomaly_, double mu_);

    /**
     * @brief Creates an orbit from p instead of a. It works for every type of orbit, and is the only way to create a
     *        parabola (ecc = 1), where a is infinite.
     *
     * @param p_  [km] semi-latus rectum, p > 0. The other parameters are the same as in the constructor.
     * @throws std::invalid_argument if p <= 0, or for the same reasons as the constructor
     */
    static OE
    fromP(double p_, double ecc_, double inc_, double argPeriapsis_, double raan_, double trueAnomaly_, double mu_);

    /**
     * @brief Orbital period: T = 2 * pi * sqrt(a^3 / mu).
     *
     * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 2.
     *
     * @return  [s] time to complete one orbit
     *
     * @throws std::invalid_argument if ecc >= 1 (not an elliptical orbit)
     */
    double period() const;

    /**
     * @brief Specific orbital energy: energy = -mu / (2 * a).
     *
     * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 2.
     *
     * @return  [km^2/s^2] energy per unit mass, negative for ellipse, 0 for parabola, and positive for hyperbola
     */
    double orbitEnergy() const;

    /**
     * @brief Mean motion: n = 2 * pi / T.
     *
     * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 3.
     *
     * @return  [rad/s] average angular rate over one orbit
     *
     * @throws std::invalid_argument if ecc >= 1 (not an elliptical orbit)
     */
    double meanMotion() const;

    /**
     * @brief Eccentric anomaly from true anomaly: tan(E/2) = sqrt((1 - ecc) / (1 + ecc)) * tan(trueAnomaly / 2).
     *
     * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 3.
     *
     * @return  [rad] eccentric anomaly E, from -pi to pi (not wrapped to 0 to 2*pi)
     *
     * @throws std::invalid_argument if ecc >= 1 (not an elliptical orbit)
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
    // Sets every member and checks them. The public constructor and fromP both use it.
    OE(double a_,
       double p_,
       double ecc_,
       double inc_,
       double argPeriapsis_,
       double raan_,
       double trueAnomaly_,
       double mu_);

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
 * @brief Orbital elements from position and velocity.
 *
 *   h     = r x v
 *   node  = z x h / |h|
 *   e_vec = (v x h) / mu - r / |r|
 *   p     = |h|^2 / mu, ecc = |e_vec|
 *
 * The angles come from atan2 of these vectors.
 * Source: Curtis, Orbital Mechanics for Engineering Students, ch. 4.
 *
 * @param r   [km] position from the body's center, in ECI
 * @param v   [km/s] inertial velocity, in ECI
 * @param mu  [km^3/s^2] gravitational parameter of the body
 * @return    elements at this instant, with raan, argPeriapsis and trueAnomaly from 0 to 2*pi
 *            Undefined angles are set to 0.0, as in SPICE's oscelt_c:
 *            - equatorial (sin(inc) < 1e-10): raan = 0.0, and argPeriapsis measured from X axis
 *            - circular (ecc < 1e-10): argPeriapsis = 0.0, and trueAnomaly measured from ascending node
 *            - both: raan = argPeriapsis = 0.0, trueAnomaly measured from X axis
 *            If |2 - |r| * |v|^2 / mu| < 1e-10 (energy almost 0), it is a parabola: ecc = 1 and a is infinite.
 * @throws std::invalid_argument if r or v is NaN or infinite, mu is not positive and finite, r is zero, or the orbit is
 *         almost a straight line (p / |r| < 1e-10), which includes v = 0 and v parallel to r
 */
OE state2OE(const Eigen::Vector3d& r, const Eigen::Vector3d& v, double mu);

}  // namespace orbit
