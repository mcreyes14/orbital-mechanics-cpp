// header file for force models
#pragma once
#include <Eigen/Dense>

namespace orbit {

/** @brief Spacecraft properties for the cannonball (attitude-independent) drag model */
struct DragProperties {
    double dragCoeff;      ///< [-] drag coefficient, Cd
    double projectedArea;  ///< [m^2] area facing the velocity direction
    double mass;           ///< [kg] spacecraft mass
};

/** @brief Exponential atmosphere: rho(r) = refDensity * exp(-(r - refRadius) / scaleHeight) */
struct ExponentialAtmosphere {
    double refDensity;   ///< [kg/m^3] density at refRadius
    double refRadius;    ///< [km] distance from the body's center where refDensity applies
    double scaleHeight;  ///< [km] altitude increase that reduces density by a factor of e
};

/**
 * @brief Two-body (point-mass) gravitational acceleration: a = -mu * r / |r|^3.
 *
 * Source: Tapley, Schutz & Born, Statistical Orbit Determination, ch. 2.
 *
 * @param r   [km] position from the body's center, in any non-rotating frame
 * @param mu  [km^3/s^2] gravitational parameter of the body
 * @return    [km/s^2] acceleration, in the same frame as r
 */
Eigen::Vector3d accelTwoBody(const Eigen::Vector3d& r, double mu);

/**
 * @brief Acceleration due to J2, the body's equatorial bulge (perturbation only, without the two-body term).
 *
 *   k  = 1.5 * J2 * mu * Re^2 / |r|^5
 *   ax = k * x * (5 z^2 / |r|^2 - 1)
 *   ay = k * y * (5 z^2 / |r|^2 - 1)
 *   az = k * z * (5 z^2 / |r|^2 - 3)
 *
 * Source: Curtis, Orbital Mechanics for Engineering Students, Eq. 12.30.
 *
 * @param r   [km] position from the body's center, in a frame with z along the body's north pole
 * @param mu  [km^3/s^2] gravitational parameter, from the same gravity model as Re and J2
 * @param Re  [km] reference radius of the gravity model
 * @param J2  [-] unnormalized J2 zonal harmonic
 * @return    [km/s^2] acceleration, in the same frame as r
 */
Eigen::Vector3d accelJ2(const Eigen::Vector3d& r, double mu, double Re, double J2);

/**
 * @brief Atmospheric drag acceleration, with a cannonball spacecraft and an atmosphere that rotates with the body.
 *
 *   v_rel = v - [0, 0, omega] x r
 *   a     = -0.5 * (Cd * A / m) * rho(|r|) * |v_rel| * v_rel
 *
 * Source: cannonball drag model, same form as cannonballDrag in Basilisk's dragDynamicEffector.cpp.
 *
 * @param r           [km] position from the body's center, in an inertial frame with z along the body's spin axis
 * @param v           [km/s] inertial velocity, in the same frame as r
 * @param drag        spacecraft drag properties (Cd, A and m above)
 * @param atmosphere  exponential atmosphere, gives rho(|r|)
 * @param omega       [rad/s] rotation rate of the body and its atmosphere about +z
 * @return            [km/s^2] acceleration, in the same frame as r
 */
Eigen::Vector3d accelDrag(const Eigen::Vector3d& r,
                          const Eigen::Vector3d& v,
                          const DragProperties& drag,
                          const ExponentialAtmosphere& atmosphere,
                          double omega);

/**
 * @brief Gradient of the two-body acceleration: da/dr = mu * (3 * r * r^T / |r|^5 - I / |r|^3).
 *
 * Source: derived by differentiating accelTwoBody with respect to r.
 *
 * @param r   [km] position from the body's center, in any non-rotating frame
 * @param mu  [km^3/s^2] gravitational parameter of the body
 * @return    [1/s^2] 3x3 matrix, element (i,j) = da_i/dr_j, in the same frame as r
 */
Eigen::Matrix3d gradTwoBody(const Eigen::Vector3d& r, double mu);

}  // namespace orbit
