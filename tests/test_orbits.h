// Orbits and gravity model shared by the test programs
#pragma once  // include this header only once per .cpp file

#include "orbit/constants.h"
#include "orbit/elements.h"

/// Gravity model used by all the tests. The measured errors in the test comments were obtained with it.
inline constexpr orbit::GravityModel testGravity = orbit::earthTSB;

/**
 * @brief Low Earth orbit, nearly circular, with all its angles below 90 deg.
 *
 * @return  elements in km and rad, with mu from testGravity
 */
inline orbit::OE testOrbit() {
    const double a = 7000.0;                           // [km]
    const double ecc = 0.01;                           // [-]
    const double inc = orbit::deg2rad(50.0);           // [rad]
    const double argPeriapsis = orbit::deg2rad(30.0);  // [rad]
    const double raan = orbit::deg2rad(40.0);          // [rad]
    const double trueAnomaly = orbit::deg2rad(50.0);   // [rad]

    return orbit::OE(a, ecc, inc, argPeriapsis, raan, trueAnomaly, testGravity.mu);
}

/**
 * @brief Same size, shape and inclination as testOrbit, but with the other angles above 180 deg.
 *
 * It catches quadrant errors, which testOrbit can't show because its angles are all in the first quadrant.
 *
 * @return  elements in km and rad, with mu from testGravity
 */
inline orbit::OE testOrbit2() {
    const double a = 7000.0;                            // [km]
    const double ecc = 0.01;                            // [-]
    const double inc = orbit::deg2rad(50.0);            // [rad]
    const double argPeriapsis = orbit::deg2rad(200.0);  // [rad]
    const double raan = orbit::deg2rad(300.0);          // [rad]
    const double trueAnomaly = orbit::deg2rad(250.0);   // [rad]

    return orbit::OE(a, ecc, inc, argPeriapsis, raan, trueAnomaly, testGravity.mu);
}

/**
 * @brief Hyperbola with its periapsis at 8000 km, and the same angles as testOrbit.
 *
 * @return  elements in km and rad, with mu from testGravity
 */
inline orbit::OE testHyperbolicOrbit() {
    const double a = -20000.0;                         // [km]
    const double ecc = 1.4;                            // [-]
    const double inc = orbit::deg2rad(50.0);           // [rad]
    const double argPeriapsis = orbit::deg2rad(30.0);  // [rad]
    const double raan = orbit::deg2rad(40.0);          // [rad]
    const double trueAnomaly = orbit::deg2rad(50.0);   // [rad]

    return orbit::OE(a, ecc, inc, argPeriapsis, raan, trueAnomaly, testGravity.mu);
}

/**
 * @brief Parabola with p = 16000, its periapsis at 8000 km, same angles as testOrbit.
 *
 * @return  elements in km and rad, with mu from testGravity
 */
inline orbit::OE testParabolicOrbit() {
    const double p = 16000;                            // [km]
    const double ecc = 1.0;                            // [-]
    const double inc = orbit::deg2rad(50.0);           // [rad]
    const double argPeriapsis = orbit::deg2rad(30.0);  // [rad]
    const double raan = orbit::deg2rad(40.0);          // [rad]
    const double trueAnomaly = orbit::deg2rad(50.0);   // [rad]

    return orbit::OE::fromP(p, ecc, inc, argPeriapsis, raan, trueAnomaly, testGravity.mu);
}
