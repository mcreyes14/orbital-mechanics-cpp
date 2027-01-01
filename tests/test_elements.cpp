// Tests of the orbital elements: round trip through position and velocity, and rejection of invalid inputs
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include <Eigen/Dense>

#include "check.h"
#include "orbit/elements.h"
#include "test_orbits.h"

using namespace orbit;

// Rounding error expected in the round trip. The factor of 10 is a margin for the chain of operations and for
// differences between compilers.
static constexpr double ROUND_OFF_TOL = 10.0 * std::numeric_limits<double>::epsilon();  // [-] or [rad], about 2.2e-15

// Converts oe to position and velocity and back with state2OE, then compares each element with the original
static void checkRoundTrip(const std::string& name, const OE& oe) {
    const OE back = state2OE(oe.r_ECI(), oe.v_ECI(), oe.mu);

    // argPeriapsis and trueAnomaly are found from vector components of size ecc, calculated by subtracting terms of
    // size 1. The rounding error is about epsilon, so in the angles it grows by 1 / ecc. A circular orbit doesn't have
    // this error, because trueAnomaly is measured from the node instead.
    const double angleTol = (oe.ecc > 0.0) ? ROUND_OFF_TOL / oe.ecc : ROUND_OFF_TOL;  // [rad], 2.2e-13 for ecc = 0.01

    check(name + " p", std::abs(back.p - oe.p) / oe.p, ROUND_OFF_TOL);
    // a = p / (1 - ecc^2), so it has the rounding error of p, plus the one of ecc multiplied by 2 * ecc / |1 - ecc^2|
    if (std::isfinite(oe.a)) {
        const double aTol = ROUND_OFF_TOL * (1.0 + 2.0 * oe.ecc / std::abs(1.0 - oe.ecc * oe.ecc));  // [-]
        check(name + " a", std::abs((back.a - oe.a) / oe.a), aTol);
    }
    check(name + " e", std::abs(back.ecc - oe.ecc), ROUND_OFF_TOL);
    check(name + " i", angleDiff(back.inc, oe.inc), ROUND_OFF_TOL);
    check(name + " arg", angleDiff(back.argPeriapsis, oe.argPeriapsis), angleTol);
    check(name + " raan", angleDiff(back.raan, oe.raan), ROUND_OFF_TOL);
    check(name + " true anom", angleDiff(back.trueAnomaly, oe.trueAnomaly), angleTol);
}

static void testRoundTrip() {
    checkRoundTrip("orbit 1", testOrbit());
    checkRoundTrip("orbit 2", testOrbit2());
    checkRoundTrip("hyperbola", testHyperbolicOrbit());
    checkRoundTrip("parabola", testParabolicOrbit());
}

// Orbits with undefined angles. state2OE sets those angles to 0, so they must also be 0 in the original elements.
static void testSpecialCases() {
    const OE ok = testOrbit();

    // raan is undefined
    const OE equatorial(ok.a, ok.ecc, 0.0, ok.argPeriapsis, 0.0, ok.trueAnomaly, ok.mu);
    checkRoundTrip("equatorial", equatorial);
    // raan is undefined
    const OE retroEquatorial(ok.a, ok.ecc, deg2rad(180.0), ok.argPeriapsis, 0.0, ok.trueAnomaly, ok.mu);
    checkRoundTrip("retrograde equatorial", retroEquatorial);
    // argPeriapsis is undefined
    const OE circularInc(ok.a, 0.0, ok.inc, 0.0, ok.raan, ok.trueAnomaly, ok.mu);
    checkRoundTrip("circular inclined", circularInc);
    // argPeriapsis and raan are undefined
    const OE circularEquatorial(ok.a, 0.0, 0.0, 0.0, 0.0, ok.trueAnomaly, ok.mu);
    checkRoundTrip("circular equatorial", circularEquatorial);
}

// Position and velocity of a hyperbola must give back the energy and angular momentum of its elements
static void testHyperbola() {
    const OE oe = testHyperbolicOrbit();
    const Eigen::Vector3d r = oe.r_ECI();
    const Eigen::Vector3d v = oe.v_ECI();

    // energy is the difference of two larger terms, so its rounding error is relative to them, not to the result
    const double kinetic = 0.5 * v.squaredNorm();      // [km^2/s^2]
    const double energy = kinetic - oe.mu / r.norm();  // [km^2/s^2]
    check("hyperbola energy", (energy - oe.orbitEnergy()) / kinetic, ROUND_OFF_TOL);

    const double hExpected = std::sqrt(oe.mu * oe.a * (1.0 - oe.ecc * oe.ecc));  // [km^2/s]
    const double h = r.cross(v).norm();                                          // [km^2/s]
    check("hyperbola angular momentum", (h - hExpected) / hExpected, ROUND_OFF_TOL);
}

// A hyperbola must reject what only an ellipse has, and elements that are not possible
static void testHyperbolaRejects() {
    const OE ok = testHyperbolicOrbit();

    checkThrows<std::invalid_argument>("hyperbola period", [&] { ok.period(); });
    checkThrows<std::invalid_argument>("hyperbola mean motion", [&] { ok.meanMotion(); });
    checkThrows<std::invalid_argument>("hyperbola eccentric anomaly", [&] { ok.eAnom(); });
    checkThrows<std::invalid_argument>(
        "hyperbola positive a", [&] { OE(-ok.a, ok.ecc, ok.inc, ok.argPeriapsis, ok.raan, ok.trueAnomaly, ok.mu); });
    checkThrows<std::invalid_argument>(
        "hyperbola past asymptote", [&] { OE(ok.a, ok.ecc, ok.inc, ok.argPeriapsis, ok.raan, deg2rad(150), ok.mu); });
}

// state2OE must set ecc to exactly 1 if the energy is inside the parabola tolerance (1e-10), and not change it outside
static void testParabolaTolerance() {
    const OE ok = testParabolicOrbit();

    const OE inside = OE::fromP(ok.p, 1.0 + 1e-11, ok.inc, ok.argPeriapsis, ok.raan, ok.trueAnomaly, ok.mu);
    const OE insideBack = state2OE(inside.r_ECI(), inside.v_ECI(), ok.mu);
    check("ecc inside parabola tolerance", insideBack.ecc - 1.0, 0.0);

    const OE outside = OE::fromP(ok.p, 1.0 + 1e-9, ok.inc, ok.argPeriapsis, ok.raan, ok.trueAnomaly, ok.mu);
    const OE outsideBack = state2OE(outside.r_ECI(), outside.v_ECI(), ok.mu);
    check("ecc outside parabola tolerance", outsideBack.ecc - outside.ecc, ROUND_OFF_TOL);

    // the same ecc as "inside", but far from periapsis, where r is larger and the energy term is above the tolerance
    const OE far = OE::fromP(ok.p, 1.0 + 1e-11, ok.inc, ok.argPeriapsis, ok.raan, deg2rad(175.0), ok.mu);
    const OE farBack = state2OE(far.r_ECI(), far.v_ECI(), ok.mu);
    check("ecc far from periapsis", farBack.ecc - far.ecc, ROUND_OFF_TOL);
}

// fromP must calculate the same semi-major axis that the constructor was given
static void testFromP() {
    const OE ellipse = testOrbit();
    const OE ellipseP = OE::fromP(ellipse.p, ellipse.ecc, ellipse.inc, ellipse.argPeriapsis, ellipse.raan,
                                  ellipse.trueAnomaly, ellipse.mu);
    check("fromP ellipse a", (ellipseP.a - ellipse.a) / ellipse.a, ROUND_OFF_TOL);

    const OE hyperbola = testHyperbolicOrbit();
    const OE hyperbolaP = OE::fromP(hyperbola.p, hyperbola.ecc, hyperbola.inc, hyperbola.argPeriapsis, hyperbola.raan,
                                    hyperbola.trueAnomaly, hyperbola.mu);
    check("fromP hyperbola a", (hyperbolaP.a - hyperbola.a) / hyperbola.a, ROUND_OFF_TOL);
}

// Position and velocity of a parabola must give back the energy and angular momentum of its elements
static void testParabola() {
    const OE oe = testParabolicOrbit();
    const Eigen::Vector3d r = oe.r_ECI();
    const Eigen::Vector3d v = oe.v_ECI();

    // energy is the difference of two larger terms, so its rounding error is relative to them, not to the result
    const double kinetic = 0.5 * v.squaredNorm();      // [km^2/s^2]
    const double energy = kinetic - oe.mu / r.norm();  // [km^2/s^2]
    check("parabola energy", (energy - oe.orbitEnergy()) / kinetic, ROUND_OFF_TOL);
    check("parabola orbitEnergy", oe.orbitEnergy(), 0.0);

    const double hExpected = std::sqrt(oe.mu * oe.p);  // [km^2/s]
    const double h = r.cross(v).norm();                // [km^2/s]
    check("parabola angular momentum", (h - hExpected) / hExpected, ROUND_OFF_TOL);
}

// A parabola must reject what only an ellipse has, and elements that are not possible
static void testParabolaRejects() {
    const OE ok = testParabolicOrbit();

    checkThrows<std::invalid_argument>("parabola period", [&] { ok.period(); });
    checkThrows<std::invalid_argument>("parabola negative p", [&] {
        OE::fromP(-ok.p, ok.ecc, ok.inc, ok.argPeriapsis, ok.raan, ok.trueAnomaly, ok.mu);
    });
    checkThrows<std::invalid_argument>(
        "parabola infinity", [&] { OE::fromP(ok.p, ok.ecc, ok.inc, ok.argPeriapsis, ok.raan, deg2rad(180), ok.mu); });
}

// The OE constructor must reject a NaN in any of the four angles. All the other inputs are valid.
static void testRejectsNanAngles() {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    const OE ok = testOrbit();

    checkThrows<std::invalid_argument>("NaN inc",
                                       [&] { OE(ok.a, ok.ecc, nan, ok.argPeriapsis, ok.raan, ok.trueAnomaly, ok.mu); });
    checkThrows<std::invalid_argument>("NaN arg",
                                       [&] { OE(ok.a, ok.ecc, ok.inc, nan, ok.raan, ok.trueAnomaly, ok.mu); });
    checkThrows<std::invalid_argument>("NaN raan",
                                       [&] { OE(ok.a, ok.ecc, ok.inc, ok.argPeriapsis, nan, ok.trueAnomaly, ok.mu); });
    checkThrows<std::invalid_argument>("NaN true anom",
                                       [&] { OE(ok.a, ok.ecc, ok.inc, ok.argPeriapsis, ok.raan, nan, ok.mu); });
}

// The OE constructor must reject a size or shape that is not an ellipse. All the other inputs are valid.
static void testRejectsBadSize() {
    constexpr double infinity = std::numeric_limits<double>::infinity();
    const OE ok = testOrbit();

    checkThrows<std::invalid_argument>(
        "infinite a", [&] { OE(infinity, ok.ecc, ok.inc, ok.argPeriapsis, ok.raan, ok.trueAnomaly, ok.mu); });
    checkThrows<std::invalid_argument>(
        "negative a", [&] { OE(-ok.a, ok.ecc, ok.inc, ok.argPeriapsis, ok.raan, ok.trueAnomaly, ok.mu); });
    checkThrows<std::invalid_argument>(
        "negative ecc", [&] { OE(ok.a, -0.1, ok.inc, ok.argPeriapsis, ok.raan, ok.trueAnomaly, ok.mu); });
    // exactly 1 is a parabola, the first value that is not allowed
    checkThrows<std::invalid_argument>("parabolic ecc",
                                       [&] { OE(ok.a, 1.0, ok.inc, ok.argPeriapsis, ok.raan, ok.trueAnomaly, ok.mu); });
}

// state2OE must reject values that are NaN or zero, and a velocity parallel to the position. The states are calculated
// before each check, so that only an error from state2OE can pass it.
static void testState2OERejects() {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    const OE ok = testOrbit();
    const Eigen::Vector3d r = ok.r_ECI();
    const Eigen::Vector3d rInvalid(nan, r[1], r[2]);
    const Eigen::Vector3d zero = Eigen::Vector3d::Zero();
    const Eigen::Vector3d v = ok.v_ECI();

    checkThrows<std::invalid_argument>("NaN position", [&] { state2OE(rInvalid, v, ok.mu); });
    checkThrows<std::invalid_argument>("NaN velocity", [&] { state2OE(r, rInvalid, ok.mu); });
    checkThrows<std::invalid_argument>("Zero mu", [&] { state2OE(r, v, 0.0); });
    checkThrows<std::invalid_argument>("Zero position", [&] { state2OE(zero, v, ok.mu); });
    checkThrows<std::invalid_argument>("Zero velocity", [&] { state2OE(r, zero, ok.mu); });
    checkThrows<std::invalid_argument>("v parallel to r", [&] { state2OE(r, r / 1000.0, ok.mu); });
}

int main() {
    testRoundTrip();
    testSpecialCases();
    testRejectsNanAngles();
    testRejectsBadSize();
    testState2OERejects();
    testHyperbola();
    testHyperbolaRejects();
    testFromP();
    testParabola();
    testParabolaRejects();
    testParabolaTolerance();

    return failures > 0 ? 1 : 0;
}
