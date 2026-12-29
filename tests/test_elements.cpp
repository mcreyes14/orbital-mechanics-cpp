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

    // ecc, argPeriapsis and trueAnomaly are found from vector components of size ecc, calculated by subtracting terms
    // of size 1. The rounding error is about epsilon, so relative to ecc it grows by 1 / ecc.
    const double smallEccTol = ROUND_OFF_TOL / oe.ecc;  // [-] or [rad], about 2.2e-13 for ecc = 0.01

    check(name + " a", std::abs(back.a - oe.a) / oe.a, ROUND_OFF_TOL);
    check(name + " e", std::abs(back.ecc - oe.ecc) / oe.ecc, smallEccTol);
    check(name + " i", angleDiff(back.inc, oe.inc), ROUND_OFF_TOL);
    check(name + " arg", angleDiff(back.argPeriapsis, oe.argPeriapsis), smallEccTol);
    check(name + " raan", angleDiff(back.raan, oe.raan), ROUND_OFF_TOL);
    check(name + " true anom", angleDiff(back.trueAnomaly, oe.trueAnomaly), smallEccTol);
}

static void testRoundTrip() {
    checkRoundTrip("orbit 1", testOrbit());
    checkRoundTrip("orbit 2", testOrbit2());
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

// state2OE must reject orbits that are not elliptical, or that have undefined angles. The states are calculated before
// each check, so that only an error from state2OE can pass it.
static void testState2OERejects() {
    const OE ok = testOrbit();
    const Eigen::Vector3d r = ok.r_ECI();

    // escape speed is sqrt(2) = 1.41 times circular speed, and this orbit is almost circular
    const Eigen::Vector3d vHyperbolic = 1.5 * ok.v_ECI();
    checkThrows<std::invalid_argument>("hyperbolic state", [&] { state2OE(r, vHyperbolic, ok.mu); });

    // argPeriapsis is undefined
    const OE circular(ok.a, 0.0, ok.inc, ok.argPeriapsis, ok.raan, ok.trueAnomaly, ok.mu);
    const Eigen::Vector3d rCircular = circular.r_ECI();
    const Eigen::Vector3d vCircular = circular.v_ECI();
    checkThrows<std::invalid_argument>("circular state", [&] { state2OE(rCircular, vCircular, ok.mu); });

    // raan is undefined
    const OE equatorial(ok.a, ok.ecc, 0.0, ok.argPeriapsis, ok.raan, ok.trueAnomaly, ok.mu);
    const Eigen::Vector3d rEquatorial = equatorial.r_ECI();
    const Eigen::Vector3d vEquatorial = equatorial.v_ECI();
    checkThrows<std::invalid_argument>("equatorial state", [&] { state2OE(rEquatorial, vEquatorial, ok.mu); });
}

int main() {
    testRoundTrip();
    testRejectsNanAngles();
    testRejectsBadSize();
    testState2OERejects();

    return failures > 0 ? 1 : 0;
}
