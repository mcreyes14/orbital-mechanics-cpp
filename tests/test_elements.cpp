// Tests of the orbital elements: round trip through position and velocity, and rejection of invalid inputs
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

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

    checkThrows<std::invalid_argument>(
        "NaN inc", [&] { OE(ok.a, ok.ecc, nan, ok.argPeriapsis, ok.raan, ok.trueAnomaly, ok.mu); });
    checkThrows<std::invalid_argument>(
        "NaN arg", [&] { OE(ok.a, ok.ecc, ok.inc, nan, ok.raan, ok.trueAnomaly, ok.mu); });
    checkThrows<std::invalid_argument>(
        "NaN raan", [&] { OE(ok.a, ok.ecc, ok.inc, ok.argPeriapsis, nan, ok.trueAnomaly, ok.mu); });
    checkThrows<std::invalid_argument>(
        "NaN true anom", [&] { OE(ok.a, ok.ecc, ok.inc, ok.argPeriapsis, ok.raan, nan, ok.mu); });
}

int main() {
    testRoundTrip();
    testRejectsNanAngles();

    return failures > 0 ? 1 : 0;
}
