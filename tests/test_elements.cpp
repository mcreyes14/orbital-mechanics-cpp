// Tests of the orbital elements: elements to position and velocity, and back
#include <cmath>
#include <limits>
#include <string>

#include "check.h"
#include "orbit/elements.h"
#include "test_orbits.h"

using namespace orbit;

// Rounding error expected in the round trip. The factor of 100 is a margin for the chain of operations and for
// differences between compilers.
static constexpr double ROUND_OFF_TOL = 100.0 * std::numeric_limits<double>::epsilon();  // [-] or [rad], about 2.2e-14

// Converts oe to position and velocity and back with state2OE, then compares each element with the original
static void checkRoundTrip(const std::string& name, const OE& oe) {
    const OE back = state2OE(oe.r_ECI(), oe.v_ECI(), oe.mu);

    // ecc, argPeriapsis and trueAnomaly are found from vector components of size ecc, calculated by subtracting terms
    // of size 1. The rounding error is about epsilon, so relative to ecc it grows by 1 / ecc.
    const double smallEccTol = ROUND_OFF_TOL / oe.ecc;  // [-] or [rad], about 2.2e-12 for ecc = 0.01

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

int main() {
    testRoundTrip();

    return failures > 0 ? 1 : 0;
}
