// Tests of Kepler's problem: each solution is put back in its time equation, and invalid inputs are rejected
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "check.h"
#include "orbit/two_body.h"

using namespace orbit;

static constexpr double ANOMALY_TOL = 1e-12;  // [rad] error allowed in H, same as KEPLER_TOLERANCE in two_body.cpp

// Solves for H, then calculates M from it and compares it with the original
static void checkHyperbolic(const std::string& name, double M, double ecc) {
    const double H = solveKeplerHyperbolic(M, ecc);
    const double backM = ecc * std::sinh(H) - H;
    const double tol = ANOMALY_TOL * (ecc * std::cosh(H) - 1.0);  // [rad] error in H times dM/dH

    check(name, backM - M, tol);
}

static void testHyperbolic() {
    checkHyperbolic("M = 1.0", 1.0, 1.4);
    checkHyperbolic("M = -1.0", -1.0, 1.4);
    checkHyperbolic("M = 1000.0", 1000.0, 1.4);
    checkHyperbolic("M = -1000.0", -1000.0, 1.4);
    checkHyperbolic("M = 1e-3, ecc near 1", 1e-3, 1.0 + 1e-7);
    checkHyperbolic("M = -1e-3, ecc near 1", -1e-3, 1.0 + 1e-7);
    checkHyperbolic("M = -8.0, ecc = 1.001", -8.0, 1.001);  // Newton fails here if it starts on the wrong side of H = 0
    checkHyperbolic("M = 0.0", 0.0, 1.4);
}

// M must be finite, and ecc must be finite and greater than 1
static void testHyperbolaRejects() {
    const double M = 1.0;
    const double ecc = 1.4;
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double infinity = std::numeric_limits<double>::infinity();

    checkThrows<std::invalid_argument>("M is NaN", [&] { solveKeplerHyperbolic(nan, ecc); });
    checkThrows<std::invalid_argument>("M is inf", [&] { solveKeplerHyperbolic(infinity, ecc); });
    checkThrows<std::invalid_argument>("ecc is 1.0", [&] { solveKeplerHyperbolic(M, 1.0); });
    checkThrows<std::invalid_argument>("ecc is 0.5", [&] { solveKeplerHyperbolic(M, 0.5); });
    checkThrows<std::invalid_argument>("ecc is NaN", [&] { solveKeplerHyperbolic(M, nan); });
}

int main() {
    testHyperbolic();
    testHyperbolaRejects();

    return failures > 0 ? 1 : 0;
}
