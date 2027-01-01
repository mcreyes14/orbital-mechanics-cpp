// Tests of Kepler's problem: each solution is put back in its time equation, and invalid inputs are rejected
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>

#include "check.h"
#include "orbit/two_body.h"

using namespace orbit;

static constexpr double ANOMALY_TOL = 1e-12;  // error allowed in E, H [rad] or B [-], same as KEPLER_TOLERANCE
static constexpr double STUMPFF_TOL = 1e-14;  // [-] error allowed in C(z) or S(z), a margin over rounding (1e-16)

// Solves for H, then calculates M from it and compares it with the original
static void checkHyperbolic(const std::string& name, double M, double ecc) {
    const double H = solveKeplerHyperbolic(M, ecc);
    const double backM = ecc * std::sinh(H) - H;
    const double tol = ANOMALY_TOL * (ecc * std::cosh(H) - 1.0);  // [rad] error in H times dM/dH

    check(name, backM - M, tol);
}

static void testHyperbolic() {
    checkHyperbolic("hyperbolic: M = 1.0", 1.0, 1.4);
    checkHyperbolic("hyperbolic: M = -1.0", -1.0, 1.4);
    checkHyperbolic("hyperbolic: M = 1000.0", 1000.0, 1.4);
    checkHyperbolic("hyperbolic: M = -1000.0", -1000.0, 1.4);
    checkHyperbolic("hyperbolic: M = 1e-3, ecc near 1", 1e-3, 1.0 + 1e-7);
    checkHyperbolic("hyperbolic: M = -1e-3, ecc near 1", -1e-3, 1.0 + 1e-7);
    // Newton fails here if it starts on the wrong side of H = 0
    checkHyperbolic("hyperbolic: M = -8.0, ecc = 1.001", -8.0, 1.001);
    checkHyperbolic("hyperbolic: M = 0.0", 0.0, 1.4);
}

// M must be finite, and ecc must be finite and greater than 1
static void testHyperbolaRejects() {
    const double M = 1.0;
    const double ecc = 1.4;
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double infinity = std::numeric_limits<double>::infinity();

    checkThrows<std::invalid_argument>("hyperbolic: M is NaN", [&] { solveKeplerHyperbolic(nan, ecc); });
    checkThrows<std::invalid_argument>("hyperbolic: M is inf", [&] { solveKeplerHyperbolic(infinity, ecc); });
    checkThrows<std::invalid_argument>("hyperbolic: ecc is 1.0", [&] { solveKeplerHyperbolic(M, 1.0); });
    checkThrows<std::invalid_argument>("hyperbolic: ecc is 0.5", [&] { solveKeplerHyperbolic(M, 0.5); });
    checkThrows<std::invalid_argument>("hyperbolic: ecc is NaN", [&] { solveKeplerHyperbolic(M, nan); });
}

// Solves for E, then calculates M from it and compares it with the original
static void checkElliptic(const std::string& name, double M, double ecc) {
    const double E = solveKepler(M, ecc);
    const double backM = E - ecc * std::sin(E);
    const double tol = ANOMALY_TOL * (1.0 - ecc * std::cos(E));  // [rad] error in E times dM/dE

    check(name, backM - M, tol);
}

static void testElliptic() {
    checkElliptic("elliptic: M = 1.0, ecc = 0.0", 1.0, 0.0);
    checkElliptic("elliptic: M = 0.0, ecc = 0.01", 0.0, 0.01);
    checkElliptic("elliptic: M = pi, ecc = 0.01", std::numbers::pi, 0.01);
    checkElliptic("elliptic: M = 1, ecc = 0.8", 1.0, 0.8);
    checkElliptic("elliptic: M = 1, ecc = 0.81", 1.0, 0.81);
    checkElliptic("elliptic: M = 0.001, ecc = 0.99", 0.001, 0.99);
    checkElliptic("elliptic: M = 2pi-0.001, ecc = 0.99", 2 * std::numbers::pi - 0.001, 0.99);
}

// M must be finite, and ecc must be finite and [0, 1)
static void testEllipticRejects() {
    const double M = 1.0;
    const double ecc = 0.5;
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double infinity = std::numeric_limits<double>::infinity();

    checkThrows<std::invalid_argument>("elliptic: M is NaN", [&] { solveKepler(nan, ecc); });
    checkThrows<std::invalid_argument>("elliptic: M is inf", [&] { solveKepler(infinity, ecc); });
    checkThrows<std::invalid_argument>("elliptic: ecc is 1.0", [&] { solveKepler(M, 1.0); });
    checkThrows<std::invalid_argument>("elliptic: ecc is 1.4", [&] { solveKepler(M, 1.4); });
    checkThrows<std::invalid_argument>("elliptic: ecc is -0.1", [&] { solveKepler(M, -0.1); });
    checkThrows<std::invalid_argument>("elliptic: ecc is NaN", [&] { solveKepler(M, nan); });
}

// Solves for B, then calculates M from it and compares it with the original
static void checkParabolic(const std::string& name, double M) {
    const double B = solveKeplerParabolic(M);
    const double backM = B / 2.0 + B * B * B / 6.0;
    const double tol = ANOMALY_TOL * (1.0 + B * B) / 2.0;  // [rad] error in B times dM/dB

    check(name, backM - M, tol);
}

static void testParabolic() {
    checkParabolic("parabolic: M = 0.0", 0.0);
    checkParabolic("parabolic: M = 1e-3", 1e-3);
    checkParabolic("parabolic: M = 10000", 10000.0);
    checkParabolic("parabolic: M = -10000", -10000.0);
    checkParabolic("parabolic: M = -1e-3", -1e-3);
    // At a true anomaly of 90 deg, B = tan(45 deg) = 1, so M = 1/2 + 1/6 = 2/3
    check("parabolic: 90 deg", solveKeplerParabolic(2.0 / 3.0) - 1.0, ANOMALY_TOL);
}

// M must be finite
static void testParabolicRejects() {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double infinity = std::numeric_limits<double>::infinity();

    checkThrows<std::invalid_argument>("parabolic: M is NaN", [&] { solveKeplerParabolic(nan); });
    checkThrows<std::invalid_argument>("parabolic: M is inf", [&] { solveKeplerParabolic(infinity); });
}

static void testStumpff() {
    const double pi2 = std::numbers::pi * std::numbers::pi;

    check("stumpff: C(0)", stumpffC(0.0) - 0.5, STUMPFF_TOL);
    check("stumpff: S(0)", stumpffS(0.0) - 1.0 / 6.0, STUMPFF_TOL);

    // Very close to 0, the first two terms of the series are enough. The formulas would lose precision here.
    check("stumpff: C(1e-8)", stumpffC(1e-8) - (0.5 - 1e-8 / 24.0), STUMPFF_TOL);
    check("stumpff: S(1e-8)", stumpffS(1e-8) - (1.0 / 6.0 - 1e-8 / 120.0), STUMPFF_TOL);

    // |z| < 1 uses the series, so compare it with the formulas, where sqrt(0.81) = 0.9
    check("stumpff: C(0.81)", stumpffC(0.81) - (1.0 - std::cos(0.9)) / 0.81, STUMPFF_TOL);
    check("stumpff: S(0.81)", stumpffS(0.81) - (0.9 - std::sin(0.9)) / (0.9 * 0.9 * 0.9), STUMPFF_TOL);
    check("stumpff: C(-0.81)", stumpffC(-0.81) - (std::cosh(0.9) - 1.0) / 0.81, STUMPFF_TOL);
    check("stumpff: S(-0.81)", stumpffS(-0.81) - (std::sinh(0.9) - 0.9) / (0.9 * 0.9 * 0.9), STUMPFF_TOL);

    // |z| >= 1 uses the formulas. At z = pi^2, cos(pi) = -1 and sin(pi) = 0.
    check("stumpff: C(pi^2)", stumpffC(pi2) - 2.0 / pi2, STUMPFF_TOL);
    check("stumpff: S(pi^2)", stumpffS(pi2) - 1.0 / pi2, STUMPFF_TOL);
    check("stumpff: C(-1)", stumpffC(-1.0) - (std::cosh(1.0) - 1.0), STUMPFF_TOL);
    check("stumpff: S(-1)", stumpffS(-1.0) - (std::sinh(1.0) - 1.0), STUMPFF_TOL);
}

// z must be finite
static void testStumpffRejects() {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double infinity = std::numeric_limits<double>::infinity();

    checkThrows<std::invalid_argument>("stumpff: C(NaN)", [&] { stumpffC(nan); });
    checkThrows<std::invalid_argument>("stumpff: C(inf)", [&] { stumpffC(infinity); });
    checkThrows<std::invalid_argument>("stumpff: S(NaN)", [&] { stumpffS(nan); });
    checkThrows<std::invalid_argument>("stumpff: S(inf)", [&] { stumpffS(infinity); });
}

int main() {
    testHyperbolic();
    testHyperbolaRejects();
    testElliptic();
    testEllipticRejects();
    testParabolic();
    testParabolicRejects();
    testStumpff();
    testStumpffRejects();

    return failures > 0 ? 1 : 0;
}
