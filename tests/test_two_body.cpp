// Tests of Kepler's problem: each solution is put back in its time equation, and invalid inputs are rejected
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>

#include "check.h"
#include "orbit/two_body.h"
#include "test_orbits.h"

using namespace orbit;

static constexpr double ANOMALY_TOL = 1e-12;    // error allowed in E, H [rad] or B [-], same as KEPLER_TOLERANCE
static constexpr double STUMPFF_TOL = 1e-14;    // [-] error allowed in C(z) or S(z), a margin over rounding (1e-16)
static constexpr double UNIVERSAL_TOL = 1e-11;  // [-] relative error allowed in X, 10 times UNIVERSAL_TOLERANCE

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

// Starts an ellipse at E0 and compares X with the one from solveKepler: X = sqrt(a) * (E - E0)
static void checkUniversalElliptic(const std::string& name, double E0, double dt) {
    const double mu = testGravity.mu;
    const double a = 20000.0;  // [km]
    const double ecc = 0.5;    // [-]
    const double r0 = a * (1.0 - ecc * std::cos(E0));
    const double vr0 = std::sqrt(mu * a) * ecc * std::sin(E0) / r0;
    const double M = E0 - ecc * std::sin(E0) + std::sqrt(mu / (a * a * a)) * dt;
    const double expected = std::sqrt(a) * (solveKepler(M, ecc) - E0);

    check(name, solveKeplerUniversal(dt, r0, vr0, 1.0 / a, mu) / expected - 1.0, UNIVERSAL_TOL);
}

// Starts a hyperbola at H0 and compares X with the one from solveKeplerHyperbolic: X = sqrt(-a) * (H - H0)
static void checkUniversalHyperbolic(const std::string& name, double H0, double dt) {
    const double mu = testGravity.mu;
    const double a = -20000.0;  // [km]
    const double ecc = 1.4;     // [-]
    const double r0 = a * (1.0 - ecc * std::cosh(H0));
    const double vr0 = std::sqrt(-mu * a) * ecc * std::sinh(H0) / r0;
    const double M = -H0 + ecc * std::sinh(H0) + std::sqrt(mu / (-a * a * a)) * dt;
    const double expected = std::sqrt(-a) * (solveKeplerHyperbolic(M, ecc) - H0);

    check(name, solveKeplerUniversal(dt, r0, vr0, 1.0 / a, mu) / expected - 1.0, UNIVERSAL_TOL);
}

// Starts a parabola at B0 and compares X with the one from solveKeplerParabolic: X = sqrt(p) * (B - B0)
static void checkUniversalParabolic(const std::string& name, double B0, double dt) {
    const double mu = testGravity.mu;
    const double p = 16000.0;  // [km]
    const double r0 = p * (1.0 + B0 * B0) / 2.0;
    const double vr0 = std::sqrt(mu / p) * 2.0 * B0 / (1 + B0 * B0);
    const double M = std::sqrt(mu / (p * p * p)) * dt + B0 / 2.0 + B0 * B0 * B0 / 6.0;
    const double expected = std::sqrt(p) * (solveKeplerParabolic(M) - B0);

    check(name, solveKeplerUniversal(dt, r0, vr0, 0.0, mu) / expected - 1.0, UNIVERSAL_TOL);
}

static void testUniversal() {
    checkUniversalElliptic("universal: elliptic, E0 = 1.0, dt = 3600", 1.0, 3600.0);
    checkUniversalElliptic("universal: elliptic, E0 = -1.0, dt = 3600", -1.0, 3600.0);
    checkUniversalElliptic("universal: elliptic, E0 = 1.0, dt = -3600", 1.0, -3600.0);
    checkUniversalElliptic("universal: elliptic, E0 = -1.0, dt = -3600", -1.0, -3600.0);
    checkUniversalElliptic("universal: elliptic, E0 = 1.0, dt = 86400", 1.0, 86400.0);
    checkUniversalElliptic("universal: elliptic, E0 = -1.0, dt = 86400", -1.0, 86400.0);

    checkUniversalHyperbolic("universal: hyperbolic, H0 = 1.0, dt = 3600", 1.0, 3600.0);
    checkUniversalHyperbolic("universal: hyperbolic, H0 = -1.0, dt = 3600", -1.0, 3600.0);
    checkUniversalHyperbolic("universal: hyperbolic, H0 = 1.0, dt = -3600", 1.0, -3600.0);
    checkUniversalHyperbolic("universal: hyperbolic, H0 = -1.0, dt = -3600", -1.0, -3600.0);
    checkUniversalHyperbolic("universal: hyperbolic, H0 = 1.0, dt = 86400", 1.0, 86400.0);
    checkUniversalHyperbolic("universal: hyperbolic, H0 = -1.0, dt = 86400", -1.0, 86400.0);

    checkUniversalParabolic("universal: parabolic, B0 = 1.0, dt = 3600", 1.0, 3600.0);
    checkUniversalParabolic("universal: parabolic, B0 = -1.0, dt = 3600", -1.0, 3600.0);
    checkUniversalParabolic("universal: parabolic, B0 = 1.0, dt = -3600", 1.0, -3600.0);
    checkUniversalParabolic("universal: parabolic, B0 = -1.0, dt = -3600", -1.0, -3600.0);
    checkUniversalParabolic("universal: parabolic, B0 = 1.0, dt = 86400", 1.0, 86400.0);
    checkUniversalParabolic("universal: parabolic, B0 = -1.0, dt = 86400", -1.0, 86400.0);

    check("universal: dt = 0", solveKeplerUniversal(0.0, 10000.0, 1.0, 1.0 / 20000.0, testGravity.mu), 0.0);
}

static void testUniversalRejects() {
    const double dt = 3600.0;            // [s]
    const double r0 = 10000.0;           // [km]
    const double vr0 = 1.0;              // [km/s]
    const double alpha = 1.0 / 20000.0;  // [1/km]
    const double mu = testGravity.mu;

    constexpr double nan = std::numeric_limits<double>::quiet_NaN();

    checkThrows<std::invalid_argument>("solveKeplerUniversal: dt is NaN",
                                       [&] { solveKeplerUniversal(nan, r0, vr0, alpha, mu); });
    checkThrows<std::invalid_argument>("solveKeplerUniversal: r0 = 0",
                                       [&] { solveKeplerUniversal(dt, 0.0, vr0, alpha, mu); });
    checkThrows<std::invalid_argument>("solveKeplerUniversal: mu = 0",
                                       [&] { solveKeplerUniversal(dt, r0, vr0, alpha, 0.0); });
    checkThrows<std::invalid_argument>("solveKeplerUniversal: alpha = 3.0/r0 with vr0 = 0",
                                       [&] { solveKeplerUniversal(dt, r0, 0.0, 3.0 / r0, mu); });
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
    testUniversal();
    testUniversalRejects();

    return failures > 0 ? 1 : 0;
}
