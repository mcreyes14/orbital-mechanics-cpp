// Tests of the numerical propagator against Kepler, and of the quantities that J2 conserves
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>

#include <Eigen/Dense>

#include "check.h"
#include "orbit/elements.h"
#include "orbit/propagator.h"
#include "orbit/two_body.h"
#include "test_orbits.h"

using namespace orbit;
const double tEnd = 86400.0;
const double mu = testGravity.mu;
const double Re = testGravity.Re;
const double J2 = testGravity.J2;

State testState() {
    OE oe = testOrbit();

    const Eigen::Vector3d r0 = oe.r_ECI();
    const Eigen::Vector3d v0 = oe.v_ECI();

    State s0;
    s0 << r0, v0;
    return s0;
}

void testTwoBody() {
    const OE oe = testOrbit();
    State s0 = testState();

    const State sEnd = propagateRKF78(s0, mu, Re, 0.0, tEnd);

    const OE oeEnd = propagateKepler(oe, tEnd);

    const Eigen::Vector3d rNum = sEnd.head<3>();
    const Eigen::Vector3d rKep = oeEnd.r_ECI();

    const Eigen::Vector3d vNum = sEnd.tail<3>();
    const Eigen::Vector3d vKep = oeEnd.v_ECI();

    // Check results
    const double error_r = (rNum - rKep).norm();
    const double error_v = (vNum - vKep).norm();
    // measured 2.4e-6 km and 2.7e-9 km/s over 1 day (~15 orbits) with integrator tol 1e-12; tol is about 10x the
    // measured value.
    const double tol_r = 2.5e-5;
    const double tol_v = 2.7e-8;

    check("r error", error_r, tol_r);
    check("v error", error_v, tol_v);
}

// Same as testTwoBody, but going backward in time from the same initial state
static void testBackwardTwoBody() {
    const State sEnd = propagateRKF78(testState(), mu, Re, 0.0, -tEnd);
    const OE oeEnd = propagateKepler(testOrbit(), -tEnd);

    const double rErr = (sEnd.head<3>() - oeEnd.r_ECI()).norm();  // [km]
    const double vErr = (sEnd.tail<3>() - oeEnd.v_ECI()).norm();  // [km/s]

    // measured 2.4e-6 km and 2.6e-9 km/s over 1 day backward; same tolerances as testTwoBody, about 10x that
    check("backward r error", rErr, 2.5e-5);
    check("backward v error", vErr, 2.7e-8);
}

// Compares propagateKepler with RKF7(8) without J2, from the same initial state. t is negative to go backward.
static void checkKepler(const std::string& name, const OE& oe, double t, double rTol, double vTol) {
    State s0;
    s0 << oe.r_ECI(), oe.v_ECI();

    const State sNum = propagateRKF78(s0, mu, Re, 0.0, t);
    const OE oeKep = propagateKepler(oe, t);

    check(name + " r error", (sNum.head<3>() - oeKep.r_ECI()).norm(), rTol);  // [km]
    check(name + " v error", (sNum.tail<3>() - oeKep.v_ECI()).norm(), vTol);  // [km/s]
}

static void testKeplerHyperbola() {
    // measured 5.8e-7 km and 6.2e-12 km/s, the largest of forward and backward, over 1 day with integrator tol 1e-12;
    // tol is about 10x that
    const double rTol = 5.8e-6;   // [km]
    const double vTol = 6.2e-11;  // [km/s]

    checkKepler("hyperbola", testHyperbolicOrbit(), tEnd, rTol, vTol);
    checkKepler("backward hyperbola", testHyperbolicOrbit(), -tEnd, rTol, vTol);
}

static void testKeplerParabola() {
    // measured 9.9e-7 km and 1.3e-11 km/s, the largest of forward and backward, over 1 day with integrator tol 1e-12;
    // tol is about 10x that
    const double rTol = 9.9e-6;   // [km]
    const double vTol = 1.3e-10;  // [km/s]

    checkKepler("parabola", testParabolicOrbit(), tEnd, rTol, vTol);
    checkKepler("backward parabola", testParabolicOrbit(), -tEnd, rTol, vTol);
}

// Compares propagateFG with RKF7(8) without J2, from the same initial state. t is negative to go backward.
static void checkFG(const std::string& name, const OE& oe, double t, double rTol, double vTol) {
    State s0;
    s0 << oe.r_ECI(), oe.v_ECI();

    const State sNum = propagateRKF78(s0, mu, Re, 0.0, t);
    const State sFG = propagateFG(s0, mu, t);

    check(name + " r error", (sNum.head<3>() - sFG.head<3>()).norm(), rTol);  // [km]
    check(name + " v error", (sNum.tail<3>() - sFG.tail<3>()).norm(), vTol);  // [km/s]
}

static void testFG() {
    // measured 2.4e-6 km and 2.6e-9 km/s over 1 day; same tolerances as testTwoBody, about 10x that
    checkFG("FG ellipse", testOrbit2(), tEnd, 2.5e-5, 2.7e-8);
    checkFG("FG backward ellipse", testOrbit2(), -tEnd, 2.5e-5, 2.7e-8);
    // measured 5.8e-7 km and 6.2e-12 km/s over 1 day; same tolerances as testKeplerHyperbola, about 10x that
    checkFG("FG hyperbola", testHyperbolicOrbit(), tEnd, 5.8e-6, 6.2e-11);
    checkFG("FG backward hyperbola", testHyperbolicOrbit(), -tEnd, 5.8e-6, 6.2e-11);
    // measured 1.0e-6 km and 1.3e-11 km/s over 1 day; same tolerances as testKeplerParabola, about 10x that
    checkFG("FG parabola", testParabolicOrbit(), tEnd, 9.9e-6, 1.3e-10);
    checkFG("FG backward parabola", testParabolicOrbit(), -tEnd, 9.9e-6, 1.3e-10);
}

double energyJ2(const State& s) {
    double r = s.head<3>().norm();
    double v = s.tail<3>().norm();
    double z = s(2);

    double E = v * v / 2.0 - mu / r + mu * J2 * Re * Re / (2.0 * r * r * r) * (3.0 * z * z / (r * r) - 1.0);

    return E;
}

void testHz() {
    State s0 = testState();

    const Eigen::Vector3d h0 = s0.head<3>().cross(s0.tail<3>());

    const State sEnd = propagateRKF78(s0, mu, Re, J2, tEnd);

    const Eigen::Vector3d rNum = sEnd.head<3>();
    const Eigen::Vector3d vNum = sEnd.tail<3>();

    const Eigen::Vector3d h1 = rNum.cross(vNum);

    const double rel_error_h = std::abs(h1.z() - h0.z()) / std::abs(h0.z());
    // Check results
    // measured 1.9e-12 over 1 day (~15 orbits) with integrator tol 1e-12; tol is about 10x the measured value.
    const double tol_h = 1.9e-11;

    check("J2, h error", rel_error_h, tol_h);
}

void testEnergy() {
    State s0 = testState();

    const double E0 = energyJ2(s0);

    const State sEnd = propagateRKF78(s0, mu, Re, J2, tEnd);

    const double Eend = energyJ2(sEnd);

    const double rel_error_energy = std::abs(Eend - E0) / std::abs(E0);
    // Check results
    // measured 3.8e-12 over 1 day (~15 orbits) with integrator tol 1e-12; tol is about 10x the measured value.
    const double tol_E = 3.8e-11;

    check("J2, energy error", rel_error_energy, tol_E);
}

// Going forward and then backward with J2 must return to the initial state. This checks the integration, not the J2
// formula: a wrong formula would also return to the start. testEnergy checks the formula.
static void testForwardBackwardJ2() {
    const State s0 = testState();
    const State sEnd = propagateRKF78(s0, mu, Re, J2, tEnd);
    const State sBack = propagateRKF78(sEnd, mu, Re, J2, -tEnd);

    const double rErr = (sBack.head<3>() - s0.head<3>()).norm();  // [km]
    const double vErr = (sBack.tail<3>() - s0.tail<3>()).norm();  // [km/s]

    // measured 3.8e-6 km and 4.1e-9 km/s over 1 day each way with integrator tol 1e-12; tol is about 10x that
    check("J2 round trip r error", rErr, 3.8e-5);
    check("J2 round trip v error", vErr, 4.1e-8);
}

// Compares every point of a two-body path with Kepler, and checks the number of points and their times.
// tEndPath must be a multiple of dt, and is negative to go backward.
static void checkPath(const std::string& name, double tEndPath) {
    const double dt = 60.0;  // [s]
    const Trajectory path = propagateRKF78Path(testState(), mu, Re, 0.0, tEndPath, dt);

    const double expectedPoints = std::abs(tEndPath) / dt + 1.0;  // [-] + 1 for the point at t = 0
    check(name + " points", path.t.size() - expectedPoints, 0.0);

    const OE oe = testOrbit();
    const double signedDt = std::copysign(dt, tEndPath);  // [s] negative when going backward
    double maxErr = 0.0;                                  // [km]
    double maxTimeErr = 0.0;                              // [s]
    for (std::size_t i = 0; i < path.t.size(); i++) {
        const double tExpected = i * signedDt;  // [s] the first point is at t = 0
        maxTimeErr = std::max(maxTimeErr, std::abs(path.t[i] - tExpected));

        const Eigen::Vector3d rKep = propagateKepler(oe, path.t[i]).r_ECI();
        const double err = (path.s[i].head<3>() - rKep).norm();
        if (!std::isfinite(err)) {
            maxErr = err;  // keep the NaN or infinity, so check() fails
            break;
        }
        maxErr = std::max(maxErr, err);
    }
    // 1e-9 s at about 7.5 km/s is 7.5e-9 km, far below the position tolerance of 4e-7 km
    check(name + " max time error", maxTimeErr, 1e-9);

    // measured 4.6e-8 km forward and 5.4e-8 km backward, the largest over all the points; tol is about 7x to 9x that
    check(name + " max position error", maxErr, 4e-7);
}

static void testPath() {
    checkPath("path", tEnd);
    checkPath("backward path", -tEnd);
}

// STM from 0 to t by central differences: column j = (sPlus - sMinus) / (2 * step), where sPlus and sMinus are the
// states at t after adding and subtracting a small step in component j of s0. Two-body only, like propagateRKF78STM.
static Matrix6 finiteDifferenceSTM(const State& s0, double t) {
    // The error falls with step^2 until rounding error takes over, at steps about 10 times smaller than these
    constexpr double positionStep = 0.1;   // [km]
    constexpr double velocityStep = 1e-4;  // [km/s]

    Matrix6 Phi;
    for (int j = 0; j < 6; j++) {
        const double step = (j < 3) ? positionStep : velocityStep;

        State s0Plus = s0;
        State s0Minus = s0;
        s0Plus(j) += step;
        s0Minus(j) -= step;

        const State sPlus = propagateRKF78(s0Plus, mu, Re, 0.0, t);
        const State sMinus = propagateRKF78(s0Minus, mu, Re, 0.0, t);
        Phi.col(j) = (sPlus - sMinus) / (2.0 * step);
    }
    return Phi;
}

// Size of the difference between two matrices, relative to the size of the reference
static double relativeError(const Eigen::Matrix3d& value, const Eigen::Matrix3d& reference) {
    return (value - reference).norm() / reference.norm();
}

// Compares the STM from 0 to t with finite differences. Each 3x3 block is compared separately, because their units are
// different.
static void checkSTM(const std::string& name, double t) {
    const State s0 = testState();
    const Matrix6 Phi = propagateRKF78STM(s0, mu, t).Phi;
    const Matrix6 PhiFD = finiteDifferenceSTM(s0, t);

    // measured 1.9e-8 to 3.4e-8 forward and backward, mostly the step^2 error of the finite differences; tol is 10x
    // the largest
    const double tol = 3.4e-7;  // [-]
    check(name + " dr/dr0", relativeError(Phi.topLeftCorner<3, 3>(), PhiFD.topLeftCorner<3, 3>()), tol);
    check(name + " dr/dv0", relativeError(Phi.topRightCorner<3, 3>(), PhiFD.topRightCorner<3, 3>()), tol);
    check(name + " dv/dr0", relativeError(Phi.bottomLeftCorner<3, 3>(), PhiFD.bottomLeftCorner<3, 3>()), tol);
    check(name + " dv/dv0", relativeError(Phi.bottomRightCorner<3, 3>(), PhiFD.bottomRightCorner<3, 3>()), tol);
}

static void testSTM() {
    const double t = 10000.0;  // [s] about 1.7 orbits
    checkSTM("STM", t);
    checkSTM("backward STM", -t);
}

// The propagation functions must reject a tEnd that is not finite, and a dt that is not positive and finite.
// All the other inputs are valid.
static void testRejectsBadTimes() {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double infinity = std::numeric_limits<double>::infinity();
    const double dt = 60.0;  // [s]
    const State s0 = testState();

    checkThrows<std::invalid_argument>("NaN tEnd", [&] { propagateRKF78(s0, mu, Re, J2, nan); });
    checkThrows<std::invalid_argument>("infinite tEnd", [&] { propagateRKF78(s0, mu, Re, J2, infinity); });
    checkThrows<std::invalid_argument>("STM, NaN tEnd", [&] { propagateRKF78STM(s0, mu, nan); });
    checkThrows<std::invalid_argument>("path, NaN tEnd", [&] { propagateRKF78Path(s0, mu, Re, J2, nan, dt); });

    checkThrows<std::invalid_argument>("path, NaN dt", [&] { propagateRKF78Path(s0, mu, Re, J2, tEnd, nan); });
    checkThrows<std::invalid_argument>("path, infinite dt",
                                       [&] { propagateRKF78Path(s0, mu, Re, J2, tEnd, infinity); });
    checkThrows<std::invalid_argument>("path, zero dt", [&] { propagateRKF78Path(s0, mu, Re, J2, tEnd, 0.0); });
    checkThrows<std::invalid_argument>("path, negative dt", [&] { propagateRKF78Path(s0, mu, Re, J2, tEnd, -dt); });

    checkThrows<std::invalid_argument>("FG, NaN tEnd", [&] { propagateFG(s0, mu, nan); });
}

int main() {
    testTwoBody();
    testBackwardTwoBody();
    testKeplerHyperbola();
    testKeplerParabola();
    testFG();
    testHz();
    testEnergy();
    testForwardBackwardJ2();
    testPath();
    testSTM();
    testRejectsBadTimes();

    return failures > 0 ? 1 : 0;
}
