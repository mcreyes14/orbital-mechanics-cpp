#include "orbit/elements.h"

#include <cmath>
#include <numbers>
#include <stdexcept>

#include <Eigen/Dense>

namespace orbit {

static constexpr double KEPLER_TOLERANCE = 1e-12;     // [rad] stop when the Newton correction to E is smaller
static constexpr int KEPLER_MAX_ITERATIONS = 1000;    // [-] give up after this many Newton steps
static constexpr double HIGH_ECCENTRICITY = 0.8;      // [-] above this, Newton starts from E = pi instead of E = M
static constexpr double MIN_ECCENTRICITY = 1e-10;     // [-] below this, argPeriapsis is undefined
static constexpr double MIN_SIN_INCLINATION = 1e-10;  // [-] below this, raan is undefined

OE::OE(double a_, double ecc_, double inc_, double argPeriapsis_, double raan_, double trueAnomaly_, double mu_)
    : a(a_), ecc(ecc_), inc(inc_), argPeriapsis(argPeriapsis_), raan(raan_), trueAnomaly(trueAnomaly_), mu(mu_) {
    if (!std::isfinite(a) || a <= 0.0) {
        throw std::invalid_argument("OE: a must be positive and finite");
    }
    if (!std::isfinite(ecc) || ecc < 0.0 || ecc >= 1.0) {
        throw std::invalid_argument("OE: ecc must be in [0, 1)");
    }
    if (!std::isfinite(inc) || !std::isfinite(argPeriapsis) || !std::isfinite(raan) || !std::isfinite(trueAnomaly)) {
        throw std::invalid_argument("OE: angles must be finite");
    }
    if (!std::isfinite(mu) || mu <= 0.0) {
        throw std::invalid_argument("OE: mu must be positive and finite");
    }
}

double deg2rad(double deg) {
    return deg / 180.0 * std::numbers::pi;
}

double wrapTo2Pi(double angle) {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    angle = std::fmod(angle, twoPi);
    if (angle < 0.0) {
        angle += twoPi;
    }
    return angle;
}

double OE::period() const {
    return 2.0 * std::numbers::pi * std::sqrt(a * a * a / mu);
}

double OE::orbitEnergy() const {
    return -(mu / (2.0 * a));
}

double OE::meanMotion() const {
    return (2.0 * std::numbers::pi) / period();
}

double OE::eAnom() const {
    return 2.0 * std::atan(std::sqrt((1.0 - ecc) / (1.0 + ecc)) * std::tan(trueAnomaly / 2.0));
}

Eigen::Vector3d OE::r_PQW() const {
    const double E = eAnom();
    const double xP = a * (std::cos(E) - ecc);
    const double yQ = a * std::sqrt(1.0 - ecc * ecc) * std::sin(E);

    return Eigen::Vector3d(xP, yQ, 0.0);
}

Eigen::Vector3d OE::v_PQW() const {
    const double E = eAnom();
    const double n = meanMotion();
    const double rNorm = a * (1.0 - ecc * std::cos(E));
    const double vP = -n * a * a * std::sin(E) / rNorm;
    const double vQ = n * a * a * std::sqrt(1.0 - ecc * ecc) * std::cos(E) / rNorm;

    return Eigen::Vector3d(vP, vQ, 0.0);
}

// Direction cosine matrix R_n(theta) for axis n = 1, 2 or 3, with theta in radians.
// It rotates the coordinate frame by theta, not the vector.
static Eigen::Matrix3d DCM(int n, double theta) {
    Eigen::Matrix3d R;
    // clang-format off: keep matrix as 3 rows
    if (n == 1) {
        R << 1, 0, 0,
             0, std::cos(theta), std::sin(theta),
             0, -std::sin(theta), std::cos(theta);
    } else if (n == 2) {
        R << std::cos(theta), 0, -std::sin(theta),
             0, 1, 0,
             std::sin(theta), 0, std::cos(theta);
    } else if (n == 3) {
        R << std::cos(theta), std::sin(theta), 0,
             -std::sin(theta), std::cos(theta), 0,
             0, 0, 1;
    } else {
        throw std::invalid_argument("DCM: axis must be 1, 2 or 3");
    }
    // clang-format on

    return R;
}

Eigen::Matrix3d OE::pqw2eci() const {
    return DCM(3, -raan) * DCM(1, -inc) * DCM(3, -argPeriapsis);
}

Eigen::Vector3d OE::r_ECI() const {
    return pqw2eci() * r_PQW();
}

Eigen::Vector3d OE::v_ECI() const {
    return pqw2eci() * v_PQW();
}

double OE::angMom() const {
    const Eigen::Vector3d h = r_ECI().cross(v_ECI());
    return h.norm();
}

double solveKepler(double M, double ecc) {
    if (!std::isfinite(M)) {
        throw std::invalid_argument("solveKepler: M must be finite");
    }
    if (!std::isfinite(ecc) || ecc < 0.0 || ecc >= 1.0) {
        throw std::invalid_argument("solveKepler: ecc must be in [0, 1)");
    }

    double E = (ecc > HIGH_ECCENTRICITY) ? std::numbers::pi : M;
    for (int i = 0; i < KEPLER_MAX_ITERATIONS; i++) {
        const double del = -(M - E + ecc * std::sin(E)) / (ecc * std::cos(E) - 1.0);
        E += del;
        if (std::abs(del) < KEPLER_TOLERANCE) {
            return E;
        }
    }
    throw std::runtime_error("solveKepler: did not converge");
}

OE OE::propagateKepler(double t) const {
    const double E0 = eAnom();
    const double M0 = E0 - ecc * std::sin(E0);
    const double M = M0 + meanMotion() * t;
    const double E = solveKepler(wrapTo2Pi(M), ecc);
    const double nu = 2.0 * std::atan(std::sqrt((1.0 + ecc) / (1.0 - ecc)) * std::tan(E / 2.0));

    return OE(a, ecc, inc, argPeriapsis, raan, nu, mu);
}

OE state2OE(const Eigen::Vector3d& r, const Eigen::Vector3d& v, double mu) {
    // vectors that define the orbit, all in ECI
    const Eigen::Vector3d h = r.cross(v);  // specific angular momentum
    const double hNorm = h.norm();
    const Eigen::Vector3d kUnit(0.0, 0.0, 1.0);
    const Eigen::Vector3d node = kUnit.cross(h / hNorm);  // toward the ascending node, length sin(inc)
    const Eigen::Vector3d eccVec = 1.0 / mu * (v.cross(h) - mu * r / r.norm());  // toward periapsis, length ecc
    const double ecc = eccVec.norm();

    if (!std::isfinite(ecc) || ecc >= 1.0) {
        throw std::invalid_argument("state2OE: not an elliptical orbit (ecc >= 1), or r, v or mu is invalid");
    }
    if (ecc < MIN_ECCENTRICITY) {
        throw std::invalid_argument("state2OE: circular orbit, argPeriapsis is undefined");
    }
    if (node.norm() < MIN_SIN_INCLINATION) {
        throw std::invalid_argument("state2OE: equatorial orbit, raan is undefined");
    }

    // size
    const double p = hNorm * hNorm / mu;  // semi-latus rectum
    const double a = p / (1.0 - ecc * ecc);

    // orientation
    const double inc = std::atan2(std::hypot(h[0], h[1]), h[2]);  // already 0 to pi
    const double raan = wrapTo2Pi(std::atan2(h[0], -h[1]));
    const double argPeriapsis = wrapTo2Pi(std::atan2(eccVec.dot(h.cross(node)) / hNorm, eccVec.dot(node)));

    // position along the orbit
    const double trueAnomaly = wrapTo2Pi(std::atan2(hNorm * r.dot(v), hNorm * hNorm - mu * r.norm()));

    return OE(a, ecc, inc, argPeriapsis, raan, trueAnomaly, mu);
}

}  // namespace orbit
