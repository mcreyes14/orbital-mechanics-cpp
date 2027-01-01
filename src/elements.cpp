#include "orbit/elements.h"

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <Eigen/Dense>

namespace orbit {

static constexpr double MIN_ECCENTRICITY = 1e-10;     // [-] below this, circular orbit and argPeriapsis set to 0
static constexpr double MIN_SIN_INCLINATION = 1e-10;  // [-] below this, the orbit is equatorial and raan is set to 0
static constexpr double PARABOLA_TOLERANCE = 1e-10;   // [-] if |2 - r * v^2 / mu| is smaller, ecc is set to 1
static constexpr double MIN_P_OVER_R = 1e-10;         // [-] if p / r is smaller, the orbit is almost a straight line

OE::OE(double a_, double ecc_, double inc_, double argPeriapsis_, double raan_, double trueAnomaly_, double mu_)
    : OE(a_, a_ * (1.0 - ecc_) * (1.0 + ecc_), ecc_, inc_, argPeriapsis_, raan_, trueAnomaly_, mu_) {}

OE::OE(double a_,
       double p_,
       double ecc_,
       double inc_,
       double argPeriapsis_,
       double raan_,
       double trueAnomaly_,
       double mu_)
    : a(a_), ecc(ecc_), inc(inc_), argPeriapsis(argPeriapsis_), raan(raan_), trueAnomaly(trueAnomaly_), mu(mu_), p(p_) {
    if (!std::isfinite(ecc) || ecc < 0.0) {
        throw std::invalid_argument("OE: ecc must be finite and not negative");
    }
    // p = a * (1 - ecc^2) is only positive if a > 0 for an ellipse, or a < 0 for a hyperbola
    if (!std::isfinite(p) || p <= 0.0) {
        throw std::invalid_argument("OE: a or p is not valid for this ecc (for a parabola, use OE::fromP)");
    }
    if (!std::isfinite(inc) || !std::isfinite(argPeriapsis) || !std::isfinite(raan) || !std::isfinite(trueAnomaly)) {
        throw std::invalid_argument("OE: angles must be finite");
    }
    // r = p / (1 + ecc * cos(trueAnomaly)) must be positive. It is infinite at the asymptote of a hyperbola, and at
    // 180 deg for a parabola.
    if (1.0 + ecc * std::cos(trueAnomaly) <= 0.0) {
        throw std::invalid_argument("OE: trueAnomaly is at or beyond the point where r is infinite");
    }
    if (!std::isfinite(mu) || mu <= 0.0) {
        throw std::invalid_argument("OE: mu must be positive and finite");
    }
}

OE OE::fromP(double p_, double ecc_, double inc_, double argPeriapsis_, double raan_, double trueAnomaly_, double mu_) {
    const double a_ = (ecc_ == 1.0) ? std::numeric_limits<double>::infinity() : p_ / ((1.0 - ecc_) * (1.0 + ecc_));

    return OE(a_, p_, ecc_, inc_, argPeriapsis_, raan_, trueAnomaly_, mu_);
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
    if (ecc >= 1.0) {
        throw std::invalid_argument("OE::period: only an ellipse has a period");
    }
    return 2.0 * std::numbers::pi * std::sqrt(a * a * a / mu);
}

double OE::orbitEnergy() const {
    return -(mu / (2.0 * a));
}

double OE::meanMotion() const {
    return (2.0 * std::numbers::pi) / period();
}

double OE::eAnom() const {
    if (ecc >= 1.0) {
        throw std::invalid_argument("OE::eAnom: only an ellipse has an eccentric anomaly");
    }
    return 2.0 * std::atan(std::sqrt((1.0 - ecc) / (1.0 + ecc)) * std::tan(trueAnomaly / 2.0));
}

Eigen::Vector3d OE::r_PQW() const {
    const double rNorm = p / (1.0 + ecc * std::cos(trueAnomaly));

    return Eigen::Vector3d(rNorm * std::cos(trueAnomaly), rNorm * std::sin(trueAnomaly), 0.0);
}

Eigen::Vector3d OE::v_PQW() const {
    const double vScale = std::sqrt(mu / p);  // [km/s] equivalent to mu / h

    return Eigen::Vector3d(-vScale * std::sin(trueAnomaly), vScale * (ecc + std::cos(trueAnomaly)), 0.0);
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

OE state2OE(const Eigen::Vector3d& r, const Eigen::Vector3d& v, double mu) {
    if (!r.allFinite() || !v.allFinite()) {
        throw std::invalid_argument("state2OE: r and v must be finite");
    }
    if (!std::isfinite(mu) || mu <= 0.0) {
        throw std::invalid_argument("state2OE: mu must be positive and finite");
    }
    const double rNorm = r.norm();
    if (rNorm == 0.0) {
        throw std::invalid_argument("state2OE: r must not be zero");
    }

    // vectors that define the orbit, all in ECI
    const Eigen::Vector3d h = r.cross(v);  // specific angular momentum
    const double hNorm = h.norm();

    const double p = hNorm * hNorm / mu;  // semi-latus rectum
    if (p < MIN_P_OVER_R * rNorm) {
        throw std::invalid_argument("state2OE: v is zero or almost parallel to r, so there is no orbit plane");
    }

    const Eigen::Vector3d kUnit(0.0, 0.0, 1.0);
    Eigen::Vector3d node = kUnit.cross(h / hNorm);  // toward the ascending node, length sin(inc)

    // equatorial orbit: there is no node, so use the x axis. Then raan = 0 and argPeriapsis is measured from x.
    if (node.norm() < MIN_SIN_INCLINATION) {
        node = Eigen::Vector3d::UnitX();
    }

    const Eigen::Vector3d eccVec = 1.0 / mu * (v.cross(h) - mu * r / r.norm());  // toward periapsis, length ecc
    const double eccNorm = eccVec.norm();

    // the energy is 0 only for a parabola, but ecc is also close to 1 if the orbit is almost a straight line
    const bool isParabola = std::abs(2.0 - rNorm * v.squaredNorm() / mu) < PARABOLA_TOLERANCE;
    const double ecc = isParabola ? 1.0 : eccNorm;

    // circular orbit: there is no periapsis, so use the node. Then argPeriapsis = 0 and trueAnomaly starts there.
    const bool isCircular = ecc < MIN_ECCENTRICITY;
    const Eigen::Vector3d vecPeriapsis = isCircular ? node : eccVec;

    // orientation
    const double inc = std::atan2(std::hypot(h[0], h[1]), h[2]);  // already 0 to pi
    const double argPeriapsis =
        isCircular ? 0.0 : wrapTo2Pi(std::atan2(eccVec.dot(h.cross(node)) / hNorm, eccVec.dot(node)));
    const double raan = wrapTo2Pi(std::atan2(node[1], node[0]));

    // position along the orbit
    const double trueAnomaly = wrapTo2Pi(std::atan2(r.dot(h.cross(vecPeriapsis)) / hNorm, r.dot(vecPeriapsis)));

    return OE::fromP(p, ecc, inc, argPeriapsis, raan, trueAnomaly, mu);
}

}  // namespace orbit
