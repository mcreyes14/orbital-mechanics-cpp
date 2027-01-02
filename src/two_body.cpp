#include "orbit/two_body.h"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include <Eigen/Dense>

namespace orbit {

static constexpr double KEPLER_TOLERANCE = 1e-12;       // [rad] stop when the Newton correction to E or H is smaller
static constexpr double HYPERBOLIC_GUESS_MARGIN = 2.0;  // [rad] H is at most this far above asinh(|M| / ecc)
static constexpr int KEPLER_MAX_ITERATIONS = 1000;      // [-] give up after this many Newton steps
static constexpr double HIGH_ECCENTRICITY = 0.8;        // [-] above this, Newton starts from E = pi instead of E = M
static constexpr double STUMPFF_SERIES_LIMIT = 1.0;     // [-] for smaller |z|, the formulas lose precision
static constexpr int STUMPFF_SERIES_TERMS = 9;          // [-] full double precision for the series up to |z| = 1
static constexpr double UNIVERSAL_TOLERANCE = 1e-12;    // [-] stop when the correction divided by X is smaller
static constexpr double MIN_P_OVER_R = 1e-10;           // [-] if p / r0 is smaller, the orbit is almost a straight line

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

double solveKeplerHyperbolic(double M, double ecc) {
    if (!std::isfinite(M)) {
        throw std::invalid_argument("solveKeplerHyperbolic: M must be finite");
    }
    if (!std::isfinite(ecc) || ecc <= 1.0) {
        throw std::invalid_argument("solveKeplerHyperbolic: ecc must be finite and greater than 1");
    }

    // H has the sign of M, so solve for |M| and put the sign back at the end
    const double absM = std::abs(M);

    // The solution is always between asinh(|M| / ecc) and that value + 2. Starting from the upper limit, every Newton
    // step goes down toward the solution and never passes it, because the curve bends upward for H > 0.
    double H = std::asinh(absM / ecc) + HYPERBOLIC_GUESS_MARGIN;
    for (int i = 0; i < KEPLER_MAX_ITERATIONS; i++) {
        const double del = (-absM - H + ecc * std::sinh(H)) / (ecc * std::cosh(H) - 1.0);
        H -= del;
        // no abs: del is positive until only rounding error is left, so a negative del also means it converged
        if (del < KEPLER_TOLERANCE) {
            return std::copysign(H, M);
        }
    }
    throw std::runtime_error("solveKeplerHyperbolic: did not converge");
}

double solveKeplerParabolic(double M) {
    if (!std::isfinite(M)) {
        throw std::invalid_argument("solveKeplerParabolic: M must be finite");
    }

    // Exact solution of Barker's equation, accurate for both signs of M
    return 2.0 * std::sinh(std::asinh(3.0 * M) / 3.0);
}

double stumpffC(double z) {
    if (!std::isfinite(z)) {
        throw std::invalid_argument("stumpffC: z must be finite");
    }

    // Near z = 0 the formulas below lose precision, and at z = 0 they are 0 / 0
    if (std::abs(z) < STUMPFF_SERIES_LIMIT) {
        double term = 1.0 / 2.0;
        double sum = term;
        for (int k = 1; k < STUMPFF_SERIES_TERMS; k++) {
            term *= -z / ((2.0 * k + 1.0) * (2.0 * k + 2.0));
            sum += term;
        }
        return sum;
    }

    if (z > 0.0) {
        return (1.0 - std::cos(std::sqrt(z))) / z;
    }
    return (std::cosh(std::sqrt(-z)) - 1.0) / -z;
}

double stumpffS(double z) {
    if (!std::isfinite(z)) {
        throw std::invalid_argument("stumpffS: z must be finite");
    }

    // Near z = 0 the formulas below lose precision, and at z = 0 they are 0 / 0
    if (std::abs(z) < STUMPFF_SERIES_LIMIT) {
        double term = 1.0 / 6.0;
        double sum = term;
        for (int k = 1; k < STUMPFF_SERIES_TERMS; k++) {
            term *= -z / ((2.0 * k + 2.0) * (2.0 * k + 3.0));
            sum += term;
        }
        return sum;
    }

    if (z > 0.0) {
        return (std::sqrt(z) - std::sin(std::sqrt(z))) / std::pow(std::sqrt(z), 3.0);
    }
    return (std::sinh(std::sqrt(-z)) - std::sqrt(-z)) / std::pow(std::sqrt(-z), 3.0);
}

double solveKeplerUniversal(double dt, double r0, double vr0, double alpha, double mu) {
    if (!std::isfinite(dt) || !std::isfinite(vr0) || !std::isfinite(alpha)) {
        throw std::invalid_argument("solveKeplerUniversal: dt, vr0 and alpha must be finite");
    }
    if (!std::isfinite(r0) || r0 <= 0.0 || !std::isfinite(mu) || mu <= 0.0) {
        throw std::invalid_argument("solveKeplerUniversal: r0 and mu must be positive and finite");
    }

    // Semi-latus rectum from the energy, v^2 = mu * (2 / r0 - alpha), and h^2 = r0^2 * (v^2 - vr0^2)
    const double p = r0 * (2.0 - alpha * r0) - r0 * r0 * vr0 * vr0 / mu;
    if (p < MIN_P_OVER_R * r0) {
        throw std::invalid_argument("solveKeplerUniversal: no orbit has these r0, vr0 and alpha");
    }
    const double ecc = std::sqrt(std::max(0.0, 1.0 - p * alpha));
    const double rPeriapsis = p / (1.0 + ecc);

    // X has the sign of dt. Going backward is the same as going forward with the opposite radial velocity.
    const double target = std::sqrt(mu) * std::abs(dt);
    const double sigma = std::copysign(1.0, dt) * r0 * vr0 / std::sqrt(mu);

    // dX/dt = sqrt(mu) / r, and r is never smaller than at periapsis, so X can't be above this upper limit
    double lower = 0.0;
    double upper = target / rPeriapsis;
    double X = target / r0;
    double step = upper;
    for (int i = 0; i < KEPLER_MAX_ITERATIONS; i++) {
        const double z = alpha * X * X;
        const double C = stumpffC(z);
        const double S = stumpffS(z);
        const double f = sigma * X * X * C + (1.0 - alpha * r0) * X * X * X * S + r0 * X - target;
        const double r = sigma * X * (1.0 - z * S) + (1.0 - alpha * r0) * X * X * C + r0;  // df/dX

        // f always increases with X, so its sign says on which side the solution is. It overflows if X is far too high.
        if (!std::isfinite(f) || f > 0.0) {
            upper = X;
        } else {
            lower = X;
        }

        // Newton step, or bisection if it leaves the limits or is not at least 2 times smaller than the last step
        double next = X - f / r;
        if (!(next >= lower && next <= upper) || std::abs(next - X) > 0.5 * std::abs(step)) {
            next = lower + 0.5 * (upper - lower);
        }
        step = next - X;
        X = next;
        if (std::abs(step) <= UNIVERSAL_TOLERANCE * X) {
            return std::copysign(X, dt);
        }
    }
    throw std::runtime_error("solveKeplerUniversal: did not converge");
}

// Hyperbola: M = ecc * sinh(H) - H, and M grows by n * t. M is never wrapped, because the orbit doesn't repeat.
static OE propagateHyperbolic(const OE& oe, double t) {
    // tan(trueAnomaly / 2) = anomalyRatio * tanh(H / 2)
    const double anomalyRatio = std::sqrt((oe.ecc + 1.0) / (oe.ecc - 1.0));
    const double H0 = 2.0 * std::atanh(std::tan(oe.trueAnomaly / 2.0) / anomalyRatio);
    const double M0 = oe.ecc * std::sinh(H0) - H0;

    const double absA = -oe.a;                                 // [km] a is negative for a hyperbola
    const double n = std::sqrt(oe.mu / (absA * absA * absA));  // [rad/s] hyperbolic mean motion
    const double M = M0 + n * t;

    const double H = solveKeplerHyperbolic(M, oe.ecc);
    const double nu = 2.0 * std::atan(anomalyRatio * std::tanh(H / 2.0));

    return OE(oe.a, oe.ecc, oe.inc, oe.argPeriapsis, oe.raan, nu, oe.mu);
}

// Parabola: M = B / 2 + B^3 / 6 with B = tan(trueAnomaly / 2), and M grows by n * t. M is never wrapped.
static OE propagateParabolic(const OE& oe, double t) {
    const double B0 = std::tan(oe.trueAnomaly / 2.0);
    const double M0 = B0 / 2.0 + B0 * B0 * B0 / 6.0;

    const double p = oe.p;                            // [km] semi-latus rectum
    const double n = std::sqrt(oe.mu / (p * p * p));  // [rad/s] parabolic mean motion
    const double M = M0 + n * t;

    const double B = solveKeplerParabolic(M);
    const double nu = 2.0 * std::atan(B);

    return OE::fromP(oe.p, oe.ecc, oe.inc, oe.argPeriapsis, oe.raan, nu, oe.mu);
}

OE propagateKepler(const OE& oe, double t) {
    if (oe.ecc > 1.0) {
        return propagateHyperbolic(oe, t);
    }

    if (oe.ecc == 1.0) {
        return propagateParabolic(oe, t);
    }

    const double E0 = oe.eAnom();
    const double M0 = E0 - oe.ecc * std::sin(E0);
    const double M = M0 + oe.meanMotion() * t;
    const double E = solveKepler(wrapTo2Pi(M), oe.ecc);
    const double nu = 2.0 * std::atan(std::sqrt((1.0 + oe.ecc) / (1.0 - oe.ecc)) * std::tan(E / 2.0));

    return OE(oe.a, oe.ecc, oe.inc, oe.argPeriapsis, oe.raan, nu, oe.mu);
}

State propagateFG(const State& s0, double mu, double t) {
    const Eigen::Vector3d r0 = s0.head<3>();
    const Eigen::Vector3d v0 = s0.tail<3>();

    // Kepler's equation gives the change in true anomaly. Not wrapped, because only its sine and cosine are used.
    const OE oe0 = state2OE(r0, v0, mu);
    const double deltaNu = propagateKepler(oe0, t).trueAnomaly - oe0.trueAnomaly;  // [rad]
    const double sinDelta = std::sin(deltaNu);
    const double cosDelta = std::cos(deltaNu);

    const double p = oe0.p;              // [km] semi-latus rectum
    const double h = std::sqrt(mu * p);  // [km^2/s] specific angular momentum
    const double r0Norm = r0.norm();     // [km] initial distance
    const double rDotV0 = r0.dot(v0);    // [km^2/s] negative if approaching the body

    // Distance after t: r = p / (1 + ecc * cos(trueAnomaly)), written with the initial state and deltaNu
    const double rNorm = p / (1.0 + (p / r0Norm - 1.0) * cosDelta - h * rDotV0 / (mu * r0Norm) * sinDelta);  // [km]

    const double f = 1.0 - rNorm / p * (1.0 - cosDelta);                            // [-]
    const double g = rNorm * r0Norm / h * sinDelta;                                 // [s]
    const double fdot = (rDotV0 * (1.0 - cosDelta) - h * sinDelta) / (p * r0Norm);  // [1/s]
    const double gdot = 1.0 - r0Norm / p * (1.0 - cosDelta);                        // [-]

    State s;
    s << f * r0 + g * v0, fdot * r0 + gdot * v0;
    return s;
}

State propagateUniversal(const State& s0, double mu, double t) {
    const Eigen::Vector3d r0 = s0.head<3>();
    const Eigen::Vector3d v0 = s0.tail<3>();

    const double r0Norm = r0.norm();         // [km] initial distance
    const double vr0 = r0.dot(v0) / r0Norm;  // [km/s] radial velocity, negative if approaching the body
    const double alpha = 2.0 / r0Norm - v0.squaredNorm() / mu;  // [1/km] reciprocal of the semi-major axis

    const double X = solveKeplerUniversal(t, r0Norm, vr0, alpha, mu);  // [km^0.5]

    const double z = alpha * X * X;  // [-]
    const double C = stumpffC(z);    // [-] Stumpff function C(z)
    const double S = stumpffS(z);    // [-] Stumpff function S(z)

    const double f = 1.0 - X * X / r0Norm * C;           // [-]
    const double g = t - X * X * X / std::sqrt(mu) * S;  // [s]

    const Eigen::Vector3d r = f * r0 + g * v0;  // [km] position after t
    const double rNorm = r.norm();              // [km] distance after t

    const double gdot = 1.0 - X * X / rNorm * C;                               // [-]
    const double fdot = std::sqrt(mu) / (rNorm * r0Norm) * X * (z * S - 1.0);  // [1/s]

    State s;
    s << r, fdot * r0 + gdot * v0;
    return s;
}

}  // namespace orbit
