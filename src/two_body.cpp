#include "orbit/two_body.h"

#include <cmath>
#include <numbers>
#include <stdexcept>

namespace orbit {

static constexpr double KEPLER_TOLERANCE = 1e-12;       // [rad] stop when the Newton correction to E or H is smaller
static constexpr double HYPERBOLIC_GUESS_MARGIN = 2.0;  // [rad] H is at most this far above asinh(|M| / ecc)
static constexpr int KEPLER_MAX_ITERATIONS = 1000;      // [-] give up after this many Newton steps
static constexpr double HIGH_ECCENTRICITY = 0.8;        // [-] above this, Newton starts from E = pi instead of E = M
static constexpr double STUMPFF_SERIES_LIMIT = 1.0;     // [-] for smaller |z|, the formulas lose precision
static constexpr int STUMPFF_SERIES_TERMS = 9;          // [-] full double precision for the series up to |z| = 1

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

OE propagateKepler(const OE& oe, double t) {
    const double E0 = oe.eAnom();
    const double M0 = E0 - oe.ecc * std::sin(E0);
    const double M = M0 + oe.meanMotion() * t;
    const double E = solveKepler(wrapTo2Pi(M), oe.ecc);
    const double nu = 2.0 * std::atan(std::sqrt((1.0 + oe.ecc) / (1.0 - oe.ecc)) * std::tan(E / 2.0));

    return OE(oe.a, oe.ecc, oe.inc, oe.argPeriapsis, oe.raan, nu, oe.mu);
}

}  // namespace orbit
