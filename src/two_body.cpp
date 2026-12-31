#include "orbit/two_body.h"

#include <cmath>
#include <numbers>
#include <stdexcept>

namespace orbit {

static constexpr double KEPLER_TOLERANCE = 1e-12;   // [rad] stop when the Newton correction to E is smaller
static constexpr int KEPLER_MAX_ITERATIONS = 1000;  // [-] give up after this many Newton steps
static constexpr double HIGH_ECCENTRICITY = 0.8;    // [-] above this, Newton starts from E = pi instead of E = M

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

OE propagateKepler(const OE& oe, double t) {
    const double E0 = oe.eAnom();
    const double M0 = E0 - oe.ecc * std::sin(E0);
    const double M = M0 + oe.meanMotion() * t;
    const double E = solveKepler(wrapTo2Pi(M), oe.ecc);
    const double nu = 2.0 * std::atan(std::sqrt((1.0 + oe.ecc) / (1.0 - oe.ecc)) * std::tan(E / 2.0));

    return OE(oe.a, oe.ecc, oe.inc, oe.argPeriapsis, oe.raan, nu, oe.mu);
}

}  // namespace orbit
