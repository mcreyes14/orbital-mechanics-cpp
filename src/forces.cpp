#include "orbit/forces.h"

#include <cmath>

namespace orbit {

static constexpr double METERS_PER_KM = 1000.0;

Eigen::Vector3d accelTwoBody(const Eigen::Vector3d& r, double mu) {
    const double rNorm = r.norm();
    return -mu * r / (rNorm * rNorm * rNorm);
}

Eigen::Vector3d accelJ2(const Eigen::Vector3d& r, double mu, double Re, double J2) {
    const double x = r(0);
    const double y = r(1);
    const double z = r(2);

    const double rNorm = r.norm();
    const double k = 1.5 * J2 * mu * Re * Re / std::pow(rNorm, 5);  // [1/s^2] common J2 factor
    const double zRatioSq = (z * z) / (rNorm * rNorm);              // [-] (z / |r|)^2

    const double ax = k * x * (5.0 * zRatioSq - 1.0);
    const double ay = k * y * (5.0 * zRatioSq - 1.0);
    const double az = k * z * (5.0 * zRatioSq - 3.0);

    return Eigen::Vector3d(ax, ay, az);
}

Eigen::Vector3d accelDrag(const Eigen::Vector3d& r,
                          const Eigen::Vector3d& v,
                          const DragProperties& drag,
                          const ExponentialAtmosphere& atmosphere,
                          double omega) {
    // Velocity relative to the rotating atmosphere [km/s]
    const Eigen::Vector3d omegaVec(0.0, 0.0, omega);
    const Eigen::Vector3d vRel = v - omegaVec.cross(r);

    // Density at the current radius [kg/m^3]
    const double density =
        atmosphere.refDensity * std::exp(-(r.norm() - atmosphere.refRadius) / atmosphere.scaleHeight);

    // Cd * A / m [m^2/kg]
    const double areaToMass = drag.dragCoeff * drag.projectedArea / drag.mass;

    // areaToMass * density is in 1/m, so METERS_PER_KM converts it to 1/km
    return -0.5 * areaToMass * density * METERS_PER_KM * vRel.norm() * vRel;
}

Eigen::Matrix3d gradTwoBody(const Eigen::Vector3d& r, double mu) {
    const double rNorm = r.norm();

    return mu * (3.0 * r * r.transpose() / std::pow(rNorm, 5) - Eigen::Matrix3d::Identity() / (rNorm * rNorm * rNorm));
}

}  // namespace orbit
