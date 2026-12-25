// Header file for constant values
// units: {km,s,kg}
#pragma once

namespace orbit {
namespace earth {
    inline constexpr double mu = 398600.4418; // gravitational parameter {km^3/s^2}
    inline constexpr double Re = 6378.137; // Radius {km}
    inline constexpr double J2 = 1.08263e-3; // J2 zonal harmonic {dimensionless}

} // namespace earth
} // namespace orbit

