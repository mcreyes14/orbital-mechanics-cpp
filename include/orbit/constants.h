// Header file for constant values
// units: {km,s}
#pragma once

namespace orbit {
    /** Gravity model: mu, Re and J2 come from one source and must be used together. */
    struct GravityModel{
        double mu; ///< gravitational parameter {km^3/s^2}
        double Re; ///< gravity reference radius {km}
        double J2; ///< unnormalized zonal harmonic {-}
    };

    /// source: Tapley, Statistical Orbit Determination
    inline constexpr GravityModel earthTSB{.mu = 398600.4, .Re = 6378.145, .J2 = 1.08248e-3};

    /// source: EGM96, tide-free, C20 at epoch 2000 (IERS Conventions 2003, ch. 6)
    inline constexpr GravityModel earthEGM96{.mu = 398600.4415, .Re = 6378.1363, .J2 = 1.0826263e-3};

} // namespace orbit

