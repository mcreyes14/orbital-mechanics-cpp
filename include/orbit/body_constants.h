// Body constants read from SPICE kernels. Units: km, s
#pragma once

#include <string>

namespace orbit {

    /**
     * @brief Loads a SPICE kernel. Call once per file, before obtaining constants.
     * @param path kernel file, e.g. "data/kernels/gm_de440.tpc"
     * @throws std::runtime_error if the file can't be loaded
     */
    void loadKernel(const std::string& path);

    /**
     * @brief Gravitational parameter (GM) of a body, from the loaded kernels.
     * @param body SPICE body name or ID, e.g. "EARTH", "moon", or "399"
     * @return GM {km^3/s^2}
     * @throws std::runtime_error if the body is unknown or its GM isn't loaded
     */
    double bodyGM(const std::string& body);

} // namespace orbit
