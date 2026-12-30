// Propagates an orbit for one day with two-body gravity and J2, and writes its orbital elements to a CSV file.
// Run it from the project root (./build/elements_csv), because it writes to build/elements.csv.
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

#include <Eigen/Dense>

#include "orbit/constants.h"
#include "orbit/elements.h"
#include "orbit/propagator.h"

using namespace orbit;

int main() {
    const GravityModel& earth = earthEGM96;  // mu, Re and J2 from one model

    // Starting orbit
    const double a = 7000.0;  // [km]
    const double ecc = 0.01;  // [-]
    const double inc = deg2rad(50.0);
    const double argPeriapsis = deg2rad(30.0);
    const double raan = deg2rad(40.0);
    const double trueAnomaly = deg2rad(50.0);
    const OE oe(a, ecc, inc, argPeriapsis, raan, trueAnomaly, earth.mu);

    State s0;  // [km, km/s] position then velocity, in ECI
    s0 << oe.r_ECI(), oe.v_ECI();

    // Propagate with two-body gravity and J2
    const double tEnd = 86400.0;  // [s] one day
    const double dt = 60.0;       // [s] time between rows
    const Trajectory path = propagateRKF78Path(s0, earth.mu, earth.Re, earth.J2, tEnd, dt);

    const std::string fileName = "build/elements.csv";
    std::ofstream file(fileName);
    if (!file) {
        std::cerr << "could not open " << fileName << std::endl;
        return 1;
    }
    file << std::setprecision(17);
    file << "t_s,a_km,ecc,inc_rad,arg_per_rad,lonAN_rad,trueAnom_rad\n";

    for (std::size_t i = 0; i < path.t.size(); i++) {
        const Eigen::Vector3d rPath = path.s[i].head<3>();
        const Eigen::Vector3d vPath = path.s[i].tail<3>();
        const OE oePath = state2OE(rPath, vPath, earth.mu);
        file << path.t[i] << "," << oePath.a << "," << oePath.ecc << "," << oePath.inc << "," << oePath.argPeriapsis
             << "," << oePath.raan << "," << oePath.trueAnomaly << "\n";
    }

    file.close();  // writes any data still in memory, so check for errors after it
    if (!file) {
        std::cerr << "could not write " << fileName << "\n";
        return 1;
    }

    std::cout << "wrote " << path.t.size() << " rows to " << fileName << std::endl;
}
