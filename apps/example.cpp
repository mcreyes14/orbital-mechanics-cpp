// Example of the library: propagates an orbit for one day with two-body gravity and J2, and prints how much its
// ascending node moved. The README shows this same program, so change both together.
#include <iostream>

#include <Eigen/Dense>

#include "orbit/constants.h"
#include "orbit/elements.h"
#include "orbit/propagator.h"

using namespace orbit;

int main() {
    const GravityModel& earth = earthEGM96;  // mu, Re and J2 from one model

    // a [km], ecc, inc, argPeriapsis, raan, trueAnomaly, mu [km^3/s^2]. Angles in radians.
    const OE oe(7000.0, 0.01, deg2rad(50.0), deg2rad(30.0), deg2rad(40.0), deg2rad(50.0), earth.mu);

    State s0;  // [km, km/s] position then velocity, in ECI
    s0 << oe.r_ECI(), oe.v_ECI();

    // Propagate with two-body gravity and J2
    const double tEnd = 86400.0;  // [s] one day
    const State sEnd = propagateRKF78(s0, earth.mu, earth.Re, earth.J2, tEnd);

    // Back to orbital elements
    const OE oeEnd = state2OE(sEnd.head<3>(), sEnd.tail<3>(), earth.mu);
    std::cout << "RAAN change: " << oeEnd.raan - oe.raan << " rad\n";
}
