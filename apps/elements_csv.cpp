#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include "orbit/constants.h"
#include "orbit/elements.h"
#include "orbit/propagator.h"

using namespace orbit;

int main(){
    const GravityModel& earth = earthEGM96; // mu, Re and J2 from one model

    const double a = 7000;
    const double ecc = 0.01;
    const double inc = deg2rad(50);
    const double arg_per = deg2rad(30);
    const double lonAN = deg2rad(40);
    const double trueAnom = deg2rad(50);

    OE oe = {a, ecc, inc, arg_per, lonAN, trueAnom, earth.mu};
    
    const Eigen::Vector3d reci = oe.r_ECI();
    const Eigen::Vector3d veci = oe.v_ECI();
    State s0;
    s0 << reci,veci;

    Trajectory path = propagateRKF78Path(s0, earth.mu, earth.Re, earth.J2, 86400.0, 60.0);

    const std::string fileName = "build/elements.csv";
    std::ofstream file(fileName);
    if (!file){
        std::cerr << "could not open " << fileName << std::endl;
        return 1;
    }
    file << std::setprecision(17);
    file << "t_s,a_km,ecc,inc_rad,arg_per_rad,lonAN_rad,trueAnom_rad\n";

    for (size_t i=0; i < path.t.size(); i++){
        const Eigen::Vector3d rPath = path.s[i].head<3>();
        const Eigen::Vector3d vPath = path.s[i].tail<3>();
        const OE oePath = state2OE(rPath, vPath, earth.mu);
        file << path.t[i] << "," << oePath.a << "," << oePath.ecc << "," << oePath.inc << ","
        << oePath.argPeriapsis << "," << oePath.raan << "," << oePath.trueAnomaly << "\n";
    }

    file.close(); // writes any data still in memory, so check for errors after it
    if (!file) {
        std::cerr << "could not write " << fileName << "\n";
        return 1;
    }

    std::cout << "wrote " << path.t.size() << " rows to build/elements.csv" << std::endl;

}