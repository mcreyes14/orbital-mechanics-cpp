#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <numbers>
#include <string>

#include <Eigen/Dense>

#include "orbit/constants.h"
#include "orbit/elements.h"
#include "orbit/propagator.h"

using namespace orbit;
int failures = 0;
const double tEnd = 86400.0;
const double mu = earthTSB.mu;
const double Re = earthTSB.Re;
const double J2 = earthTSB.J2;

void check(const std::string& name, double err, double tol ){
    if (std::abs(err) <= tol){
        std::cout << name << ": PASS, with err: " << err << std::endl;
    } else {
        std::cout << name << ": FAIL, with err: " << err << std::endl;
        failures += 1;
    }
}

double angleDiff(double a, double b){
    return std::abs(std::remainder(a-b,2*std::numbers::pi));
}

OE testOrbit(){
    const double a = 7000;
    const double ecc = 0.01;
    const double inc = deg2rad(50);
    const double argPeriapsis = deg2rad(30);
    const double raan= deg2rad(40);
    const double trueAnomaly = deg2rad(50);

    OE oe = {a, ecc, inc, argPeriapsis, raan, trueAnomaly, mu};  
    return oe; 
}

OE testOrbit2(){
    const double a = 7000;
    const double ecc = 0.01;
    const double inc = deg2rad(50);
    const double argPeriapsis = deg2rad(200);
    const double raan = deg2rad(300);
    const double trueAnomaly = deg2rad(250);

    OE oe = {a, ecc, inc, argPeriapsis, raan, trueAnomaly, mu};  
    return oe; 
}

State testState(){
    OE oe = testOrbit();
    
    const Eigen::Vector3d r0 = oe.r_ECI();
    const Eigen::Vector3d v0 = oe.v_ECI();

    State s0;
    s0 << r0, v0;
    return s0;
}

void testTwoBody(){
    const OE oe = testOrbit();
    State s0 = testState();


    const State sEnd = propagateRKF78(s0,mu,Re,0.0,tEnd);
    
    const OE oeEnd = oe.propagateKepler(tEnd);

    const Eigen::Vector3d rNum = sEnd.head<3>();
    const Eigen::Vector3d rKep = oeEnd.r_ECI();

    const Eigen::Vector3d vNum = sEnd.tail<3>();
    const Eigen::Vector3d vKep = oeEnd.v_ECI();
    
    // Check results
    const double error_r = (rNum-rKep).norm();
    const double error_v = (vNum-vKep).norm();
    // measured 2.4e-6 km and 2.7e-9 km/s over 1 day (~15 orbits) with integrator tol 1e-12; tol is about 10x the measured value.
    const double tol_r = 2.5e-5;
    const double tol_v = 2.7e-8;

    check("r error", error_r, tol_r);
    check("v error", error_v, tol_v);

}

double energyJ2(const State& s){
    double r = s.head<3>().norm();
    double v = s.tail<3>().norm();
    double z = s(2);

    double E = v*v/2.0 - mu/r + mu*J2*Re*Re/(2.0*r*r*r) * (3.0*z*z/(r*r) - 1.0);


    return E;
}

void testHz(){

    State s0 = testState();

    const Eigen::Vector3d h0 = s0.head<3>().cross(s0.tail<3>());

    const State sEnd = propagateRKF78(s0, mu, Re, J2,tEnd);
    
    const Eigen::Vector3d rNum = sEnd.head<3>();
    const Eigen::Vector3d vNum = sEnd.tail<3>();

    const Eigen::Vector3d h1 = rNum.cross(vNum);

    const double rel_error_h = std::abs(h1.z()-h0.z())/std::abs(h0.z());
    // Check results
    // measured 1.9e-12 over 1 day (~15 orbits) with integrator tol 1e-12; tol is about 10x the measured value.
    const double tol_h = 1.9e-11;

    check("J2, h error", rel_error_h, tol_h);

}

void testEnergy(){

    State s0 = testState();

    const double E0 = energyJ2(s0);

    const State sEnd = propagateRKF78(s0, mu, Re, J2,tEnd);
    
    const double Eend = energyJ2(sEnd);

    const double rel_error_energy = std::abs(Eend-E0)/std::abs(E0);
    // Check results
    // measured 3.82928e-12 over 1 day (~15 orbits) with integrator tol 1e-12; tol is about 10x the measured value.
    const double tol_E = 3.8e-11;

    check("J2, energy error", rel_error_energy, tol_E);

}

// Rounding error expected in the round trip. The factor of 100 is a margin for the chain of operations and for
// differences between compilers.
const double roundOffTol = 100.0 * std::numeric_limits<double>::epsilon();  // [-] or [rad], about 2.2e-14

void checkRoundTrip(const std::string& name, const OE& oe){
    const OE back = state2OE(oe.r_ECI(),oe.v_ECI(), mu);

    // ecc, argPeriapsis and trueAnomaly are found from vector components of size ecc, calculated by subtracting terms
    // of size 1. The rounding error is about epsilon, so relative to ecc it grows by 1 / ecc.
    const double smallEccTol = roundOffTol / oe.ecc;  // [-] or [rad], about 2.2e-12 for ecc = 0.01

    check(name + " a", std::abs(back.a - oe.a)/oe.a, roundOffTol);
    check(name + " e", std::abs(back.ecc - oe.ecc)/oe.ecc, smallEccTol);
    check(name + " i", angleDiff(back.inc,oe.inc), roundOffTol);
    check(name + " arg", angleDiff(back.argPeriapsis,oe.argPeriapsis), smallEccTol);
    check(name + " raan", angleDiff(back.raan,oe.raan), roundOffTol);
    check(name + " true anom", angleDiff(back.trueAnomaly,oe.trueAnomaly), smallEccTol);
}

void testRoundTrip(){
    checkRoundTrip("orbit 1", testOrbit());
    checkRoundTrip("orbit 2", testOrbit2());
}

void testPath(){
    const double dt = 60.0;
    const Trajectory path = propagateRKF78Path(testState(), mu, Re, 0, tEnd,dt);
    check("path points", path.t.size() - 1441.0, 0.0);

    const OE oe = testOrbit();
    double maxErr = 0.0;
    double maxTimeErr = 0.0;
    for (std::size_t i = 0; i < path.t.size(); i++){
        const double tExpected = i * dt;  // [s] the first point is at t = 0
        maxTimeErr = std::max(maxTimeErr, std::abs(path.t[i] - tExpected));

        const Eigen::Vector3d rKep = oe.propagateKepler(path.t[i]).r_ECI();
        const double err = (path.s[i].head<3>() - rKep).norm();
        if (!std::isfinite(err)) {
            maxErr = err;  // keep the NaN or infinity, so check() fails
            break;
        }
        maxErr = std::max(maxErr, err);
    }
    // 1e-9 s at about 7.5 km/s is 7.5e-9 km, far below the position tolerance of 4e-7 km
    check("max time error", maxTimeErr, 1e-9);

    // measured 4.0e-8 km, the largest over 1441 points; tol is about 10x that
    check("max position error",maxErr,4e-7);
}

int main(){

    testTwoBody();
    testHz();
    testEnergy();
    testRoundTrip();
    testPath();
    
    return failures > 0 ? 1 : 0;
}


