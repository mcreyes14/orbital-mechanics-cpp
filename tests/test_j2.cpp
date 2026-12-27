#include <cmath>
#include <iostream>
#include <string>
#include "orbit/elements.h"
#include "orbit/propagator.h"
#include "orbit/constants.h"

using namespace std;
using namespace orbit;
int failures = 0;
const double tEnd = 86400.0;
const double mu = earth::mu;
const double Re = earth::Re;
const double J2 = earth::J2;

void check(const string& name, double err, double tol ){
    if (abs(err) <= tol){
        cout << name << ": PASS, with err: " << err << endl;
    } else {
        cout << name << ": FAIL, with err: " << err << endl;
        failures += 1;
    }
}

OE testOrbit(){
    const double a = 7000;
    const double ecc = 0.01;
    const double inc = deg2rad(50);
    const double arg_per = deg2rad(30);
    const double lonAN = deg2rad(40);
    const double trueAnom = deg2rad(50);

    OE oe = {a, ecc, inc, arg_per, lonAN, trueAnom, mu};  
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

    double E = v*v/2 - mu/r + mu*J2*Re*Re/(2*r*r*r) * (3*z*z/(r*r) - 1);


    return E;
}

void testHz(){

    State s0 = testState();

    const Eigen::Vector3d h0 = s0.head<3>().cross(s0.tail<3>());

    const State sEnd = propagateRKF78(s0, mu, Re, J2,tEnd);
    
    const Eigen::Vector3d rNum = sEnd.head<3>();
    const Eigen::Vector3d vNum = sEnd.tail<3>();

    const Eigen::Vector3d h1 = rNum.cross(vNum);

    const double rel_error_h = abs(h1.z()-h0.z())/abs(h0.z());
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

    const double rel_error_energy = abs(Eend-E0)/abs(E0);
    // Check results
    // measured 3.82928e-12 over 1 day (~15 orbits) with integrator tol 1e-12; tol is about 10x the measured value.
    const double tol_E = 3.8e-11;

    check("J2, energy error", rel_error_energy, tol_E);

}

int main(){

    testTwoBody();
    testHz();
    testEnergy();
    
    return failures > 0 ? 1 : 0;
}


