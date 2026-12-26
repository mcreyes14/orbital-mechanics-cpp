#include <cmath>
#include <iostream>
#include <string>
#include "orbit/elements.h"
#include "orbit/propagator.h"
#include "orbit/constants.h"

using namespace std;
using namespace orbit;
int failures = 0;

void check(const string& name, double err, double tol ){
    if (abs(err) <= tol){
        cout << name << ": PASS, with err: " << err << endl;
    } else {
        cout << name << ": FAIL, with err: " << err << endl;
        failures += 1;
    }
}

void testTwoBody(){
    const double a = 7000;
    const double ecc = 0.01;
    const double inc = deg2rad(50);
    const double arg_per = deg2rad(30);
    const double lonAN = deg2rad(40);
    const double trueAnom = deg2rad(50);

    const double mu = earth::mu;

    OE oe = {a, ecc, inc, arg_per, lonAN, trueAnom, mu};
    const Eigen::Vector3d r0 = oe.r_ECI();
    const Eigen::Vector3d v0 = oe.v_ECI();

    State s0;
    s0 << r0, v0;

    const double tEnd = 86400.0;

    const State sEnd = propagateRKF78(s0,mu,earth::Re,0.0,tEnd);
    
    const Eigen::Vector3d rNum = sEnd.head<3>();
    const Eigen::Vector3d rKep = oe.propagateKepler(tEnd).r_ECI();

    const Eigen::Vector3d vNum = sEnd.tail<3>();
    const Eigen::Vector3d vKep = oe.propagateKepler(tEnd).v_ECI();
    
    // Check results
    const double error_r = (rNum-rKep).norm();
    const double error_v = (vNum-vKep).norm();
    const double tol_r = 2.5e-5;
    const double tol_v = 2.7e-8;

    check("r error", error_r, tol_r);
    check("v error", error_v, tol_v);


}

int main(){

    testTwoBody();
    
    return failures > 0 ? 1 : 0;
}


