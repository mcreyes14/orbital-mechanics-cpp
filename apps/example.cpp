#include <iostream>
#include <Eigen/Dense>
#include "orbit/elements.h"
#include "orbit/propagator.h"
#include "orbit/constants.h"

using namespace orbit;
using namespace std;
using namespace Eigen;


int main(){
    double mu = 1.0;
    double Re = 0.0;
    double J2 = 0.0;
    double a=2.0;
    double ecc=0.8;
    double inc= deg2rad(60);
    double arg_per = deg2rad(-90);
    double lonAN = deg2rad(45);
    double trueAnom = deg2rad(90);

    OE oe = {a,ecc,inc,arg_per,lonAN,trueAnom,mu};

    // period
    double T = oe.period();
    cout << "Period: " << T << endl;
    double energy = oe.orbitEnergy();
    cout << "energy: " << energy << endl;
    double mM = oe.meanMotion();
    cout << "mean Motion: " << mM << endl;

    Vector3d reci=oe.r_ECI();
    cout << "position " << reci.norm() << endl;
    Vector3d veci=oe.v_ECI();
    cout << "velocity " << veci.norm() << endl;
    cout << "h: " << oe.angMom() << endl;

    // testing propagation with Kepler's Problem
    OE later = oe.propagateKepler(T);
    cout << "error after 1 period: " << (later.r_ECI() - reci).norm() << endl;

    OE half = oe.propagateKepler(T/2);
    OE back = half.propagateKepler(-T/2);
    cout << "error there and back: " << (back.r_ECI() - reci).norm() << endl;

    // RKF7(8) Setup
    State s0;
    s0 << reci,veci;
    const double tEnd=0.4*T;

    const State sEnd = propagateRKF78(s0,mu,Re,J2,tEnd);
    
    const Vector3d rNum = sEnd.head<3>();
    const Vector3d rKep = oe.propagateKepler(tEnd).r_ECI();
    
    // Check results
    cout << "RKF78 vs Kepler: " << (rNum-rKep).norm() << endl;


    return 0;
}
