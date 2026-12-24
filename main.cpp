#include <iostream>
#include <Eigen/Dense>
#include "func.h"

using namespace std;
using namespace Eigen;


int main(){
    double mu = 1;
    double a=2;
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
    
    return 0;
}
