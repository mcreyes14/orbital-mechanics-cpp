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
    return 0;
}
