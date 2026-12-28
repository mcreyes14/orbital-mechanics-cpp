#include <iostream>
#include <Eigen/Dense>
#include "orbit/elements.h"
#include "orbit/propagator.h"
#include "orbit/constants.h"

using namespace orbit;
using namespace std;
using namespace Eigen;


int main(){

    // RKF7(8) Setup
    const Vector3d r0{-2436.45,-2436.45,6891.037};
    const Vector3d v0{5.088611, -5.088611, 0.0};

    State s0;
    s0 << r0,v0;

    //const double T = state2OE(r0,v0,earth::mu).period();

    const double tEnd= 86400.0;

    const State sEnd = propagateRKF78(s0,earth::mu,earth::Re,earth::J2,tEnd);
    
    const Vector3d rNum = sEnd.head<3>();
    const Vector3d vNum = sEnd.tail<3>();
    
    // Check results
    cout << "x: " << rNum[0] << endl;
    cout << "y: " << rNum[1] << endl;
    cout << "z: " << rNum[2] << endl;
    cout << "xdot: " << vNum[0] << endl;
    cout << "ydot: " << vNum[1] << endl;
    cout << "zdot: " << vNum[2] << endl;




    return 0;
}
