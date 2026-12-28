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
    const Vector3d r0{1.0, 0.0,0.0};
    const Vector3d v0{0.0, 1.0, 0.0};

    State s0;
    s0 << r0,v0;

    //const double T = state2OE(r0,v0,earth::mu).period();

    const double tEnd= 10.0*10.0;

    const State sEnd = propagateRKF78(s0,1.0,earth::Re,0.0,tEnd);
    
    const Vector3d rNum = sEnd.head<3>();
    const Vector3d vNum = sEnd.tail<3>();
    
    // Check results
    cout << "x: " << rNum[0] << endl;
    cout << "y: " << rNum[1] << endl;
    cout << "z: " << rNum[2] << endl;
    cout << "xdot: " << vNum[0] << endl;
    cout << "ydot: " << vNum[1] << endl;
    cout << "zdot: " << vNum[2] << endl;

    const Vector3d dr0{1.0e-6,-1.0e-6,0.0};
    const Vector3d dv0{1.0e-6,1.0e-6,0.0};

    State dX;
    dX << dr0, dv0;

    State Xstar = s0 - dX;

    cout << Xstar << endl;

    StateAndSTM out = propagateRKF78STM(Xstar,1.0,tEnd);


    cout << out.Phi << endl;

    return 0;
}
