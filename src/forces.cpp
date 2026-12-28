#include "orbit/forces.h"

namespace orbit {

Eigen::Vector3d accelTwoBody(const Eigen::Vector3d& r, double mu){
    const double r_norm = r.norm(); // position magnitude      
    const Eigen::Vector3d accel = -mu*r/(r_norm*r_norm*r_norm);
    return accel;
}

Eigen::Vector3d accelJ2(const Eigen::Vector3d& r, double mu, double Re, double J2){
    const double r_norm = r.norm();
    const double rpow5 = r_norm*r_norm*r_norm*r_norm*r_norm;
    const double rpow7 = r_norm*r_norm*r_norm*r_norm*r_norm*r_norm*r_norm;
    //const double k = 1.5*J2*mu*Re*Re/rpow5;

    const double x=r(0);
    const double y=r(1);
    const double z=r(2);

    //const double z_r_ratio = z*z/(r_norm*r_norm);

    const double ax = (-3.0/2.0*mu*J2/pow(r_norm,5.0)*Re*Re + 15.0/2.0*mu*J2*Re*Re/pow(r_norm,7.0)*z*z)*x;
    const double ay = (-3.0/2.0*mu*J2/pow(r_norm,5.0)*Re*Re + 15.0/2.0*mu*J2*Re*Re/pow(r_norm,7.0)*z*z)*y;
    const double az = (-9.0/2.0*mu*J2/pow(r_norm,5.0)*Re*Re + 15.0/2.0*mu*J2*Re*Re/pow(r_norm,7.0)*z*z)*z;

    Eigen::Vector3d accel(ax,ay,az);

    return accel;
}

Eigen::Vector3d accelDrag(const Eigen::Vector3d& r, const Eigen::Vector3d& v){
    const double r_norm = r.norm();

    const double x=r(0);
    const double y=r(1);
    const double z=r(2);
    const double xdot=v(0);
    const double ydot=v(1);
    const double zdot=v(2);

    const double Cd = 2.0;
    const double A = 3.6/1e6;
    const double m = 1350.0;
    const double den0 = 4e-13*(1e9);
    const double r0 = 7298.145;
    const double H = 200.0;
    const double thetaRate =  7.29211585530066e-5;
    const double denA = den0*exp(-(r_norm - r0)/H);

    const Eigen::Vector3d vA(xdot+thetaRate*y, ydot-thetaRate*x, zdot);
    const double vA_norm = vA.norm();

    Eigen::Vector3d accel = -0.5*Cd*A/m*denA*vA*vA_norm;

    return accel;

}

Eigen::Matrix3d gradTwoBody(const Eigen::Vector3d& r, double mu){

    const double r_norm = r.norm();
    
    return mu*(3.0*r*r.transpose()/pow(r_norm,5) - Eigen::Matrix3d::Identity()/pow(r_norm,3));
}

}
