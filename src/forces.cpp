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
    const double k = 1.5*J2*mu*Re*Re/rpow5;

    const double x=r(0);
    const double y=r(1);
    const double z=r(2);

    const double z_r_ratio = z*z/(r_norm*r_norm);

    const double ax = k*x*(5*z_r_ratio-1);
    const double ay = k*y*(5*z_r_ratio-1);
    const double az = k*z*(5*z_r_ratio-3);

    Eigen::Vector3d accel(ax,ay,az);

    return accel;
}

}
