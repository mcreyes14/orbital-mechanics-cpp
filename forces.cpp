#include "forces.h"

Eigen::Vector3d accelTwoBody(const Eigen::Vector3d& r, double mu){
    const double r_norm = r.norm(); // position magnitude      
    const Eigen::Vector3d accel = -mu*r/(r_norm*r_norm*r_norm);
    return accel;
}
