// header file for force models
#pragma once
#include <Eigen/Dense>

namespace orbit {
Eigen::Vector3d accelTwoBody(const Eigen::Vector3d& r, double mu); // Keplerian Two Body Model
Eigen::Vector3d accelJ2(const Eigen::Vector3d& r, double mu, double Re, double J2); // J2 zonal harmonic perturbation
Eigen::Vector3d accelDrag(const Eigen::Vector3d& r, const Eigen::Vector3d& v); // Drag

Eigen::Matrix3d gradTwoBody(const Eigen::Vector3d& r, double mu); // da/dr, 3x3

} // namespace orbit
