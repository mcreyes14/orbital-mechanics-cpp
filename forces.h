// header file for force models
#pragma once
#include <Eigen/Dense>

Eigen::Vector3d accelTwoBody(const Eigen::Vector3d& r, double mu); // Keplerian Two Body Model
