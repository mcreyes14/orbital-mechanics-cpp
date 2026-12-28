// header file for orbital elements.
// Angles in radians. a and mu in consistent units (e.g. km and km^3/s^2).
#pragma once // single compilation

#include <Eigen/Dense>

namespace orbit {
class OE{
public:
    double a,ecc,inc,arg_per,lonAN,trueAnom,mu;
    OE(double a_, double ecc_,double inc_,double arg_per_,double lonAN_,double trueAnom_, double mu_); // constructor
    double period() const;
    double orbitEnergy() const;
    double meanMotion() const;
    double eAnom() const;
    double angMom() const;

    OE propagateKepler(double t) const;

    Eigen::Vector3d r_ECI() const;
    Eigen::Vector3d v_ECI() const;
private:
    Eigen::Vector3d rpqw() const;
    Eigen::Vector3d vpqw() const;
    Eigen::Matrix3d DCM(int n, double theta) const;
    Eigen::Matrix3d pqw2eci() const;
};

double deg2rad(double deg);
double wrapTo2Pi(double angle);

double solveKepler(double M, double ecc);

OE state2OE(const Eigen::Vector3d& r, const Eigen::Vector3d& v, double mu);
} // namespace orbit
