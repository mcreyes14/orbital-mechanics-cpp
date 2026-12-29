#include <cmath>
#include <numbers>
#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <stdexcept>
#include "orbit/elements.h"

using namespace std;
using namespace Eigen;

namespace orbit {
OE::OE(double a_, double ecc_, double inc_, double argPeriapsis_, double raan_, double trueAnomaly_, double mu_)
    : a(a_), ecc(ecc_), inc(inc_), argPeriapsis(argPeriapsis_), raan(raan_), trueAnomaly(trueAnomaly_), mu(mu_) {
    if (!std::isfinite(a) || a <= 0.0) {
        throw std::invalid_argument("OE: a must be positive and finite");
    }
    if (!std::isfinite(ecc) || ecc < 0.0 || ecc >= 1.0) {
        throw std::invalid_argument("OE: ecc must be in [0, 1)");
    }
    if (!std::isfinite(inc) || !std::isfinite(argPeriapsis) || !std::isfinite(raan) || !std::isfinite(trueAnomaly)) {
        throw std::invalid_argument("OE: angles must be finite");
    }
    if (!std::isfinite(mu) || mu <= 0.0) {
        throw std::invalid_argument("OE: mu must be positive and finite");
    }
}

double deg2rad(double deg){
    double rad = deg/180.0*(numbers::pi);
    return rad;
}

double wrapTo2Pi(double angle){
    constexpr double two_pi = 2.0*numbers::pi;
    angle = fmod(angle,two_pi);
    if (angle<0.0){
        angle+=two_pi;
    }
    return angle;
}

double OE::period() const{
    double T = 2*numbers::pi*sqrt(pow(a,3)/mu);
    return T;
}

double OE::orbitEnergy() const{
    double energy = -(mu/(2*a));
    return energy;
}

double OE::meanMotion() const{
    double ret = (2*numbers::pi)/period();
    return ret;
}

double OE::eAnom() const{
    double ret = 2*atan(sqrt((1-ecc)/(1+ecc))*tan(trueAnomaly/2));
    return ret;
}

Vector3d OE::r_PQW() const{
    double E = eAnom();
    double xp=a*(cos(E)-ecc);
    double yp=a*sqrt(1-ecc*ecc)*sin(E);

    Vector3d ret(xp,yp,0.0);

    return ret;
}

Vector3d OE::v_PQW() const{
    double E = eAnom();
    double n = meanMotion();
    double r=a*(1-ecc*cos(E));
    double vp=-n*a*a*sin(E)/r;
    double vq=n*a*a*sqrt(1-ecc*ecc)*cos(E)/r;

    Vector3d ret(vp,vq,0.0);

    return ret;
}

static Matrix3d DCM(int n, double theta) {
    Matrix3d R;
    if (n==1){
        R << 1,0,0, 0,cos(theta),sin(theta), 0,-sin(theta),cos(theta);
    } else if (n==2){
        R << cos(theta),0,-sin(theta), 0,1,0, sin(theta),0,cos(theta);
    }else if (n==3){
        R << cos(theta),sin(theta),0, -sin(theta),cos(theta),0, 0,0,1;
    } else {
        throw invalid_argument("DCM: axis must be 1, 2 or 3");
    }

    return R;
}

Matrix3d OE::pqw2eci() const {
    return DCM(3,-raan)*DCM(1,-inc)*DCM(3,-argPeriapsis);
}

Vector3d OE::r_ECI() const{
    return pqw2eci()*r_PQW();
}

Vector3d OE::v_ECI() const{
    return pqw2eci()*v_PQW();
}

double OE::angMom() const{
    Vector3d angmomVec = r_ECI().cross(v_ECI());
    double ret = angmomVec.norm();
    return ret;
}

double solveKepler(double M, double ecc) {
    if (!std::isfinite(M)) {
        throw std::invalid_argument("solveKepler: M must be finite");
    }
    if (!std::isfinite(ecc) || ecc < 0.0 || ecc >= 1.0) {
        throw std::invalid_argument("solveKepler: ecc must be in [0, 1)");
    }

    double E = (ecc>0.8) ? numbers::pi : M;
    double tol = 1e-12;
    double del=tol+1;
    int iter = 1000;
    for (int i=0;i<iter;i++){
        del = -(M-E+ecc*sin(E))/(ecc*cos(E)-1);
        E += del;
        if (abs(del)<tol){
            return E;
        }
    }
    throw runtime_error("solveKepler: did not converge");
}

OE OE::propagateKepler(double t) const{
    double E0 = eAnom();
    double M0 = E0-ecc*sin(E0);
    double M = M0 + meanMotion()*t;
    double E = solveKepler(wrapTo2Pi(M),ecc);
    double nu = 2*atan(sqrt((1+ecc)/(1-ecc))*tan(E/2));

    return OE(a,ecc,inc,argPeriapsis,raan,nu,mu);

}

OE state2OE(const Eigen::Vector3d& r, const Eigen::Vector3d& v, double mu){
    
    // geometric parameters
    const Eigen::Vector3d h = r.cross(v); // specific angular momentum vector in eci
    const double h_norm = h.norm();

    Eigen::Vector3d k_unit; // k unit vector in eci
    k_unit << 0,0,1;

    const Eigen::Vector3d node_eci = k_unit.cross(h/h_norm); // node vector towards ascending node in eci

    const Eigen::Vector3d ecc_eci = 1/mu*(v.cross(h) - mu*r/r.norm()); // ecentricity vector eci

    const double ecc = ecc_eci.norm(); // orbit eccentricity

    if (ecc < 1e-10){
        throw invalid_argument("state2OE: circular orbit, argPeriapsis is undefined");
    }
    if (node_eci.norm()<1e-10){
        throw invalid_argument("state2OE: equatorial orbit, raan is undefined");
    }

    const double p = h_norm*h_norm/mu; // semi-laturs rectum
    const double a = p/(1-ecc*ecc); // orbit semi-major axis

    // orientation of orbit
    const double I = wrapTo2Pi(atan2(hypot(h[0],h[1]),h[2]));

    const double RAAN = wrapTo2Pi(atan2(h[0],-h[1])); // orbit right ascension of ascending node

    const double argPeriapsis = wrapTo2Pi(atan2(ecc_eci.dot(h.cross(node_eci))/h_norm,ecc_eci.dot(node_eci))); // orbit argument of periapsis

    // anomalies
    const double f = wrapTo2Pi(atan2(h_norm*r.dot(v), h_norm*h_norm - mu*r.norm()));

    const OE oe = {a,ecc,I,argPeriapsis,RAAN,f,mu};

    return oe;

}

}

