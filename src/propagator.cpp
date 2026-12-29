// Numerical orbit propagation with RKF7(8), using Boost.Odeint
#include "orbit/propagator.h"

#include <stdexcept>

#include <Eigen/Dense>
#include <boost/numeric/odeint.hpp>

#include "orbit/forces.h"

namespace odeint = boost::numeric::odeint; // short name

namespace orbit {

// Integrator settings, shared by all the propagation functions
static constexpr double ABS_TOLERANCE = 1e-12; // [km, km/s] absolute error tolerance per step
static constexpr double REL_TOLERANCE = 1e-12; // [-] relative error tolerance per step
static constexpr double INITIAL_STEP = 0.01;   // [s] first step to try, then the step size adapts

// State followed by the 36 elements of Phi, column by column
using StateSTM = Eigen::Matrix<double, 42, 1>;

// Equations of motion for two-body gravity and J2: ds = [v; a]
static auto makeDynamics(double mu, double Re, double J2) {
    return [mu, Re, J2](const State& s, State& ds, double /*t*/) {
        const Eigen::Vector3d r = s.head<3>();
        const Eigen::Vector3d v = s.tail<3>();
        const Eigen::Vector3d accel = accelTwoBody(r, mu) + accelJ2(r, mu, Re, J2);

        ds << v, accel;
    };
}

// Two-body equations of motion with the STM: dPhi = A * Phi, where A = [0, I; gradTwoBody(r), 0]
static auto makeDynamicsSTM(double mu) {
    return [mu, dyn = makeDynamics(mu, 0.0, 0.0)](const StateSTM& s, StateSTM& ds, double t) {
        const State x = s.head<6>();
        State dx;
        dyn(x, dx, t);

        Matrix6 A = Matrix6::Zero();
        A.topRightCorner<3, 3>().setIdentity();
        A.bottomLeftCorner<3, 3>() = gradTwoBody(x.head<3>(), mu);

        const Matrix6 Phi = s.tail<36>().reshaped(6, 6);
        const Matrix6 dPhi = A * Phi;
        ds << dx, dPhi.reshaped();
    };
}

// RKF7(8) stepper that adapts the step size to meet the tolerances. StateT is State or StateSTM.
template <typename StateT>
static auto makeStepper() {
    return odeint::make_controlled<odeint::runge_kutta_fehlberg78<StateT>>(ABS_TOLERANCE, REL_TOLERANCE);
}

State propagateRKF78(const State& s0, double mu, double Re, double J2, double tEnd) {
    State s = s0; // the integrator overwrites this with the state at tEnd
    odeint::integrate_adaptive(makeStepper<State>(), makeDynamics(mu, Re, J2), s, 0.0, tEnd, INITIAL_STEP);
    return s;
}

Trajectory propagateRKF78Path(const State& s0, double mu, double Re, double J2, double tEnd, double dt) {
    if (dt <= 0) {
        throw std::invalid_argument("propagateRKF78Path: dt must be positive");
    }

    Trajectory out;
    const auto savePoint = [&out](const State& x, double t) {
        out.t.push_back(t);
        out.s.push_back(x);
    };

    State s = s0;
    odeint::integrate_const(makeStepper<State>(), makeDynamics(mu, Re, J2), s, 0.0, tEnd, dt, savePoint);
    return out;
}

StateAndSTM propagateRKF78STM(const State& s0, double mu, double tEnd) {
    const Matrix6 Phi0 = Matrix6::Identity();
    StateSTM s;
    s << s0, Phi0.reshaped();

    odeint::integrate_adaptive(makeStepper<StateSTM>(), makeDynamicsSTM(mu), s, 0.0, tEnd, INITIAL_STEP);

    StateAndSTM out;
    out.s = s.head<6>();
    out.Phi = s.tail<36>().reshaped(6, 6);
    return out;
}

} // namespace orbit
