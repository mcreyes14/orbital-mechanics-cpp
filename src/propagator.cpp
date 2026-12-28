#include <Eigen/Dense>
#include <boost/numeric/odeint.hpp>
#include <iostream>
#include <stdexcept>
#include <cmath>
#include "orbit/propagator.h"
#include "orbit/forces.h"
#include "cstddef"

namespace odeint = boost::numeric::odeint; // set short name

namespace orbit {

static auto makeDynamics(double mu, double Re, double J2){
    return [mu,Re,J2](const State& s, State& ds, double /*t*/){
        const Eigen::Vector3d r = s.head<3>(); // position vector
        const Eigen::Vector3d v = s.tail<3>(); // velocity vector
        
        const Eigen::Vector3d accel = accelTwoBody(r,mu) + accelJ2(r,mu,Re,J2); //

        ds << v, accel;
    };
}

static auto makeDynamicsSTM(double mu){
    return [mu, dyn = makeDynamics(mu, 0.0, 0.0)](const StateSTM& s, StateSTM& ds, double t){
        const State x = s.head<6>();
        State dx;
        dyn(x,dx,t);

        Matrix6 A = Matrix6::Zero();
        A.topRightCorner<3,3>().setIdentity();
        A.bottomLeftCorner<3,3>() = gradTwoBody(x.head<3>(), mu);

        const Matrix6 Phi = s.tail<36>().reshaped(6,6);
        const Matrix6 dPhi = A*Phi;
        ds << dx, dPhi.reshaped();
    };
}

// integrator Template
template <typename StateT, typename Dynamics, typename Observer>
static std::size_t integrateRKF78(StateT& s, const Dynamics& dynamics, double tEnd, Observer observer){
    const double absTol = 1e-12;
    const double relTol = 1e-12;
    auto stepper = odeint::make_controlled<
    odeint::runge_kutta_fehlberg78<StateT>>(absTol,relTol);

    return odeint::integrate_adaptive(stepper, dynamics, s, 0.0, tEnd, 0.01, observer);
}


State propagateRKF78(const State& s0, double mu, double Re, double J2, double tEnd, const bool printPath){
    // RKF7(8) setup
    State s = s0;
    // odefunction()
    auto dynamics = makeDynamics(mu, Re, J2);

    // observer settings
    const auto observer = [printPath](const State& x, double t){
        if (printPath){
            std::cout << t << " " << x.head<3>().transpose() << std::endl;
        }
    };
    
    const auto steps = integrateRKF78(s, dynamics, tEnd, observer);

    if (printPath){
        std::cout << "steps: " << steps << std::endl;
    }


    return s;
}

StateAndSTM propagateRKF78STM(const State& s0, double mu, double tEnd){
    const Matrix6 Phi0 = Matrix6::Identity();
    StateSTM s;
    s << s0, Phi0.reshaped();

    const auto observer = [](const StateSTM&, double){};  // does nothing
    integrateRKF78(s, makeDynamicsSTM(mu), tEnd, observer);

    StateAndSTM out;
    out.s = s.head<6>();
    out.Phi = s.tail<36>().reshaped(6,6);
    return out;
}

Trajectory propagateRKF78Path(const State& s0, double mu, double Re, double J2, double tEnd, double dt){
    
    if (dt <=0){
        throw(std::invalid_argument("dt must be positive."));
    }

    State s = s0;
    // odefunction()
    auto dynamics = makeDynamics(mu, Re, J2);
    // integrator settings
    const double absTol=1e-12;
    const double relTol=1e-12;
    auto stepper= odeint::make_controlled<odeint::runge_kutta_fehlberg78<State>>(absTol,relTol);
    
    Trajectory out;

    odeint::integrate_const(stepper, dynamics, s, 0.0, tEnd, dt,
    [&out](const State&s, double t){
        out.t.push_back(t);
        out.s.push_back(s);
    });

    return out;

}

}
