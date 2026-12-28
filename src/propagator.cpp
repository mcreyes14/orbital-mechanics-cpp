#include <Eigen/Dense>
#include <boost/numeric/odeint.hpp>
#include <iostream>
#include <stdexcept>
#include <cmath>
#include "orbit/propagator.h"
#include "orbit/forces.h"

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

State propagateRKF78(const State& s0, double mu, double Re, double J2, double tEnd, const bool printPath){
    // RKF7(8) setup
    State s = s0;
    // odefunction()
    auto dynamics = makeDynamics(mu, Re, J2);

    // integrator settings
    const double absTol=1e-14;
    const double relTol=1e-16;
    auto stepper= odeint::make_controlled<odeint::runge_kutta_fehlberg78<State>>(absTol,relTol);

    // Propagate
    const auto steps = odeint::integrate_adaptive(stepper, dynamics, s, 0.0, tEnd, 0.01,
        [printPath](const State& s, double t){
            if (printPath){
                std::cout << t << " " << s.head<3>().transpose() << std::endl;
            }
        });
    if (printPath){
        std::cout << "steps: " << steps << std::endl;
    }

    return s;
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

};
