#include <Eigen/Dense>
#include <boost/numeric/odeint.hpp>
#include <iostream>
#include "propagator.h"
#include "forces.h"

namespace odeint = boost::numeric::odeint; // set short name

State propagateRKF78(const State& s0, double mu, double tEnd, const bool printPath){
    // RKF7(8) setup
    State s = s0;
    // odefunction()
    auto twoBody = [mu](const State& s, State& ds, double /*t*/){
        const Eigen::Vector3d r = s.head<3>(); // position vector
        const Eigen::Vector3d v = s.tail<3>(); // velocity vector
        
        const Eigen::Vector3d accel = accelTwoBody(r,mu);

        ds << v, accel;
    };

    // integrator settings
    const double absTol=1e-12;
    const double relTol=1e-12;
    auto stepper= odeint::make_controlled<odeint::runge_kutta_fehlberg78<State>>(absTol,relTol);

    // Propagate
    const auto steps = odeint::integrate_adaptive(stepper, twoBody, s, 0.0, tEnd, 0.01,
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
