# Orbital Mechanics in C++

C++20 project that converts classical orbital elements into position and velocity vectors in an Earth-centered inertial (ECI) frame. Instructional practice for compiled languages on Astrodynamics.

## What it does

Given a semi-major axis, eccentricity, inclination, argument of periapsis, longitude of the ascending node, true anomaly and gravitational parameter, it computes:

- Position and velocity in the ECI frame
- Orbital period and mean motion
- Specific orbital energy
- Specific angular momentum
- Eccentric anomaly
- Kepler's equation solver, to find position at a given time
- Numerical orbit propagation (RKF7(8), using Boost.Odeint), with optional J2 perturbation

Invalid inputs, such as a negative semi-major axis, throw an exception.

## Requirements

- A C++20 compiler (`g++` or Clang)
- GNU Make
- [Eigen](https://eigen.tuxfamily.org)
- Boost

## Build and run

```
make run
```

This builds the library in `src/` and the example program `build/example`, then runs it.

If Eigen is installed somewhere else, give its location:

```
make run EIGEN_DIR=/path/to/eigen3
```

All build output goes in `build/`. `make clean` deletes it.

Developed on Windows with MSYS2. The Makefile also has macOS settings (Homebrew), must update .vscode for mac users.

## Example

```cpp
#include "orbit/elements.h"

using namespace orbit;

// a, ecc, inc, arg_per, lonAN, trueAnom, mu {units:LU,TU,MU,DEG}
OE oe = {2, 0.8, deg2rad(60), deg2rad(-90), deg2rad(45), deg2rad(90), 1};

Eigen::Vector3d r = oe.r_ECI();
Eigen::Vector3d v = oe.v_ECI();
```

The program in `apps/example.cpp` uses this orbit and prints:

```
Period: 17.7715
energy: -0.25
mean Motion: 0.353553
position 0.72
velocity 1.50923
h: 0.848528
error after 1 period: 1.90687e-15
error there and back: 5.50653e-15
RKF78 vs Kepler: 1.50159e-11
```

`position` and `velocity` are magnitudes. The last line compares RKF7(8) with the Kepler solution (two-body, `J2 = 0`).

## Units and limits

- Angles are in radians. Use `deg2rad` to convert from degrees.
- `a` and `mu` must use consistent units, such as km and km^3/s^2.
- Only elliptical and circular orbits are supported (`0 <= ecc < 1`).
- All library code is in `namespace orbit`. Earth constants are `orbit::earth::mu`, `Re` and `J2` (km and s).

## Layout

| Path | Contents |
|---|---|
| `include/orbit/elements.h` | The `OE` class, `solveKepler`, `deg2rad`, `wrapTo2Pi` |
| `include/orbit/constants.h` | Earth constants |
| `include/orbit/forces.h` | Force models: `accelTwoBody`, `accelJ2` |
| `include/orbit/propagator.h` | `State` and `propagateRKF78` |
| `src/` | Library code for the headers above |
| `apps/example.cpp` | Example program |
| `build/` | Build output (not committed) |
| `Makefile` | Build rules |

## Planned

- Tests for the J2 propagation (`make test`)
- Position and velocity back to orbital elements
