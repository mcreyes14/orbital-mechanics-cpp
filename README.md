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
- Numerical orbit propagation (RKF78)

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

If Eigen is installed somewhere else, give its location:

```
make run EIGEN_DIR=/path/to/eigen3
```

`make clean` removes the build files.

Developed on Windows with MSYS2. The Makefile also has macOS settings (Homebrew), must update .vscode for mac users.

## Example

```cpp
// a, ecc, inc, arg_per, lonAN, trueAnom, mu {units:LU,TU,MU,DEG}
OE oe = {2, 0.8, deg2rad(60), deg2rad(-90), deg2rad(45), deg2rad(90), 1};

Eigen::Vector3d r = oe.r_ECI();
Eigen::Vector3d v = oe.v_ECI();
```

The program in `main.cpp` uses this orbit and prints:

```
Period: 17.7715
energy: -0.25
mean Motion: 0.353553
position 0.72
velocity 1.50923
h: 0.848528
```

`position` and `velocity` are magnitudes.

## Units and limits

- Angles are in radians. Use `deg2rad` to convert from degrees.
- `a` and `mu` must use consistent units, such as km and km^3/s^2.
- Only elliptical and circular orbits are supported (`0 <= ecc < 1`).

## Files

| File | Contents |
|---|---|
| `func.h` | The `OE` class and function declarations |
| `func.cpp` | The orbital mechanics |
| `propagator.h` | The propagator and function declaration |
| `propagator.cpp` | Propagator |
| `main.cpp` | Example program |
| `Makefile` | Build rules |

## Planned

- Position and velocity back to orbital elements
