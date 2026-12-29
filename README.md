# Orbital Mechanics in C++

A C++20 astrodynamics library: orbital elements, numerical propagation and the state transition matrix (STM).

## What it does

- Converts classical orbital elements to position and velocity in an Earth-centered inertial (ECI) frame, and back
- Computes the period, mean motion, energy, angular momentum and eccentric anomaly of an orbit
- Solves Kepler's equation, to propagate a two-body orbit to any time
- Propagates an orbit numerically with RKF7(8) (Boost.Odeint), with optional J2, forward or backward in time
- Saves the states along an orbit at a fixed time step
- Computes the STM of a two-body orbit
- Reads the gravitational parameter (GM) of a body from a SPICE kernel

Invalid inputs, such as a negative semi-major axis, throw an exception.

## Requirements

- A C++20 compiler (`g++` or Clang)
- GNU Make
- [Eigen](https://eigen.tuxfamily.org)
- [Boost](https://www.boost.org)
- [CSPICE](https://naif.jpl.nasa.gov/naif/toolkit.html), the C version of NASA's SPICE toolkit. Every program links with it.

### macOS (Homebrew)

```bash
brew install eigen boost cspice
```

The CSPICE part has not been tested on macOS yet.

### Windows (MSYS2)

In the MSYS2 UCRT64 terminal, install everything except CSPICE:

```bash
pacman -S make mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-eigen3 mingw-w64-ucrt-x86_64-boost
```

MSYS2 has no CSPICE package, and the library that NAIF provides is for Visual C++, so build it from source:

1. Download [`cspice.zip`](https://naif.jpl.nasa.gov/pub/naif/toolkit/C/PC_Windows_VisualC_64bit/packages/cspice.zip) and extract it to your user folder, as `C:/Users/<you>/cspice`.
2. In the MSYS2 UCRT64 terminal, go to that folder and run the commands below. They compile over 2000 files, so they take several minutes.

```bash
FLAGS="-std=gnu89 -w -D_COMPLEX_DEFINED -DMSDOS -DOMIT_BLANK_CC -Iinclude"
mkdir -p obj
for f in src/cspice/*.c; do
    gcc $FLAGS -O2 -DNON_ANSI_STDIO -c "$f" -o "obj/$(basename "$f" .c).o"
done
gcc $FLAGS -O0 -c src/cspice/zzsecprt.c -o obj/zzsecprt.o  # this file needs different options
ar rcs lib/libcspice.a obj/*.o
```

### Library locations

On Windows, give the location of Eigen in every `make` command:

```bash
make test EIGEN_DIR=C:/msys64/ucrt64/include/eigen3
```

If CSPICE is not in your user folder, add `SPICE_DIR=/path/to/cspice`. On macOS, the Makefile finds the Homebrew libraries by itself.

## Build and run

| Command | What it does |
|---|---|
| `make test` | Builds the library and runs the tests. It fails if any check fails. |
| `make csv` | Propagates an orbit for one day with J2 and writes its elements to `build/elements.csv` |
| `make clean` | Deletes `build/`, which holds all the build output |

To plot the elements, run `make csv` and then `matlab/plot_elements.m` in MATLAB. It saves the plot to `build/elements.png`.

`make run`, and `make` alone, build `apps/example.cpp`. It is being rewritten and does not build at the moment.

## Example

```cpp
#include <iostream>

#include <Eigen/Dense>

#include "orbit/constants.h"
#include "orbit/elements.h"
#include "orbit/propagator.h"

using namespace orbit;

int main() {
    const GravityModel& earth = earthEGM96;

    // a [km], ecc, inc, argPeriapsis, raan, trueAnomaly, mu [km^3/s^2]. Angles in radians.
    const OE oe(7000.0, 0.01, deg2rad(50.0), deg2rad(30.0), deg2rad(40.0), deg2rad(50.0), earth.mu);

    State s0;  // [km, km/s] position then velocity, in ECI
    s0 << oe.r_ECI(), oe.v_ECI();

    // One day with two-body gravity and J2
    const State sEnd = propagateRKF78(s0, earth.mu, earth.Re, earth.J2, 86400.0);

    // Back to orbital elements
    const OE oeEnd = state2OE(sEnd.head<3>(), sEnd.tail<3>(), earth.mu);
    std::cout << "RAAN change: " << oeEnd.raan - oe.raan << " rad\n";
}
```

## Units and limits

- Angles are in radians. Use `deg2rad` to convert from degrees.
- `a` and `mu` must use consistent units, such as km and km^3/s^2.
- `mu`, `Re` and `J2` must come from the same gravity model: `earthEGM96` or `earthTSB`, in km and s.
- Only elliptical and circular orbits are supported (`0 <= ecc < 1`).
- `state2OE` throws for circular or equatorial orbits, because some of their angles are undefined.
- The STM includes two-body gravity only, not J2.
- `accelDrag` is written, but the propagator does not use it yet.
- All library code is in `namespace orbit`.

## Layout

| Path | Contents |
|---|---|
| `include/orbit/elements.h` | The `OE` class, `state2OE`, `solveKepler`, `deg2rad`, `wrapTo2Pi` |
| `include/orbit/constants.h` | The `GravityModel` struct, `earthEGM96` and `earthTSB` |
| `include/orbit/body_constants.h` | GM values from SPICE kernels: `loadKernel`, `bodyGM` |
| `include/orbit/forces.h` | Accelerations (two-body, J2, drag) and the two-body gradient |
| `include/orbit/propagator.h` | `propagateRKF78`, `propagateRKF78Path`, `propagateRKF78STM` |
| `src/` | Library code for the headers above, except `constants.h` |
| `apps/elements_csv.cpp` | Writes the elements of an orbit with J2 to a CSV file |
| `apps/example.cpp` | Example program, being rewritten |
| `tests/` | Test programs |
| `matlab/plot_elements.m` | Plots the CSV file |
| `data/kernels/` | SPICE kernels from NAIF, unmodified |
| `Makefile` | Build rules |

## Planned

- Drag in the numerical propagator
- J2 and drag in the STM
- Orbit determination, in a separate project that uses this library
