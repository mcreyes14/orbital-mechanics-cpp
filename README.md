# Orbital Mechanics in C++

[![Tests](https://github.com/mcreyes14/orbital-mechanics-cpp/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/mcreyes14/orbital-mechanics-cpp/actions/workflows/tests.yml)

A C++20 astrodynamics library: orbital elements, analytical and numerical propagation, and the state transition matrix (STM).

## What it does

- Converts classical orbital elements to position and velocity in an Earth-centered inertial (ECI) frame, and back
- Computes the period, mean motion, energy, angular momentum and eccentric anomaly of an orbit
- Solves Kepler's equation, to propagate any two-body orbit (ellipse, parabola or hyperbola) to any time
- Propagates a position and velocity directly with the f and g functions or universal variables, for any two-body orbit
- Propagates an orbit numerically with RKF7(8) (Boost.Odeint), with optional J2, forward or backward in time
- Saves the states along an orbit at a fixed time step
- Computes the STM of a two-body orbit
- Reads the gravitational parameter (GM) of a body from a SPICE kernel

Invalid inputs, such as a negative semi-major axis, throw an exception.

## Requirements

- A C++20 compiler (`g++` or Clang)
- [CMake](https://cmake.org) 3.21 or newer
- [Eigen](https://eigen.tuxfamily.org)
- [Boost](https://www.boost.org)
- [CSPICE](https://naif.jpl.nasa.gov/naif/toolkit.html), the C version of NASA's SPICE toolkit. Every program links with it.

### macOS (Homebrew)

```bash
brew install cmake eigen boost cspice
```

### Windows (MSYS2)

In the MSYS2 UCRT64 terminal, install everything except CSPICE:

```bash
pacman -S mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-eigen3 mingw-w64-ucrt-x86_64-boost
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

### Viewer (optional)

The viewer needs [VTK](https://vtk.org), which is large. Nothing else in the project uses it.

macOS:

```bash
brew install vtk
```

Windows, in the MSYS2 UCRT64 terminal. VTK needs `nlohmann-json`, but MSYS2 does not install it with VTK:

```bash
pacman -S mingw-w64-ucrt-x86_64-vtk mingw-w64-ucrt-x86_64-nlohmann-json
```

### Library locations

CMake finds the libraries if you install them as above. If yours are somewhere else, give their location the first time you run CMake:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=RelWithDebInfo -DEigen3_DIR=/path/to/eigen3/cmake -DSPICE_DIR=/path/to/cspice
```

`Eigen3_DIR` is the folder that contains `Eigen3Config.cmake`. `SPICE_DIR` is the folder that contains CSPICE's `include/` and `lib/`.

## Build and run

Run these from the project folder. On Windows, use a terminal with `C:\msys64\ucrt64\bin` in its `PATH`, such as the MSYS2 UCRT64 terminal.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=RelWithDebInfo  # only needed once
cmake --build build
```

| Command | What it does |
|---|---|
| `./build/example` | Runs the example program below |
| `ctest --test-dir build --output-on-failure` | Runs the tests, and prints the details of any that fail |
| `ctest --test-dir build -V` | Runs the tests and prints the error of every check |
| `./build/elements_csv` | Propagates an orbit for one day with J2 and writes its elements to `build/elements.csv` |

To plot the elements, install [VTK](#viewer-optional), then build and run the viewer:

```bash
cmake -S . -B build -DORBIT_BUILD_VIEWER=ON  # only needed once
cmake --build build
./build/viewer
```

It opens a window with the plot and saves it to `build/elements.png`. Press `q` to close it.

## Example

`apps/example.cpp` propagates an orbit for one day with J2 and measures how much its ascending node moved:

```cpp
#include <iostream>

#include <Eigen/Dense>

#include "orbit/constants.h"
#include "orbit/elements.h"
#include "orbit/propagator.h"

using namespace orbit;

int main() {
    const GravityModel& earth = earthEGM96;  // mu, Re and J2 from one model

    // a [km], ecc, inc, argPeriapsis, raan, trueAnomaly, mu [km^3/s^2]. Angles in radians.
    const OE oe(7000.0, 0.01, deg2rad(50.0), deg2rad(30.0), deg2rad(40.0), deg2rad(50.0), earth.mu);

    State s0;  // [km, km/s] position then velocity, in ECI
    s0 << oe.r_ECI(), oe.v_ECI();

    // Propagate with two-body gravity and J2
    const double tEnd = 86400.0;  // [s] one day
    const State sEnd = propagateRKF78(s0, earth.mu, earth.Re, earth.J2, tEnd);

    // Back to orbital elements
    const OE oeEnd = state2OE(sEnd.head<3>(), sEnd.tail<3>(), earth.mu);
    std::cout << "RAAN change: " << oeEnd.raan - oe.raan << " rad\n";
}
```

It prints:

```
RAAN change: -0.0804775 rad
```

## Use it in your project

Install the [requirements](#requirements), then add this to your `CMakeLists.txt`. CMake downloads the library and builds it with your program:

```cmake
include(FetchContent)
FetchContent_Declare(orbit
    GIT_REPOSITORY https://github.com/mcreyes14/orbital-mechanics-cpp.git
    GIT_TAG        v0.2.0
)
FetchContent_MakeAvailable(orbit)

add_executable(my_program main.cpp)
target_link_libraries(my_program PRIVATE orbit::orbit)
```

`main.cpp` can then use `#include "orbit/elements.h"` and the other headers. The tests and example programs are not built.

## Effect of J2

Change in the elements of the example orbit over one day with J2, from `viewer`. The dashed line is the first-order J2 formula:

<img src="docs/img/elements.png" width="600" alt="Change in a, e, i, argument of periapsis and RAAN over one day with J2">

`a`, `ecc` and `inc` only oscillate. The argument of periapsis oscillates and slowly drifts forward, and the ascending node moves steadily west. The node moves -4.611 deg in one day, and the first-order J2 formula gives -4.626 deg. The formula expects mean elements but gets the instantaneous ones, so a small difference is normal.

## Verification

The tests compare the library with independent answers and with quantities that must stay constant. Except where noted, the test orbit has `a` = 7000 km, `ecc` = 0.01 and an inclination of 50 deg, and is propagated for one day (about 15 orbits).

| What is tested | Compared with | Error | Tolerance |
|---|---|---|---|
| Two-body position, forward and backward | Kepler's equation | 2.4e-6 km | 2.5e-5 km |
| Two-body velocity, forward and backward | Kepler's equation | 2.7e-9 km/s | 2.7e-8 km/s |
| Two-body position, hyperbola (`ecc` = 1.4) and parabola, forward and backward | Kepler's equation | 9.9e-7 km | 5.8e-6 km (hyperbola), 9.9e-6 km (parabola) |
| Two-body velocity, hyperbola and parabola, forward and backward | Kepler's equation | 1.3e-11 km/s | 6.2e-11 km/s (hyperbola), 1.3e-10 km/s (parabola) |
| f and g position; ellipse, hyperbola (`ecc` = 1.4) and parabola; forward and backward | RKF7(8) without J2 | 2.4e-6 km | 2.5e-5 km (ellipse), 5.8e-6 km (hyperbola), 9.9e-6 km (parabola) |
| f and g velocity; ellipse, hyperbola and parabola; forward and backward | RKF7(8) without J2 | 2.6e-9 km/s | 2.7e-8 km/s (ellipse), 6.2e-11 km/s (hyperbola), 1.3e-10 km/s (parabola) |
| `propagateUniversal` position and velocity; ellipse, hyperbola, parabola and `ecc` = 1 ± 1e-8; forward and backward | SPICE's `prop2b_c` | 4.2e-14 [-] | 4e-13 [-] |
| Kepler's equation, `ecc` from 0 to 0.99 | `M` calculated back from the solution | 1.5e-17 rad | 1e-12 rad in `E` |
| Hyperbolic Kepler equation, `M` from -1000 to 1000 rad | `M` calculated back from the solution | 3.6e-15 rad | 1e-12 rad in `H` |
| Barker's equation (parabola), `M` from -10000 to 10000 rad | `M` calculated back from the solution | 3.6e-12 rad | 1e-12 in `B` |
| Stumpff functions C and S | Exact values, and the series against the formulas | 5.6e-17 | 1e-14 |
| Universal Kepler equation, up to one day, forward and backward | The elliptic, hyperbolic and parabolic solvers | 8.9e-16 [-] | 1e-11 [-] |
| Energy with J2 | Its initial value, because J2 conserves it | 3.8e-12 [-] | 3.8e-11 [-] |
| Angular momentum with J2, z component | Its initial value, because J2 conserves it | 1.9e-12 [-] | 1.9e-11 [-] |
| Two-body STM over 10,000 s, forward and backward | Central finite differences | 3.4e-8 [-] | 3.4e-7 [-] |
| GM of Earth and the Moon, from the SPICE kernel | [JPL's published DE440 values](https://ssd.jpl.nasa.gov/astro_par.html) | 4.6e-7 km^3/s^2 | 5e-7 km^3/s^2 |

Errors marked [-] are relative. Each error is the largest one measured, and can change slightly with the compiler. The propagation and STM tolerances are about 10 times the measured error, so a test fails if the accuracy gets clearly worse. The GM tolerance is half of the last digit that JPL publishes. The tolerance for the three Kepler equations is for the anomaly (`E`, `H` or `B`), and each check converts it to `M`. The tolerance for the universal Kepler equation is 10 times the one in its solver.

## Units and limits

- Angles are in radians. Use `deg2rad` to convert from degrees.
- `a` and `mu` must use consistent units, such as km and km^3/s^2.
- `mu`, `Re` and `J2` must come from the same gravity model: `earthEGM96` or `earthTSB`, in km and s.
- `OE` and `state2OE` support every type of orbit: ellipses (`a > 0`), hyperbolas (`a < 0`) and parabolas (infinite `a`, created with `OE::fromP`).
- `propagateKepler` and `propagateFG` also support every type of orbit, but lose precision if `ecc` is very close to 1 and not exactly 1. The `propagateKepler` comment in `two_body.h` gives the measured errors. For those orbits, use `propagateUniversal`.
- `period`, `meanMotion` and `eAnom` only support ellipses (`ecc < 1`), and throw for other orbits.
- For circular and equatorial orbits, `state2OE` sets undefined angles to 0.0: `argPeriapsis` if circular, `raan` if equatorial.
- The STM includes two-body gravity only, not J2.
- `accelDrag` is written, but the propagator does not use it yet.
- All library code is in `namespace orbit`.

## Layout

| Path | Contents |
|---|---|
| `include/orbit/elements.h` | The `OE` class, `state2OE`, `deg2rad`, `wrapTo2Pi` |
| `include/orbit/constants.h` | The `GravityModel` struct, `earthEGM96` and `earthTSB` |
| `include/orbit/body_constants.h` | GM values from SPICE kernels: `loadKernel`, `bodyGM` |
| `include/orbit/forces.h` | Accelerations (two-body, J2, drag) and the two-body gradient |
| `include/orbit/state.h` | The `State` type: position and velocity |
| `include/orbit/two_body.h` | Kepler's problem: `solveKepler`, `solveKeplerHyperbolic`, `solveKeplerParabolic`, `solveKeplerUniversal`, `stumpffC`, `stumpffS`, `propagateKepler`, `propagateFG`, `propagateUniversal` |
| `include/orbit/propagator.h` | `propagateRKF78`, `propagateRKF78Path`, `propagateRKF78STM` |
| `src/` | Library code for the headers above, except `constants.h` and `state.h` |
| `apps/elements_csv.cpp` | Writes the elements of an orbit with J2 to a CSV file |
| `apps/example.cpp` | Example program |
| `apps/viewer.cpp` | Plots the change in the elements of an orbit with J2, using VTK (optional) |
| `tests/` | Test programs |
| `data/kernels/` | SPICE kernels from NAIF, unmodified |
| `CMakeLists.txt` | Build rules |

## Planned

- Orbit determination, in a separate project that uses this library

## License

The code is under the MIT License, see [LICENSE](LICENSE). It does not cover the SPICE kernels in `data/kernels/`, which come from NAIF and are included unmodified under [NAIF's rules](https://naif.jpl.nasa.gov/naif/rules.html).
