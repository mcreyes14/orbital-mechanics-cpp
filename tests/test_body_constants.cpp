// Tests of the GM values read from the SPICE kernel, and rejection of invalid inputs. Run from the project root
// (make test does this), because the kernel path is relative to it.
#include <stdexcept>
#include <string>

#include "check.h"
#include "orbit/body_constants.h"

using namespace orbit;

static const std::string KERNEL_PATH = "data/kernels/gm_de440.tpc";

// Compares the GM of two bodies with the values that JPL publishes separately from the kernel.
static void testKnownGM() {
    // Source: JPL Solar System Dynamics, Astrodynamic Parameters (DE440), https://ssd.jpl.nasa.gov/astro_par.html
    constexpr double earthGM = 398600.435507;  // [km^3/s^2]
    constexpr double moonGM = 4902.800118;     // [km^3/s^2]

    // The published values are rounded to 6 decimals, so they can differ from the kernel by half of the last digit
    constexpr double tol = 0.5e-6;  // [km^3/s^2]

    check("Earth GM", bodyGM("EARTH") - earthGM, tol);
    check("Moon GM", bodyGM("moon") - moonGM, tol);  // lowercase, because SPICE ignores case in names
}

// A kernel file that does not exist and a body name that SPICE does not know must throw, not return a wrong value.
static void testRejectsBadInput() {
    checkThrows<std::runtime_error>("missing kernel", [] { loadKernel("data/kernels/missing.tpc"); });
    checkThrows<std::runtime_error>("misspelled body", [] { bodyGM("EARHT"); });
}

int main() {
    loadKernel(KERNEL_PATH);

    // Before testKnownGM, which then also checks that SPICE still works after an error
    testRejectsBadInput();
    testKnownGM();

    return failures > 0 ? 1 : 0;
}
