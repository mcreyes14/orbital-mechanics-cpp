// Helpers shared by the test programs. No test framework: each program returns 1 if any check fails.
#pragma once // include this header only once per .cpp file

#include <cmath>
#include <iostream>
#include <numbers>
#include <string>

/// Number of failed checks in this test program. main() returns 1 if it is not 0.
inline int failures = 0;

/**
 * @brief Prints PASS if |err| <= tol. Otherwise prints FAIL and adds 1 to failures.
 *
 * A NaN error always fails, because any comparison with NaN is false.
 *
 * @param name  text that identifies the check in the output
 * @param err   error to check, positive or negative
 * @param tol   largest error allowed, in the same units as err
 */
inline void check(const std::string& name, double err, double tol) {
    if (std::abs(err) <= tol) {
        std::cout << name << ": PASS, with err: " << err << std::endl;
    } else {
        std::cout << name << ": FAIL, with err: " << err << std::endl;
        failures += 1;
    }
}

/**
 * @brief Smallest difference between two angles, so that 0 and 2*pi count as equal.
 *
 * @param a  [rad] first angle
 * @param b  [rad] second angle
 * @return   [rad] absolute difference, from 0 to pi
 */
inline double angleDiff(double a, double b) {
    return std::abs(std::remainder(a - b, 2.0 * std::numbers::pi));
}
