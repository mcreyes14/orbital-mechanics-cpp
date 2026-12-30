cmake_minimum_required(VERSION 3.21)
project(orbit VERSION 0.1.0 LANGUAGES CXX)

# ---- Dependencies ----
find_package(Eigen3 REQUIRED CONFIG)
find_package(Boost REQUIRED CONFIG)

# CSPICE has no CMake package, so look for its header and library directly
if(WIN32)
    set(SPICE_DIR "$ENV{USERPROFILE}/cspice" CACHE PATH "Folder with CSPICE's include/ and lib/")
endif()
find_path(CSPICE_INCLUDE_DIR SpiceUsr.h HINTS "${SPICE_DIR}/include" PATH_SUFFIXES cspice REQUIRED)
find_library(CSPICE_LIBRARY cspice HINTS "${SPICE_DIR}/lib" REQUIRED)

# ---- Library ----
add_library(orbit STATIC
    src/body_constants.cpp
    src/elements.cpp
    src/forces.cpp
    src/propagator.cpp
)
add_library(orbit::orbit ALIAS orbit)

target_compile_features(orbit PUBLIC cxx_std_20)
target_compile_options(orbit PRIVATE -Wall -Wextra)
target_include_directories(orbit PUBLIC include)
target_include_directories(orbit SYSTEM PRIVATE "${CSPICE_INCLUDE_DIR}")
target_link_libraries(orbit
    PUBLIC Eigen3::Eigen
    PRIVATE Boost::headers "${CSPICE_LIBRARY}"
)