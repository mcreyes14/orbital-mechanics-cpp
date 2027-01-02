cmake_minimum_required(VERSION 3.21)
project(orbit VERSION 0.2.0 LANGUAGES CXX)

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
    src/two_body.cpp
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

# ---- Programs and tests: only when this is the main project ----
if(PROJECT_IS_TOP_LEVEL)
    # ---- Example program ----
    add_executable(example apps/example.cpp)
    target_compile_options(example PRIVATE -Wall -Wextra)
    target_link_libraries(example PRIVATE orbit::orbit)

    # ---- Elements CSV program ----
    add_executable(elements_csv apps/elements_csv.cpp)
    target_compile_options(elements_csv PRIVATE -Wall -Wextra)
    target_link_libraries(elements_csv PRIVATE orbit::orbit)

    # ---- Viewer: optional, because it needs VTK ----
    option(ORBIT_BUILD_VIEWER "Build the viewer program (needs VTK)" OFF)
    if(ORBIT_BUILD_VIEWER)
        find_package(VTK REQUIRED COMPONENTS
            ChartsCore
            CommonCore
            CommonDataModel
            IOImage
            InteractionStyle
            RenderingContext2D
            RenderingContextOpenGL2
            RenderingCore
            RenderingOpenGL2
            ViewsContext2D
        )
        add_executable(viewer apps/viewer.cpp)
        target_compile_options(viewer PRIVATE -Wall -Wextra)
        target_link_libraries(viewer PRIVATE orbit::orbit ${VTK_LIBRARIES})
        vtk_module_autoinit(TARGETS viewer MODULES ${VTK_LIBRARIES})
    endif()

    # ---- Tests ----
    enable_testing()

    add_executable(test_body_constants tests/test_body_constants.cpp)
    target_compile_options(test_body_constants PRIVATE -Wall -Wextra)
    target_link_libraries(test_body_constants PRIVATE orbit::orbit)
    add_test(NAME test_body_constants COMMAND test_body_constants WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}")

    add_executable(test_elements tests/test_elements.cpp)
    target_compile_options(test_elements PRIVATE -Wall -Wextra)
    target_link_libraries(test_elements PRIVATE orbit::orbit)
    add_test(NAME test_elements COMMAND test_elements WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}")

    add_executable(test_propagator tests/test_propagator.cpp)
    target_compile_options(test_propagator PRIVATE -Wall -Wextra)
    target_link_libraries(test_propagator PRIVATE orbit::orbit)
    add_test(NAME test_propagator COMMAND test_propagator WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}")

    add_executable(test_two_body tests/test_two_body.cpp)
    target_compile_options(test_two_body PRIVATE -Wall -Wextra)
    target_include_directories(test_two_body SYSTEM PRIVATE "${CSPICE_INCLUDE_DIR}")
    target_link_libraries(test_two_body PRIVATE orbit::orbit "${CSPICE_LIBRARY}")
    add_test(NAME test_two_body COMMAND test_two_body WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}")
endif()
