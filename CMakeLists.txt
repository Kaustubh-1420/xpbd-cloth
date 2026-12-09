cmake_minimum_required(VERSION 3.24)
project(xpbd_cloth VERSION 0.1.0 LANGUAGES CXX)

# Default to an optimised build with debug info unless told otherwise.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "" FORCE)
endif()

# Warnings as a reusable "interface" target: anything that links it inherits the flags.
add_library(xpbd_warnings INTERFACE)
target_compile_options(xpbd_warnings INTERFACE -Wall -Wextra -Wpedantic -Wshadow -Wconversion)

# The solver library. Header-only for now; becomes a real library once src/ has files.
add_library(xpbd INTERFACE)
add_library(xpbd::xpbd ALIAS xpbd)
target_include_directories(xpbd INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)
target_compile_features(xpbd INTERFACE cxx_std_20)

# Tests only when this is the top-level project, not when another project imports us.
if(PROJECT_IS_TOP_LEVEL)
  enable_testing()

  add_library(doctest INTERFACE)
  target_include_directories(doctest SYSTEM INTERFACE third_party/doctest)

  add_executable(xpbd_tests tests/main.cpp tests/test_smoke.cpp tests/test_hooke.cpp
                            tests/test_cloth.cpp tests/test_ground.cpp tests/test_energy.cpp
                            tests/test_bending.cpp tests/test_calibration.cpp
                            tests/test_static.cpp tests/test_residual.cpp
                            tests/test_solver.cpp)
  target_link_libraries(xpbd_tests PRIVATE xpbd::xpbd doctest xpbd_warnings)
  add_test(NAME xpbd_tests COMMAND xpbd_tests)

  add_executable(xpbd_hang apps/hang.cpp)
  target_link_libraries(xpbd_hang PRIVATE xpbd::xpbd xpbd_warnings)

  add_executable(xpbd_drop apps/drop.cpp)
  target_link_libraries(xpbd_drop PRIVATE xpbd::xpbd xpbd_warnings)

  add_executable(xpbd_energy apps/energy.cpp)
  target_link_libraries(xpbd_energy PRIVATE xpbd::xpbd xpbd_warnings)

  add_executable(xpbd_bending_figure apps/bending_figure.cpp)
  target_link_libraries(xpbd_bending_figure PRIVATE xpbd::xpbd xpbd_warnings)

  add_executable(xpbd_solver_cost apps/solver_cost.cpp)
  target_link_libraries(xpbd_solver_cost PRIVATE xpbd::xpbd xpbd_warnings)

  add_executable(xpbd_timing apps/timing.cpp)
  target_link_libraries(xpbd_timing PRIVATE xpbd::xpbd xpbd_warnings)

  add_executable(xpbd_stability apps/stability.cpp)
  target_link_libraries(xpbd_stability PRIVATE xpbd::xpbd xpbd_warnings)

  add_executable(xpbd_residual apps/residual.cpp)
  target_link_libraries(xpbd_residual PRIVATE xpbd::xpbd xpbd_warnings)

  add_executable(xpbd_width_sweep apps/width_sweep.cpp)
  target_link_libraries(xpbd_width_sweep PRIVATE xpbd::xpbd xpbd_warnings)
endif()
