cmake_minimum_required(VERSION 3.16)
project(IBMThermalPoisson
  VERSION 2.0.0
  DESCRIPTION "2D Immersed Boundary Method Thermal Poisson Finite Element Solver"
  LANGUAGES CXX
)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(IBM_THERMAL_BUILD_TESTS "Build the C++ unit & verification test suite" ON)
option(IBM_THERMAL_BUILD_EXAMPLES "Build C++ API examples" ON)

# =============================================================================
# Core Reusable Static Library: ibm_thermal
# =============================================================================
add_library(ibm_thermal STATIC
  src/geometry.cpp
  src/geometry3d.cpp
  src/mesh.cpp
  src/mesh3d.cpp
  src/finite_element.cpp
  src/finite_element3d.cpp
  src/sparse_matrix.cpp
  src/linear_solver.cpp
  src/assembler.cpp
  src/solver.cpp
  src/solver3d.cpp
  src/io.cpp
)

target_include_directories(ibm_thermal
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

if(MSVC)
  target_compile_options(ibm_thermal PRIVATE /W4 /O2)
else()
  target_compile_options(ibm_thermal PRIVATE -Wall -Wextra -Wpedantic -O3)
endif()

if(WIN32)
  target_link_libraries(ibm_thermal PUBLIC psapi)
endif()

# =============================================================================
# CLI Executable: ibm_thermal_cli
# =============================================================================
add_executable(ibm_thermal_cli src/main.cpp)
target_link_libraries(ibm_thermal_cli PRIVATE ibm_thermal)

# =============================================================================
# Optional Examples
# =============================================================================
if(IBM_THERMAL_BUILD_EXAMPLES)
  add_executable(custom_csg_example examples/custom_csg_example.cpp)
  target_link_libraries(custom_csg_example PRIVATE ibm_thermal)
endif()

# =============================================================================
# Optional Unit & Convergence Tests (CTest)
# =============================================================================
if(IBM_THERMAL_BUILD_TESTS)
  enable_testing()
  add_executable(ibm_thermal_tests tests/test_suite.cpp)
  target_link_libraries(ibm_thermal_tests PRIVATE ibm_thermal)
  add_test(NAME IBMThermalUnitAndConvergenceTests COMMAND ibm_thermal_tests)

  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(Python3_Interpreter_FOUND)
    add_test(
      NAME IBMThermalCLIAndServerTests
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_cli_and_server.py $<TARGET_FILE:ibm_thermal_cli>
    )
  endif()
endif()
