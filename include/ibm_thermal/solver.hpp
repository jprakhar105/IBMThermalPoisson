// =============================================================================
// File: include/ibm_thermal/solver.hpp
// Description: High-level ThermalPoissonSolver facade, simulation configuration,
//              results container, and exact analytical benchmark solutions.
// =============================================================================

#ifndef IBM_THERMAL_SOLVER_HPP
#define IBM_THERMAL_SOLVER_HPP

#include <optional>
#include <vector>

#include "ibm_thermal/assembler.hpp"
#include "ibm_thermal/boundary_conditions.hpp"
#include "ibm_thermal/geometry.hpp"
#include "ibm_thermal/linear_solver.hpp"
#include "ibm_thermal/mesh.hpp"
#include "ibm_thermal/types.hpp"

namespace ibm_thermal {

/**
 * @brief Complete configuration for a 2D IBM Thermal Poisson simulation.
 */
struct SimulationConfig {
  // Background rectangular domain [x_min, x_max] x [y_min, y_max].
  double x_min = -1.0;
  double x_max = 1.0;
  double y_min = -1.0;
  double y_max = 1.0;

  // Mesh discretization.
  int nx = 40;
  int ny = 40;
  ElementType element_type = ElementType::Q2;

  // Immersed geometry (nullptr => homogeneous domain with k_outer).
  GeometryPtr geometry = std::make_shared<CircleGeometry>(0.0, 0.0, 0.5);

  // Material, IBM interface, and volumetric source parameters.
  AssemblyConfig assembly;

  // Boundary conditions on the 4 domain edges.
  BoundaryConditionSet bcs;

  // Linear solver settings (PCG-SSOR by default).
  LinearSolverConfig linear_solver;

  // Optional exact analytical solution for error quantification.
  ScalarField2D exact_solution = nullptr;
};

/**
 * @brief Full output of a ThermalPoissonSolver::solve() run.
 */
struct SimulationResult {
  Mesh2D mesh;
  std::vector<double> temperature;  ///< Computed nodal temperature T_h.
  std::vector<double> node_sdf;     ///< Nodal signed distance d(x_i).
  std::vector<double> node_phi;     ///< Nodal phase fraction phi(x_i).
  std::vector<double> node_k;       ///< Nodal effective conductivity k(x_i).

  // Optional analytical comparison fields (populated if exact_solution is set).
  std::vector<double> exact_temperature;
  std::vector<double> absolute_error;
  std::optional<double> relative_l2_error;
  std::optional<double> max_abs_error;

  double assembly_time_ms = 0.0;
  LinearSolverStats solver_stats;
  int matrix_nnz = 0;
};

/**
 * @brief High-level facade for solving 2D Immersed Boundary thermal Poisson problems.
 */
class ThermalPoissonSolver {
 public:
  /**
   * @brief Runs the complete pipeline: mesh -> IBM assembly -> linear solve -> error analysis.
   *
   * Args:
   *   config: Full simulation configuration struct.
   *
   * Returns:
   *   SimulationResult containing the mesh, nodal fields, solver statistics,
   *   and error norms (when an analytical solution is provided).
   */
  static SimulationResult solve(const SimulationConfig& config);
};

// =============================================================================
// Analytical Benchmark Solutions
// =============================================================================

/**
 * @brief Exact analytical solution for a circular inclusion in a uniform heat flux.
 *
 * Mathematical Background:
 *   Solves -div(k grad T) = 0 with a circular inclusion of radius R centered at
 *   (cx, cy) having conductivity k1 inside (r < R) and k2 outside (r >= R):
 *     T(x, y) = dx                        for r < R
 *     T(x, y) = a * dx + b * dx / r^2     for r >= R
 *   where dx = x - cx, r = hypot(x - cx, y - cy),
 *     a = (k1 + k2) / (2 * k2),  b = R^2 * (k2 - k1) / (2 * k2).
 *   Both T and normal heat flux k * dT/dr are continuous across r = R.
 *
 * Args:
 *   cx: Inclusion center x-coordinate.
 *   cy: Inclusion center y-coordinate.
 *   radius: Inclusion radius R > 0.
 *   k_inner: Inner conductivity k1 > 0.
 *   k_outer: Outer conductivity k2 > 0.
 *
 * Returns:
 *   ScalarField2D callable evaluating the exact temperature T(x, y).
 */
ScalarField2D makeCircularInclusionExactSolution(double cx, double cy,
                                                 double radius, double k_inner,
                                                 double k_outer);

/**
 * @brief Exact analytical solution for a homogeneous 2D manufactured Poisson test.
 *
 * Mathematical Background:
 *   T_exact(x, y) = sin(pi * x) * sin(pi * y) with uniform conductivity k,
 *   corresponding to volumetric source f(x, y) = 2 * k * pi^2 * sin(pi*x) * sin(pi*y).
 *   Useful for verifying optimal O(h^{p+1}) L2 convergence of Q1/P1 (p=1) and
 *   Q2/P2 (p=2) elements independently of immersed interface regularization.
 *
 * Returns:
 *   ScalarField2D callable for T_exact(x, y).
 */
ScalarField2D makeManufacturedSinExactSolution();

/**
 * @brief Matching volumetric heat source f(x, y) for makeManufacturedSinExactSolution().
 *
 * Args:
 *   k: Uniform thermal conductivity.
 *
 * Returns:
 *   ScalarField2D callable for f(x, y) = 2 * k * pi^2 * sin(pi*x) * sin(pi*y).
 */
ScalarField2D makeManufacturedSinSource(double k);

}  // namespace ibm_thermal

#endif  // IBM_THERMAL_SOLVER_HPP
