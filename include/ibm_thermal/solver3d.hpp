// =============================================================================
// File: include/ibm_thermal/solver3d.hpp
// Description: 3D boundary conditions, weak-form IBM stiffness assembly,
//              ThermalPoissonSolver3D facade, and 3D analytical benchmarks.
// =============================================================================

#ifndef IBM_THERMAL_SOLVER3D_HPP
#define IBM_THERMAL_SOLVER3D_HPP

#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "ibm_thermal/geometry3d.hpp"
#include "ibm_thermal/linear_solver.hpp"
#include "ibm_thermal/mesh3d.hpp"
#include "ibm_thermal/sparse_matrix.hpp"
#include "ibm_thermal/types.hpp"

namespace ibm_thermal {

/**
 * @brief Specification of a boundary condition on a single face of a 3D box.
 *
 * Mathematical Forms:
 *   - Dirichlet: T(x, y, z) = value(x, y, z)
 *   - Neumann:   -k * (dT/dn)(x, y, z) = value(x, y, z)
 *   - Robin:     -k * (dT/dn)(x, y, z) = robin_h * (T - value(x, y, z))
 */
struct FaceBoundaryCondition3D {
  BCType type = BCType::Dirichlet;
  ScalarField3D value = [](double, double, double) { return 0.0; };
  double robin_h = 0.0;

  /**
   * @brief Creates a Dirichlet (prescribed temperature) face condition.
   *
   * Args:
   *   temp_func: Prescribed boundary temperature field g_D(x, y, z).
   *
   * Returns:
   *   Configured FaceBoundaryCondition3D with BCType::Dirichlet.
   */
  static FaceBoundaryCondition3D dirichlet(ScalarField3D temp_func) {
    FaceBoundaryCondition3D bc;
    bc.type = BCType::Dirichlet;
    bc.value = std::move(temp_func);
    return bc;
  }

  /**
   * @brief Creates a constant Dirichlet face condition T = constant_temp.
   *
   * Args:
   *   constant_temp: Constant prescribed face temperature.
   *
   * Returns:
   *   Configured FaceBoundaryCondition3D with BCType::Dirichlet.
   */
  static FaceBoundaryCondition3D dirichletConst(double constant_temp) {
    return dirichlet([constant_temp](double, double, double) {
      return constant_temp;
    });
  }

  /**
   * @brief Creates a Neumann (prescribed outward heat flux) face condition.
   *
   * Args:
   *   flux_func: Outward normal heat flux q_n(x, y, z) = -k dT/dn.
   *
   * Returns:
   *   Configured FaceBoundaryCondition3D with BCType::Neumann.
   */
  static FaceBoundaryCondition3D neumann(ScalarField3D flux_func) {
    FaceBoundaryCondition3D bc;
    bc.type = BCType::Neumann;
    bc.value = std::move(flux_func);
    return bc;
  }

  /**
   * @brief Creates an adiabatic (zero-flux insulated) face condition q_n = 0.
   *
   * Returns:
   *   Configured FaceBoundaryCondition3D with BCType::Neumann.
   */
  static FaceBoundaryCondition3D adiabatic() {
    return neumann([](double, double, double) { return 0.0; });
  }

  /**
   * @brief Creates a Robin (convective Newton cooling) face condition.
   *
   * Args:
   *   h: Convective heat transfer coefficient (must be > 0).
   *   t_inf_func: Ambient fluid temperature field T_inf(x, y, z).
   *
   * Returns:
   *   Configured FaceBoundaryCondition3D with BCType::Robin.
   *
   * Throws:
   *   std::invalid_argument: If h <= 0.
   */
  static FaceBoundaryCondition3D robin(double h, ScalarField3D t_inf_func) {
    if (!std::isfinite(h) || h <= 0.0) {
      throw std::invalid_argument(
          "FaceBoundaryCondition3D::robin: convective coefficient h must be finite and > 0.");
    }
    FaceBoundaryCondition3D bc;
    bc.type = BCType::Robin;
    bc.robin_h = h;
    bc.value = std::move(t_inf_func);
    return bc;
  }
};

/**
 * @brief Boundary condition set for all 6 faces of the 3D rectangular domain.
 */
struct BoundaryConditionSet3D {
  std::array<FaceBoundaryCondition3D, 6> faces = {
      FaceBoundaryCondition3D::dirichletConst(0.0),  // XMin
      FaceBoundaryCondition3D::dirichletConst(0.0),  // XMax
      FaceBoundaryCondition3D::dirichletConst(0.0),  // YMin
      FaceBoundaryCondition3D::dirichletConst(0.0),  // YMax
      FaceBoundaryCondition3D::dirichletConst(0.0),  // ZMin
      FaceBoundaryCondition3D::dirichletConst(0.0)   // ZMax
  };

  /**
   * @brief Assigns a boundary condition to one of the 6 box faces.
   *
   * Args:
   *   face: Target face (XMin, XMax, YMin, YMax, ZMin, or ZMax).
   *   bc: Boundary condition specification.
   */
  void set(BoundaryFace3D face, FaceBoundaryCondition3D bc) {
    faces[static_cast<int>(face)] = std::move(bc);
  }

  /**
   * @brief Applies the same Dirichlet temperature field to all 6 domain faces.
   *
   * Args:
   *   temp_func: Prescribed temperature function g_D(x, y, z).
   */
  void setAllDirichlet(const ScalarField3D& temp_func) {
    for (auto& f : faces) {
      f = FaceBoundaryCondition3D::dirichlet(temp_func);
    }
  }

  /// Accesses the boundary condition assigned to a given face.
  const FaceBoundaryCondition3D& get(BoundaryFace3D face) const {
    return faces[static_cast<int>(face)];
  }
};

/**
 * @brief Material, IBM interface, and source settings for 3D assembly.
 */
struct AssemblyConfig3D {
  double k_inner = 1.0;
  double k_outer = 10.0;
  InterfaceModel interface_model = InterfaceModel::SharpGaussPoint;
  ConductivityBlending blending = ConductivityBlending::Arithmetic;
  double interface_width_factor = 1.5;
  int quadrature_order = 0;  ///< 0 = recommended default per element type.
  ScalarField3D heat_source = [](double, double, double) { return 0.0; };
  bool enforce_body_temperature = false;  ///< If true, pins immersed body to body_temperature via IBM penalty.
  double body_temperature = 100.0;        ///< Target solid temperature when enforced.
};

/**
 * @brief Full configuration for a 3D IBM Thermal Poisson simulation.
 */
struct SimulationConfig3D {
  double x_min = -1.0, x_max = 1.0;
  double y_min = -1.0, y_max = 1.0;
  double z_min = -1.0, z_max = 1.0;

  int nx = 12, ny = 12, nz = 12;
  ElementType3D element_type = ElementType3D::H1;

  Geometry3DPtr geometry = std::make_shared<SphereGeometry3D>(0.0, 0.0, 0.0, 0.5);
  AssemblyConfig3D assembly;
  BoundaryConditionSet3D bcs;
  LinearSolverConfig linear_solver;
  ScalarField3D exact_solution = nullptr;
};

/**
 * @brief Full output of a 3D ThermalPoissonSolver3D::solve() run.
 */
struct SimulationResult3D {
  Mesh3D mesh;
  std::vector<double> temperature;
  std::vector<double> node_sdf;
  std::vector<double> node_phi;
  std::vector<double> node_k;

  std::vector<double> exact_temperature;
  std::vector<double> absolute_error;
  std::optional<double> relative_l2_error;
  std::optional<double> max_abs_error;

  double assembly_time_ms = 0.0;
  LinearSolverStats solver_stats;
  int matrix_nnz = 0;
};

/**
 * @brief High-level facade for solving 3D Immersed Boundary thermal Poisson problems.
 */
class ThermalPoissonSolver3D {
 public:
  /**
   * @brief Runs the complete 3D pipeline: mesh -> IBM assembly -> PCG/BiCGSTAB -> error norms.
   *
   * Args:
   *   config: Complete 3D simulation configuration.
   *
   * Returns:
   *   SimulationResult3D containing the 3D mesh, nodal fields, solver statistics,
   *   and error metrics (when an exact solution is provided).
   */
  static SimulationResult3D solve(const SimulationConfig3D& config);
};

// =============================================================================
// 3D Analytical Benchmark Solutions
// =============================================================================

/**
 * @brief Exact 3D analytical solution for a spherical inclusion in a uniform heat flux.
 *
 * Mathematical Background:
 *   Solves -div(k grad T) = 0 in R^3 for a sphere of radius R centered at
 *   (cx, cy, cz) with conductivity k1 inside (r < R) and k2 outside (r >= R):
 *     T(x, y, z) = dx                       for r < R
 *     T(x, y, z) = a * dx + b * dx / r^3    for r >= R
 *   where dx = x - cx, r = ||x - c||_2,
 *     a = (k1 + 2*k2) / (3*k2),  b = R^3 * (k2 - k1) / (3*k2).
 *   Both T and normal heat flux k * dT/dr are continuous across r = R.
 *
 * Args:
 *   cx, cy, cz: Sphere center coordinates.
 *   radius: Sphere radius R > 0.
 *   k_inner: Inner thermal conductivity k1 > 0.
 *   k_outer: Outer thermal conductivity k2 > 0.
 *
 * Returns:
 *   ScalarField3D callable evaluating exact 3D temperature T(x, y, z).
 */
ScalarField3D makeSphericalInclusionExactSolution(double cx, double cy,
                                                  double cz, double radius,
                                                  double k_inner,
                                                  double k_outer);

/**
 * @brief Exact 3D manufactured solution T = sin(pi*x)*sin(pi*y)*sin(pi*z).
 */
ScalarField3D makeManufacturedSinExactSolution3D();

/**
 * @brief Matching volumetric source f = 3*k*pi^2 * sin(pi*x)*sin(pi*y)*sin(pi*z).
 */
ScalarField3D makeManufacturedSinSource3D(double k);

}  // namespace ibm_thermal

#endif  // IBM_THERMAL_SOLVER3D_HPP
