// =============================================================================
// File: include/ibm_thermal/boundary_conditions.hpp
// Description: Boundary condition specifications (Dirichlet, Neumann, Robin)
//              for the four edges of the 2D rectangular background domain.
// =============================================================================

#ifndef IBM_THERMAL_BOUNDARY_CONDITIONS_HPP
#define IBM_THERMAL_BOUNDARY_CONDITIONS_HPP

#include <array>
#include <cmath>
#include <stdexcept>
#include <utility>

#include "ibm_thermal/types.hpp"

namespace ibm_thermal {

/**
 * @brief Specification of a boundary condition on a single domain edge.
 *
 * Mathematical Forms:
 *   - Dirichlet: T(x, y) = value(x, y)
 *   - Neumann:   -k * (dT/dn)(x, y) = value(x, y)  (outward heat flux q_n)
 *   - Robin:     -k * (dT/dn)(x, y) = robin_h * (T(x, y) - value(x, y))
 *                where robin_h > 0 is the convective heat transfer coefficient
 *                and value(x, y) is the ambient fluid temperature T_inf(x, y).
 */
struct EdgeBoundaryCondition {
  BCType type = BCType::Dirichlet;
  ScalarField2D value = [](double, double) { return 0.0; };
  double robin_h = 0.0;  ///< Convective coefficient h > 0 (Robin BC only).

  /**
   * @brief Creates a Dirichlet (prescribed temperature) boundary condition.
   *
   * Args:
   *   temp_func: Prescribed temperature field g_D(x, y).
   *
   * Returns:
   *   Configured EdgeBoundaryCondition with BCType::Dirichlet.
   */
  static EdgeBoundaryCondition dirichlet(ScalarField2D temp_func) {
    EdgeBoundaryCondition bc;
    bc.type = BCType::Dirichlet;
    bc.value = std::move(temp_func);
    return bc;
  }

  /**
   * @brief Creates a constant Dirichlet boundary condition T = constant_temp.
   *
   * Args:
   *   constant_temp: Constant prescribed temperature.
   *
   * Returns:
   *   Configured EdgeBoundaryCondition with BCType::Dirichlet.
   */
  static EdgeBoundaryCondition dirichletConst(double constant_temp) {
    return dirichlet([constant_temp](double, double) { return constant_temp; });
  }

  /**
   * @brief Creates a Neumann (prescribed outward heat flux) boundary condition.
   *
   * Args:
   *   flux_func: Prescribed outward normal heat flux q_n(x, y) = -k dT/dn.
   *     Use 0.0 for an adiabatic (insulated) wall.
   *
   * Returns:
   *   Configured EdgeBoundaryCondition with BCType::Neumann.
   */
  static EdgeBoundaryCondition neumann(ScalarField2D flux_func) {
    EdgeBoundaryCondition bc;
    bc.type = BCType::Neumann;
    bc.value = std::move(flux_func);
    return bc;
  }

  /**
   * @brief Creates an insulated (adiabatic) Neumann boundary condition q_n = 0.
   *
   * Returns:
   *   Configured EdgeBoundaryCondition with BCType::Neumann and zero flux.
   */
  static EdgeBoundaryCondition adiabatic() {
    return neumann([](double, double) { return 0.0; });
  }

  /**
   * @brief Creates a Robin (convective) boundary condition.
   *
   * Args:
   *   h: Convective heat transfer coefficient (must be > 0).
   *   t_inf_func: Ambient temperature field T_inf(x, y).
   *
   * Returns:
   *   Configured EdgeBoundaryCondition with BCType::Robin.
   *
   * Throws:
   *   std::invalid_argument: If h <= 0.
   */
  static EdgeBoundaryCondition robin(double h, ScalarField2D t_inf_func) {
    if (!std::isfinite(h) || h <= 0.0) {
      throw std::invalid_argument(
          "EdgeBoundaryCondition::robin: convective coefficient h must be finite and > 0.");
    }
    EdgeBoundaryCondition bc;
    bc.type = BCType::Robin;
    bc.robin_h = h;
    bc.value = std::move(t_inf_func);
    return bc;
  }
};

/**
 * @brief Complete boundary condition set for all 4 edges of the rectangular domain.
 */
struct BoundaryConditionSet {
  std::array<EdgeBoundaryCondition, 4> edges = {
      EdgeBoundaryCondition::dirichletConst(0.0),  // South
      EdgeBoundaryCondition::dirichletConst(0.0),  // East
      EdgeBoundaryCondition::dirichletConst(0.0),  // North
      EdgeBoundaryCondition::dirichletConst(0.0)   // West
  };

  /**
   * @brief Assigns a boundary condition to a specific domain edge.
   *
   * Args:
   *   edge: Target boundary edge (South, East, North, or West).
   *   bc: Boundary condition specification.
   */
  void set(BoundaryEdge edge, EdgeBoundaryCondition bc) {
    edges[static_cast<int>(edge)] = std::move(bc);
  }

  /**
   * @brief Assigns the same Dirichlet function to all four domain edges.
   *
   * Args:
   *   temp_func: Prescribed boundary temperature g_D(x, y).
   */
  void setAllDirichlet(const ScalarField2D& temp_func) {
    for (auto& e : edges) {
      e = EdgeBoundaryCondition::dirichlet(temp_func);
    }
  }

  /// Accesses the boundary condition assigned to a given edge.
  const EdgeBoundaryCondition& get(BoundaryEdge edge) const {
    return edges[static_cast<int>(edge)];
  }
};

}  // namespace ibm_thermal

#endif  // IBM_THERMAL_BOUNDARY_CONDITIONS_HPP
