// =============================================================================
// File: include/ibm_thermal/assembler.hpp
// Description: Finite element weak-form assembly for the 2D heterogeneous
//              thermal Poisson equation -div(k(x) grad T) = f(x) using the
//              Immersed Boundary Method (diffuse or sharp interface).
// =============================================================================

#ifndef IBM_THERMAL_ASSEMBLER_HPP
#define IBM_THERMAL_ASSEMBLER_HPP

#include <vector>

#include "ibm_thermal/boundary_conditions.hpp"
#include "ibm_thermal/geometry.hpp"
#include "ibm_thermal/mesh.hpp"
#include "ibm_thermal/sparse_matrix.hpp"
#include "ibm_thermal/types.hpp"

namespace ibm_thermal {

/**
 * @brief Physical and discretization settings for IBM stiffness assembly.
 */
struct AssemblyConfig {
  double k_inner = 1.0;   ///< Thermal conductivity k1 inside the immersed body (> 0).
  double k_outer = 10.0;  ///< Thermal conductivity k2 in the background matrix (> 0).
  InterfaceModel interface_model = InterfaceModel::SharpGaussPoint;
  ConductivityBlending blending = ConductivityBlending::Arithmetic;
  double interface_width_factor = 2.0;  ///< Half-width eps = factor * h (diffuse models).
  int quadrature_order = 0;  ///< 0 = automatic recommended quadrature order.
  ScalarField2D heat_source = [](double, double) { return 0.0; };  ///< f(x, y).
  bool enforce_body_temperature = false;  ///< If true, pins immersed body to body_temperature via IBM penalty.
  double body_temperature = 100.0;        ///< Target temperature inside the immersed solid when enforced.
};

/**
 * @brief Assembled linear system A * T = b together with IBM nodal diagnostics.
 */
struct AssembledSystem {
  CSRMatrix K;                   ///< Final SPD stiffness matrix in CSR format.
  std::vector<double> F;         ///< Final right-hand-side thermal load vector.
  std::vector<double> node_sdf;  ///< Signed distance d(x_i) evaluated at each node.
  std::vector<double> node_phi;  ///< Phase fraction phi(x_i) in [0, 1] at each node.
  std::vector<double> node_k;    ///< Effective conductivity k(x_i) at each node.
  double assembly_time_ms = 0.0; ///< Wall-clock assembly duration in milliseconds.
};

/**
 * @brief Assembles the global FEM stiffness matrix K and load vector F.
 *
 * Mathematical Background:
 *   Weak formulation of the penalized heterogeneous thermal Poisson equation
 *   -div(k(x) grad T) + gamma * phi(x) * (T - T_body) = f(x) on Omega with
 *   boundary partition partial Omega = Gamma_D U Gamma_N U Gamma_R:
 *     Find T in H^1(Omega) with T|_{Gamma_D} = g_D such that for all v in H^1_0:
 *       int_Omega k(x) (grad v . grad T) dOmega
 *         + int_Omega gamma * phi(x) * v * T dOmega
 *         + int_{Gamma_R} h v T dGamma
 *         = int_Omega v (f + gamma * phi(x) * T_body) dOmega
 *           - int_{Gamma_N} v q_n dGamma
 *           + int_{Gamma_R} h v T_inf dGamma.
 *
 *   For linear elements (Q1, P1), the volume-penalization mass term is row-sum
 *   lumped onto the diagonal (delta_{ij} * gamma * phi * N_i) to preserve the
 *   discrete maximum principle and eliminate overshoot above T_body; quadratic
 *   elements (Q2, P2) retain the consistent mass form (gamma * phi * N_i * N_j).
 *
 *   For DiffuseCosine / DiffuseTanh models, nodal phase fractions phi_a are
 *   computed from the geometry SDF and interpolated to Gauss points via the
 *   element shape functions phi(xi, eta) = sum_a N_a(xi, eta) * phi_a.
 *   For SharpGaussPoint, the SDF is queried directly at each mapped physical
 *   Gauss point (x_gp, y_gp). For SharpElementWise, conductivity and phase are
 *   constant per element based on the element centroid SDF.
 *
 *   Dirichlet boundary conditions are enforced via O(nnz) symmetric elimination
 *   so that K remains strictly Symmetric Positive Definite (SPD).
 *
 * Args:
 *   mesh: Structured 2D finite element mesh (Q1, Q2, P1, or P2).
 *   geometry: Immersed 2D geometry (may be nullptr for homogeneous k_outer).
 *   bcs: Boundary condition set for South, East, North, and West edges.
 *   config: Material conductivities, IBM model, blending, quadrature, and source.
 *
 * Returns:
 *   AssembledSystem containing CSR matrix K, RHS vector F, and nodal fields.
 *
 * Throws:
 *   std::invalid_argument: If k_inner, k_outer, or interface_width_factor are
 *     non-finite or <= 0, or if body_temperature is non-finite.
 *   std::runtime_error: If a non-positive element Jacobian determinant is found.
 */
AssembledSystem assembleThermalSystem(const Mesh2D& mesh,
                                      const GeometryPtr& geometry,
                                      const BoundaryConditionSet& bcs,
                                      const AssemblyConfig& config);

}  // namespace ibm_thermal

#endif  // IBM_THERMAL_ASSEMBLER_HPP
