// =============================================================================
// File: include/ibm_thermal/finite_element.hpp
// Description: Reference element Lagrange shape functions, natural-coordinate
//              gradients, and Gauss-Legendre / Dunavant quadrature rules for
//              1D boundary edges and 2D Q1, Q2, P1, P2 elements.
// =============================================================================

#ifndef IBM_THERMAL_FINITE_ELEMENT_HPP
#define IBM_THERMAL_FINITE_ELEMENT_HPP

#include <array>
#include <vector>

#include "ibm_thermal/types.hpp"

namespace ibm_thermal {

/**
 * @brief Single quadrature sample point in 2D reference coordinates (xi, eta).
 */
struct QuadraturePoint2D {
  double xi;      ///< First reference coordinate.
  double eta;     ///< Second reference coordinate.
  double weight;  ///< Quadrature integration weight.
};

/**
 * @brief Single quadrature sample point in 1D reference coordinate xi in [-1, 1].
 */
struct QuadraturePoint1D {
  double xi;      ///< Reference coordinate in [-1, 1].
  double weight;  ///< Quadrature integration weight.
};

/**
 * @brief Evaluated 2D shape functions and their reference-coordinate gradients.
 */
struct ShapeEval2D {
  std::vector<double> N;                     ///< Shape function values N_a(xi, eta).
  std::vector<std::array<double, 2>> dN;     ///< Reference gradients [dN_a/dxi, dN_a/deta].
};

/**
 * @brief Evaluates 2D Lagrange shape functions and derivatives on the reference element.
 *
 * Mathematical Background:
 *   - For Q1/Q2 quadrilaterals, the reference domain is [-1, 1] x [-1, 1].
 *   - For P1/P2 triangles, the reference domain is the unit simplex
 *     {(xi, eta) : xi >= 0, eta >= 0, xi + eta <= 1} with barycentric coordinates
 *     lambda_0 = 1 - xi - eta, lambda_1 = xi, lambda_2 = eta.
 *   All shape functions satisfy the Kronecker delta property N_a(xi_b) = delta_{ab}
 *   and partition of unity sum_a N_a(xi, eta) = 1.
 *
 * Args:
 *   type: Finite element family and polynomial order (Q1, Q2, P1, or P2).
 *   xi: First reference coordinate.
 *   eta: Second reference coordinate.
 *
 * Returns:
 *   ShapeEval2D containing N and dN of length equal to nodesPerElement(type).
 */
ShapeEval2D evaluateShape2D(ElementType type, double xi, double eta);

/**
 * @brief Evaluates 1D Lagrange shape functions and derivatives on [-1, 1].
 *
 * Used for boundary line integrals (Neumann heat flux and Robin convection BCs).
 *   - order == 1: 2-node linear edge [start, end].
 *   - order == 2: 3-node quadratic edge [start, midpoint, end].
 *
 * Args:
 *   order: Polynomial order (1 or 2).
 *   xi: Reference coordinate in [-1, 1].
 *   N: Output vector of shape function values.
 *   dNdxi: Output vector of derivatives dN/dxi.
 *
 * Throws:
 *   std::invalid_argument: If order is not 1 or 2.
 */
void evaluateShape1D(int order, double xi, std::vector<double>& N,
                     std::vector<double>& dNdxi);

/**
 * @brief Returns a 1D Gauss-Legendre quadrature rule on [-1, 1].
 *
 * Args:
 *   num_points: Number of quadrature points (supported: 1, 2, 3, 4, 5).
 *
 * Returns:
 *   Vector of 1D quadrature points and weights exact for polynomials of degree
 *   up to 2 * num_points - 1.
 *
 * Throws:
 *   std::invalid_argument: If num_points is outside [1, 5].
 */
std::vector<QuadraturePoint1D> getGaussLegendre1D(int num_points);

/**
 * @brief Returns a 2D quadrature rule tailored to the element type and order.
 *
 * Mathematical Background:
 *   For immersed boundary problems with spatially varying conductivity k(x),
 *   higher-order quadrature is essential to resolve conductivity transitions
 *   within cut elements accurately:
 *   - Quadrilaterals (Q1/Q2): Tensor-product Gauss-Legendre rules (2x2 up to 5x5).
 *   - Triangles (P1/P2): Symmetric Dunavant rules with strictly positive weights
 *     (1-pt deg 1, 3-pt deg 2, 6-pt deg 4, 7-pt deg 5).
 *
 * Args:
 *   type: Finite element type (Q1, Q2, P1, or P2).
 *   quad_order: Requested quadrature order parameter:
 *     - For quads: number of 1D Gauss points per axis (clamped/validated 2..5;
 *       pass 0 for recommended default: 3 for Q1, 4 for Q2).
 *     - For triangles: degree tier (1, 2, 4, 5; pass 0 for recommended default:
 *       3-pt for P1, 6-pt for P2).
 *
 * Returns:
 *   Vector of 2D reference quadrature points and weights.
 */
std::vector<QuadraturePoint2D> getQuadratureRule2D(ElementType type,
                                                   int quad_order = 0);

}  // namespace ibm_thermal

#endif  // IBM_THERMAL_FINITE_ELEMENT_HPP
