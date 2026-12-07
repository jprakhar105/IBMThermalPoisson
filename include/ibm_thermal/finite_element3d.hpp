// =============================================================================
// File: include/ibm_thermal/finite_element3d.hpp
// Description: Reference 3D Lagrange shape functions, natural-coordinate
//              gradients, and 3D Gauss-Legendre / Keast tetrahedral quadrature
//              rules for H1 (8-node hex), H2 (27-node hex), and T1 (4-node tet).
// =============================================================================

#ifndef IBM_THERMAL_FINITE_ELEMENT3D_HPP
#define IBM_THERMAL_FINITE_ELEMENT3D_HPP

#include <array>
#include <vector>

#include "ibm_thermal/types.hpp"

namespace ibm_thermal {

/**
 * @brief Single quadrature sample point in 3D reference coordinates (xi, eta, zeta).
 */
struct QuadraturePoint3D {
  double xi;      ///< First reference coordinate.
  double eta;     ///< Second reference coordinate.
  double zeta;    ///< Third reference coordinate.
  double weight;  ///< 3D quadrature integration weight.
};

/**
 * @brief Evaluated 3D shape functions and their reference-coordinate gradients.
 */
struct ShapeEval3D {
  std::vector<double> N;                  ///< Shape values N_a(xi, eta, zeta).
  std::vector<std::array<double, 3>> dN;  ///< Gradients [dN/dxi, dN/deta, dN/dzeta].
};

/**
 * @brief Canonical VTK_TRIQUADRATIC_HEXAHEDRON (27-node) local lattice offsets.
 *
 * Each entry {sx, sy, sz} in {-1, 0, +1}^3 specifies the reference position of
 * local node a (0..26) in VTK ordering:
 *   0..7:   corners
 *   8..19:  mid-edges
 *   20..25: face centers (-x, +x, -y, +y, -z, +z)
 *   26:     body center (0, 0, 0)
 * Shared by Mesh3D (connectivity) and evaluateShape3D (shape functions) to
 * guarantee exact structural consistency.
 */
inline constexpr std::array<std::array<int, 3>, 27> kHex27NodeOffsets = {{
    // Corners 0..7
    {-1, -1, -1}, { 1, -1, -1}, { 1,  1, -1}, {-1,  1, -1},
    {-1, -1,  1}, { 1, -1,  1}, { 1,  1,  1}, {-1,  1,  1},
    // Bottom face mid-edges 8..11
    { 0, -1, -1}, { 1,  0, -1}, { 0,  1, -1}, {-1,  0, -1},
    // Top face mid-edges 12..15
    { 0, -1,  1}, { 1,  0,  1}, { 0,  1,  1}, {-1,  0,  1},
    // Vertical mid-edges 16..19
    {-1, -1,  0}, { 1, -1,  0}, { 1,  1,  0}, {-1,  1,  0},
    // Face centers 20..25 (-x, +x, -y, +y, -z, +z)
    {-1,  0,  0}, { 1,  0,  0}, { 0, -1,  0},
    { 0,  1,  0}, { 0,  0, -1}, { 0,  0,  1},
    // Body center 26
    { 0,  0,  0}
}};

/**
 * @brief Evaluates 3D Lagrange shape functions and gradients on the reference element.
 *
 * Mathematical Background:
 *   - H1/H2 hexahedra live on [-1, 1]^3 with tensor-product Lagrange polynomials.
 *   - T1 tetrahedra live on the unit simplex
 *     {(xi, eta, zeta) : xi, eta, zeta >= 0, xi + eta + zeta <= 1}.
 *   All shape functions satisfy sum_a N_a = 1 and sum_a grad N_a = 0.
 *
 * Args:
 *   type: 3D finite element type (H1, H2, or T1).
 *   xi: First reference coordinate.
 *   eta: Second reference coordinate.
 *   zeta: Third reference coordinate.
 *
 * Returns:
 *   ShapeEval3D containing N and dN.
 */
ShapeEval3D evaluateShape3D(ElementType3D type, double xi, double eta,
                            double zeta);

/**
 * @brief Returns a 3D quadrature rule tailored to the element type.
 *
 * Mathematical Background:
 *   - H1 / H2: Tensor-product Gauss-Legendre rules (n x n x n on [-1, 1]^3;
 *     weights sum to 8.0). Defaults: 2x2x2 for H1, 3x3x3 for H2.
 *   - T1: Positive-weight symmetric Keast/Hammer rules on the unit tetrahedron
 *     (weights sum to 1/6). Default: 4-point degree-2 rule.
 *
 * Args:
 *   type: 3D finite element type (H1, H2, or T1).
 *   quad_order: Optional quadrature tier (0 = recommended default).
 *
 * Returns:
 *   Vector of 3D quadrature points and weights.
 */
std::vector<QuadraturePoint3D> getQuadratureRule3D(ElementType3D type,
                                                   int quad_order = 0);

}  // namespace ibm_thermal

#endif  // IBM_THERMAL_FINITE_ELEMENT3D_HPP
