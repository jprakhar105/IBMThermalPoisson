// =============================================================================
// File: include/ibm_thermal/types.hpp
// Description: Core enumerations, physical constants, and configuration
//              structures for the 2D Immersed Boundary Thermal Poisson Solver.
// =============================================================================

#ifndef IBM_THERMAL_TYPES_HPP
#define IBM_THERMAL_TYPES_HPP

#include <array>
#include <functional>
#include <string>

namespace ibm_thermal {

/// Mathematical constant pi to double precision.
inline constexpr double kPi = 3.14159265358979323846;

/// 2D Cartesian coordinate point (x, y).
using Point2D = std::array<double, 2>;

/// 3D Cartesian coordinate point (x, y, z).
using Point3D = std::array<double, 3>;

/// Scalar spatial field function f(x, y) -> double.
using ScalarField2D = std::function<double(double, double)>;

/// Scalar spatial field function f(x, y, z) -> double.
using ScalarField3D = std::function<double(double, double, double)>;

/**
 * @brief Supported 2D finite element discretizations.
 *
 * The library supports both quadrilateral (Lagrange tensor-product) and
 * triangular (simplex) Lagrange finite elements of linear (p=1) and
 * quadratic (p=2) polynomial order:
 * - Q1: 4-node bilinear quadrilateral (O(h^2) L2 convergence for smooth T).
 * - Q2: 9-node biquadratic quadrilateral (O(h^3) L2 convergence for smooth T).
 * - P1: 3-node linear triangle (O(h^2) L2 convergence).
 * - P2: 6-node quadratic triangle (O(h^3) L2 convergence).
 */
enum class ElementType {
  Q1,  ///< 4-node bilinear quadrilateral (VTK_QUAD = 9).
  Q2,  ///< 9-node biquadratic quadrilateral (VTK_BIQUADRATIC_QUAD = 28).
  P1,  ///< 3-node linear triangle (VTK_TRIANGLE = 5).
  P2   ///< 6-node quadratic triangle (VTK_QUADRATIC_TRIANGLE = 22).
};

/**
 * @brief Immersed Boundary interface representation models.
 *
 * Controls how the phase indicator phi(x) in [0, 1] is evaluated from the
 * geometry's signed distance function d(x) (negative inside the immersed body,
 * positive in the surrounding matrix):
 * - DiffuseCosine: C^1-smooth trigonometric Heaviside over [-eps, +eps]:
 *     phi(d) = 0.5 * (1 - d/eps - (1/pi)*sin(pi*d/eps)) for |d| <= eps.
 * - DiffuseTanh: C^inf-smooth hyperbolic tangent profile:
 *     phi(d) = 0.5 * (1 - tanh(2*d / eps)).
 * - SharpGaussPoint: Sharp step function evaluated directly at each quadrature
 *   point (phi = 1 if d < 0 else 0), avoiding nodal interpolation smearing.
 * - SharpElementWise: Piecewise-constant phase assigned per element based on
 *   the signed distance at the element centroid.
 */
enum class InterfaceModel {
  DiffuseCosine,    ///< Cosine-regularized Heaviside interpolated from nodes.
  DiffuseTanh,      ///< Hyperbolic-tangent diffuse interface interpolated from nodes.
  SharpGaussPoint,  ///< Exact sharp interface sampled directly at Gauss points.
  SharpElementWise  ///< Piecewise-constant conductivity assigned per element centroid.
};

/**
 * @brief Effective thermal conductivity blending rule across the interface.
 *
 * Given inner (immersed body) conductivity k1 and outer (matrix) conductivity k2
 * with phase fraction phi in [0, 1] (phi = 1 inside body, phi = 0 outside):
 * - Arithmetic (parallel thermal circuit / Voigt bound):
 *     k_eff(phi) = phi * k1 + (1 - phi) * k2.
 * - Harmonic (series thermal circuit / Reuss bound):
 *     k_eff(phi) = 1 / (phi / k1 + (1 - phi) / k2).
 *
 * Note: Harmonic averaging is physically superior for heat flux normal to
 * high-contrast interfaces (k2/k1 >> 1), whereas arithmetic averaging is exact
 * for heat flux tangential to the interface.
 */
enum class ConductivityBlending {
  Arithmetic,  ///< Linear (Voigt) mixture: phi*k1 + (1 - phi)*k2.
  Harmonic     ///< Inverse (Reuss) mixture: 1 / (phi/k1 + (1 - phi)/k2).
};

/**
 * @brief Iterative Krylov subspace linear solver choices.
 *
 * For the steady-state thermal Poisson equation -div(k grad T) = f with
 * positive conductivity k(x) > 0 and Dirichlet/Robin BCs, the assembled
 * stiffness matrix K is Symmetric Positive Definite (SPD), making Preconditioned
 * Conjugate Gradient (PCG) the optimal method. BiCGSTAB is provided as a
 * general non-symmetric fallback.
 */
enum class LinearSolverType {
  CG,       ///< Preconditioned Conjugate Gradient (optimal for SPD systems).
  BiCGSTAB  ///< Jacobi-preconditioned BiCGSTAB (general non-symmetric systems).
};

/**
 * @brief Preconditioner / smoother choices for Conjugate Gradient.
 *
 * Preconditioning transforms K x = b into M^{-1} K x = M^{-1} b to cluster
 * eigenvalues and drastically reduce iteration counts on refined meshes or
 * high-conductivity-contrast problems (k2 / k1 >> 1):
 * - None: Unpreconditioned CG (M = I).
 * - Jacobi: Diagonal scaling (M = diag(K)).
 * - SSOR: Symmetric Successive Over-Relaxation smoother,
 *     M = (1 / (omega * (2 - omega))) * (D + omega*L) * D^{-1} * (D + omega*U),
 *   which preserves symmetry and positive definiteness for 0 < omega < 2.
 */
enum class PreconditionerType {
  None,    ///< Identity preconditioner (unpreconditioned).
  Jacobi,  ///< Diagonal Jacobi scaling preconditioner.
  SSOR     ///< Symmetric Successive Over-Relaxation smoother preconditioner.
};

/**
 * @brief Domain boundary edge identifiers for a rectangular background domain.
 */
enum class BoundaryEdge : int {
  South = 0,  ///< Bottom edge (y = y_min).
  East  = 1,  ///< Right edge (x = x_max).
  North = 2,  ///< Top edge (y = y_max).
  West  = 3   ///< Left edge (x = x_min).
};

/**
 * @brief Boundary condition mathematical classification.
 *
 * - Dirichlet (essential BC): T = g_D(x, y) on Gamma_D.
 * - Neumann (natural BC): -k * (dT/dn) = q_n(x, y) on Gamma_N
 *   (positive q_n = outward heat flux; negative q_n = inward heat flux).
 * - Robin (convective / mixed BC): -k * (dT/dn) = h * (T - T_inf(x, y)) on Gamma_R.
 */
enum class BCType {
  Dirichlet,  ///< Prescribed temperature T = g_D(x, y).
  Neumann,    ///< Prescribed outward normal heat flux -k dT/dn = q_n(x, y).
  Robin       ///< Convective heat transfer -k dT/dn = h * (T - T_inf(x, y)).
};

/**
 * @brief Configuration parameters for the linear solver.
 */
struct LinearSolverConfig {
  LinearSolverType solver = LinearSolverType::CG;
  PreconditionerType preconditioner = PreconditionerType::SSOR;
  double tolerance = 1e-12;   ///< Relative residual stopping tolerance ||r||/||b||.
  int max_iterations = 20000; ///< Maximum Krylov iterations before termination.
  double ssor_omega = 1.2;    ///< Relaxation parameter for SSOR in (0, 2).
  bool verbose = false;       ///< If true, prints convergence summary to stdout.
};

/**
 * @brief Convergence report returned by a linear solve.
 */
struct LinearSolverStats {
  bool converged = false;         ///< True if relative residual < tolerance.
  int iterations = 0;             ///< Number of iterations executed.
  double relative_residual = 0.0; ///< Final relative L2 residual ||b - Kx|| / ||b||.
  double solve_time_ms = 0.0;     ///< Wall-clock solve duration in milliseconds.
};

/**
 * @brief Converts an ElementType enum to a human-readable string.
 *
 * Args:
 *   type: Finite element type enum value.
 *
 * Returns:
 *   Short canonical string ("Q1", "Q2", "P1", or "P2").
 */
inline std::string to_string(ElementType type) {
  switch (type) {
    case ElementType::Q1: return "Q1";
    case ElementType::Q2: return "Q2";
    case ElementType::P1: return "P1";
    case ElementType::P2: return "P2";
  }
  return "Unknown";
}

/**
 * @brief Converts an InterfaceModel enum to a human-readable string.
 *
 * Args:
 *   model: Immersed boundary interface model enum value.
 *
 * Returns:
 *   Canonical model name string.
 */
inline std::string to_string(InterfaceModel model) {
  switch (model) {
    case InterfaceModel::DiffuseCosine: return "diffuse_cosine";
    case InterfaceModel::DiffuseTanh: return "diffuse_tanh";
    case InterfaceModel::SharpGaussPoint: return "sharp_gauss";
    case InterfaceModel::SharpElementWise: return "sharp_element";
  }
  return "Unknown";
}

/**
 * @brief Converts a ConductivityBlending enum to a human-readable string.
 *
 * Args:
 *   blending: Conductivity blending rule enum value.
 *
 * Returns:
 *   Canonical blending name ("arithmetic" or "harmonic").
 */
inline std::string to_string(ConductivityBlending blending) {
  switch (blending) {
    case ConductivityBlending::Arithmetic: return "arithmetic";
    case ConductivityBlending::Harmonic: return "harmonic";
  }
  return "Unknown";
}

/**
 * @brief Converts a LinearSolverType enum to a human-readable string.
 *
 * Args:
 *   solver: Linear solver type enum value.
 *
 * Returns:
 *   Canonical solver name ("CG" or "BiCGSTAB").
 */
inline std::string to_string(LinearSolverType solver) {
  switch (solver) {
    case LinearSolverType::CG: return "CG";
    case LinearSolverType::BiCGSTAB: return "BiCGSTAB";
  }
  return "Unknown";
}

/**
 * @brief Converts a PreconditionerType enum to a human-readable string.
 *
 * Args:
 *   precond: Preconditioner type enum value.
 *
 * Returns:
 *   Canonical preconditioner name ("None", "Jacobi", or "SSOR").
 */
inline std::string to_string(PreconditionerType precond) {
  switch (precond) {
    case PreconditionerType::None: return "None";
    case PreconditionerType::Jacobi: return "Jacobi";
    case PreconditionerType::SSOR: return "SSOR";
  }
  return "Unknown";
}

/**
 * @brief Supported 3D finite element discretizations.
 *
 * The 3D solver supports both hexahedral (tensor-product Lagrange) and
 * tetrahedral (simplex) elements:
 * - H1: 8-node trilinear hexahedron (VTK_HEXAHEDRON = 12).
 * - H2: 27-node triquadratic hexahedron (VTK_TRIQUADRATIC_HEXAHEDRON = 29).
 * - T1: 4-node linear tetrahedron via 6-tet Kuhn subdivision (VTK_TETRA = 10).
 */
enum class ElementType3D {
  H1,  ///< 8-node trilinear hexahedron (VTK_HEXAHEDRON = 12).
  H2,  ///< 27-node triquadratic hexahedron (VTK_TRIQUADRATIC_HEXAHEDRON = 29).
  T1   ///< 4-node linear tetrahedron (VTK_TETRA = 10).
};

/**
 * @brief Domain boundary face identifiers for a 3D rectangular prism domain.
 */
enum class BoundaryFace3D : int {
  XMin = 0,  ///< West face (x = x_min).
  XMax = 1,  ///< East face (x = x_max).
  YMin = 2,  ///< South face (y = y_min).
  YMax = 3,  ///< North face (y = y_max).
  ZMin = 4,  ///< Bottom face (z = z_min).
  ZMax = 5   ///< Top face (z = z_max).
};

/**
 * @brief Converts an ElementType3D enum to a human-readable string.
 *
 * Args:
 *   type: 3D finite element type enum value.
 *
 * Returns:
 *   Short canonical string ("H1", "H2", or "T1").
 */
inline std::string to_string(ElementType3D type) {
  switch (type) {
    case ElementType3D::H1: return "H1";
    case ElementType3D::H2: return "H2";
    case ElementType3D::T1: return "T1";
  }
  return "Unknown";
}

}  // namespace ibm_thermal

#endif  // IBM_THERMAL_TYPES_HPP
