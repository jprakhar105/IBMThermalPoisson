// =============================================================================
// File: include/ibm_thermal/linear_solver.hpp
// Description: Iterative Krylov subspace solvers (Preconditioned Conjugate
//              Gradient with None/Jacobi/SSOR smoothing, and Jacobi-BiCGSTAB)
//              operating directly on CSR sparse matrices.
// =============================================================================

#ifndef IBM_THERMAL_LINEAR_SOLVER_HPP
#define IBM_THERMAL_LINEAR_SOLVER_HPP

#include <vector>

#include "ibm_thermal/sparse_matrix.hpp"
#include "ibm_thermal/types.hpp"

namespace ibm_thermal {

/**
 * @brief Solves the sparse linear system A * x = b using the configured Krylov method.
 *
 * Mathematical Background:
 *   Discretization of -div(k(x) grad T) = f(x) with k(x) > 0 yields a sparse
 *   Symmetric Positive Definite (SPD) stiffness matrix A of condition number
 *   kappa(A) = O(h^{-2} * (k_max / k_min)).
 *   - Preconditioned Conjugate Gradient (PCG) minimizes the A-norm of the error
 *     over the Krylov subspace K_m(M^{-1} A, M^{-1} r_0) in O(sqrt(kappa))
 *     iterations.
 *   - SSOR preconditioning acts as a symmetric Gauss-Seidel smoother:
 *       M^{-1} = (D + omega U)^{-1} D (D + omega L)^{-1},
 *     which is SPD for 0 < omega < 2 and typically cuts iteration counts by
 *     3x-5x relative to unpreconditioned CG.
 *   - BiCGSTAB with Jacobi preconditioning is provided for general non-symmetric
 *     systems.
 *
 * Args:
 *   A: Sparse system matrix in CSR format (must have sorted columns per row).
 *   b: Right-hand-side load vector of length A.size().
 *   x: Initial guess on input (if sized A.size()) and solution vector on output.
 *   config: Solver type, preconditioner, tolerance, max iterations, and omega.
 *
 * Returns:
 *   LinearSolverStats containing convergence status, iteration count, final
 *   relative residual ||b - A x||_2 / ||b||_2, and solve wall-clock time.
 *
 * Throws:
 *   std::invalid_argument: If vector dimensions do not match A.size() or if
 *     SSOR omega is outside (0, 2).
 */
LinearSolverStats solveLinearSystem(const CSRMatrix& A,
                                    const std::vector<double>& b,
                                    std::vector<double>& x,
                                    const LinearSolverConfig& config = {});

/**
 * @brief Preconditioned Conjugate Gradient (PCG) for SPD CSR matrices.
 *
 * Args:
 *   A: Symmetric Positive Definite CSR matrix.
 *   b: Right-hand-side vector.
 *   x: Initial guess (in) / computed solution (out).
 *   config: Preconditioner (None, Jacobi, SSOR), tolerance, and iteration cap.
 *
 * Returns:
 *   LinearSolverStats convergence report.
 */
LinearSolverStats solvePCG(const CSRMatrix& A,
                           const std::vector<double>& b,
                           std::vector<double>& x,
                           const LinearSolverConfig& config = {});

/**
 * @brief Jacobi-preconditioned BiCGSTAB solver for general CSR matrices.
 *
 * Args:
 *   A: General non-singular CSR matrix.
 *   b: Right-hand-side vector.
 *   x: Initial guess (in) / computed solution (out).
 *   config: Tolerance and maximum iteration cap.
 *
 * Returns:
 *   LinearSolverStats convergence report.
 */
LinearSolverStats solveBiCGSTAB(const CSRMatrix& A,
                                const std::vector<double>& b,
                                std::vector<double>& x,
                                const LinearSolverConfig& config = {});

}  // namespace ibm_thermal

#endif  // IBM_THERMAL_LINEAR_SOLVER_HPP
