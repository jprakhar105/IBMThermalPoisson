// =============================================================================
// File: src/linear_solver.cpp
// Description: Implementation of Preconditioned Conjugate Gradient (None,
//              Jacobi, SSOR) and Jacobi-preconditioned BiCGSTAB on CSR matrices.
// =============================================================================

#include "ibm_thermal/linear_solver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>

namespace ibm_thermal {

namespace {

double dotProduct(const std::vector<double>& a, const std::vector<double>& b) {
  double sum = 0.0;
  const std::size_t n = a.size();
  for (std::size_t i = 0; i < n; ++i) {
    sum += a[i] * b[i];
  }
  return sum;
}

double norm2(const std::vector<double>& v) {
  return std::sqrt(dotProduct(v, v));
}

/**
 * @brief Applies z = M^{-1} r for None, Jacobi, or matrix-free SSOR preconditioning.
 *
 * Mathematical Background:
 *   Splitting an SPD matrix as A = D + L + U (U = L^T, D > 0), the SSOR
 *   preconditioner M^{-1} = (D + omega U)^{-1} D (D + omega L)^{-1} is strictly
 *   symmetric positive definite for omega in (0, 2). Because CSR row entries are
 *   sorted by ascending column index, the forward lower sweep and backward upper
 *   sweep execute directly on A with zero extra matrix storage.
 *
 * Args:
 *   A: Sorted CSR system matrix.
 *   inv_diag: Precomputed reciprocal diagonal entries 1 / A(i, i).
 *   type: Selected preconditioner (None, Jacobi, or SSOR).
 *   omega: SSOR relaxation parameter in (0, 2).
 *   r: Input residual vector of length A.size().
 *   z: Output preconditioned residual vector M^{-1} r.
 *   work: Scratch buffer of length A.size() used for the SSOR forward sweep.
 */
void applyPreconditioner(const CSRMatrix& A,
                         const std::vector<double>& inv_diag,
                         PreconditionerType type, double omega,
                         const std::vector<double>& r,
                         std::vector<double>& z,
                         std::vector<double>& work) {
  const int n = A.size();

  if (type == PreconditionerType::None) {
    z = r;
    return;
  }

  if (type == PreconditionerType::Jacobi) {
    for (int i = 0; i < n; ++i) {
      z[static_cast<std::size_t>(i)] =
          inv_diag[static_cast<std::size_t>(i)] * r[static_cast<std::size_t>(i)];
    }
    return;
  }

  // SSOR Preconditioner: M^{-1} = (D + omega*U)^{-1} D (D + omega*L)^{-1}.
  // Step 1: Forward sweep (D + omega*L) * work = r.
  const auto& row_ptr = A.rowPtr();
  const auto& col_idx = A.colIdx();
  const auto& values = A.values();

  for (int i = 0; i < n; ++i) {
    double sum = r[static_cast<std::size_t>(i)];
    const int start = row_ptr[static_cast<std::size_t>(i)];
    const int end = row_ptr[static_cast<std::size_t>(i + 1)];
    for (int k = start; k < end; ++k) {
      int j = col_idx[static_cast<std::size_t>(k)];
      if (j >= i) break;  // Columns are sorted in ascending order.
      sum -= omega * values[static_cast<std::size_t>(k)] *
             work[static_cast<std::size_t>(j)];
    }
    work[static_cast<std::size_t>(i)] =
        sum * inv_diag[static_cast<std::size_t>(i)];
  }

  // Step 2: Backward sweep (D + omega*U) * z = D * work.
  // Since (D*work)_i / D_ii = work_i, z_i = work_i - (omega/D_ii) * sum_{j>i} A_ij z_j.
  for (int i = n - 1; i >= 0; --i) {
    double upper_sum = 0.0;
    const int start = row_ptr[static_cast<std::size_t>(i)];
    const int end = row_ptr[static_cast<std::size_t>(i + 1)];
    for (int k = end - 1; k >= start; --k) {
      int j = col_idx[static_cast<std::size_t>(k)];
      if (j <= i) break;  // Columns are sorted in ascending order.
      upper_sum += values[static_cast<std::size_t>(k)] *
                   z[static_cast<std::size_t>(j)];
    }
    z[static_cast<std::size_t>(i)] =
        work[static_cast<std::size_t>(i)] -
        omega * upper_sum * inv_diag[static_cast<std::size_t>(i)];
  }
}

}  // namespace

LinearSolverStats solveLinearSystem(const CSRMatrix& A,
                                    const std::vector<double>& b,
                                    std::vector<double>& x,
                                    const LinearSolverConfig& config) {
  if (config.solver == LinearSolverType::BiCGSTAB) {
    return solveBiCGSTAB(A, b, x, config);
  }
  return solvePCG(A, b, x, config);
}

LinearSolverStats solvePCG(const CSRMatrix& A,
                           const std::vector<double>& b,
                           std::vector<double>& x,
                           const LinearSolverConfig& config) {
  const int n = A.size();
  if (static_cast<int>(b.size()) != n) {
    throw std::invalid_argument("solvePCG: RHS vector size mismatch.");
  }
  if (!std::isfinite(config.tolerance) || config.tolerance <= 0.0) {
    throw std::invalid_argument("solvePCG: tolerance must be finite and > 0.");
  }
  if (config.max_iterations <= 0) {
    throw std::invalid_argument("solvePCG: max_iterations must be > 0.");
  }
  if (config.preconditioner == PreconditionerType::SSOR &&
      (!std::isfinite(config.ssor_omega) ||
       config.ssor_omega <= 0.0 || config.ssor_omega >= 2.0)) {
    throw std::invalid_argument("solvePCG: ssor_omega must be finite and in (0, 2).");
  }

  auto t_start = std::chrono::steady_clock::now();
  LinearSolverStats stats;

  if (static_cast<int>(x.size()) != n) {
    x.assign(static_cast<std::size_t>(n), 0.0);
  }

  // Precompute inverse diagonal for Jacobi / SSOR.
  std::vector<double> inv_diag(static_cast<std::size_t>(n), 1.0);
  for (int i = 0; i < n; ++i) {
    double d = A.diagonal(i);
    inv_diag[static_cast<std::size_t>(i)] =
        (std::abs(d) > 1e-30) ? (1.0 / d) : 1.0;
  }

  const double norm_b = std::max(norm2(b), 1e-16);

  std::vector<double> r(static_cast<std::size_t>(n));
  std::vector<double> z(static_cast<std::size_t>(n));
  std::vector<double> p(static_cast<std::size_t>(n));
  std::vector<double> Ap(static_cast<std::size_t>(n));
  std::vector<double> work(static_cast<std::size_t>(n));

  // Initial residual r = b - A * x.
  A.multiply(x, Ap);
  for (int i = 0; i < n; ++i) {
    r[static_cast<std::size_t>(i)] =
        b[static_cast<std::size_t>(i)] - Ap[static_cast<std::size_t>(i)];
  }

  double rel_res = norm2(r) / norm_b;
  if (rel_res < config.tolerance) {
    stats.converged = true;
    stats.iterations = 0;
    stats.relative_residual = rel_res;
    auto t_end = std::chrono::steady_clock::now();
    stats.solve_time_ms =
        std::chrono::duration<double, std::milli>(t_end - t_start).count();
    return stats;
  }

  applyPreconditioner(A, inv_diag, config.preconditioner, config.ssor_omega,
                      r, z, work);
  p = z;
  double rz_old = dotProduct(r, z);

  for (int iter = 1; iter <= config.max_iterations; ++iter) {
    A.multiply(p, Ap);
    double pAp = dotProduct(p, Ap);
    if (std::abs(pAp) < 1e-30) {
      stats.iterations = iter;
      stats.relative_residual = rel_res;
      break;
    }

    double alpha = rz_old / pAp;
    for (int i = 0; i < n; ++i) {
      x[static_cast<std::size_t>(i)] += alpha * p[static_cast<std::size_t>(i)];
      r[static_cast<std::size_t>(i)] -= alpha * Ap[static_cast<std::size_t>(i)];
    }

    rel_res = norm2(r) / norm_b;
    if (!std::isfinite(rel_res)) {
      stats.converged = false;
      stats.iterations = iter;
      stats.relative_residual = rel_res;
      break;
    }
    if (rel_res < config.tolerance) {
      stats.converged = true;
      stats.iterations = iter;
      stats.relative_residual = rel_res;
      break;
    }

    applyPreconditioner(A, inv_diag, config.preconditioner, config.ssor_omega,
                        r, z, work);
    double rz_new = dotProduct(r, z);
    double beta = rz_new / rz_old;

    for (int i = 0; i < n; ++i) {
      p[static_cast<std::size_t>(i)] =
          z[static_cast<std::size_t>(i)] + beta * p[static_cast<std::size_t>(i)];
    }
    rz_old = rz_new;
    stats.iterations = iter;
    stats.relative_residual = rel_res;
  }

  auto t_end = std::chrono::steady_clock::now();
  stats.solve_time_ms =
      std::chrono::duration<double, std::milli>(t_end - t_start).count();

  if (config.verbose) {
    std::cout << "  [PCG-" << to_string(config.preconditioner) << "] "
              << (stats.converged ? "Converged" : "Did NOT converge")
              << " in " << stats.iterations << " iterations (rel_res = "
              << stats.relative_residual << ", " << stats.solve_time_ms
              << " ms)\n";
  }
  return stats;
}

LinearSolverStats solveBiCGSTAB(const CSRMatrix& A,
                                const std::vector<double>& b,
                                std::vector<double>& x,
                                const LinearSolverConfig& config) {
  const int n = A.size();
  if (static_cast<int>(b.size()) != n) {
    throw std::invalid_argument("solveBiCGSTAB: RHS vector size mismatch.");
  }
  if (!std::isfinite(config.tolerance) || config.tolerance <= 0.0) {
    throw std::invalid_argument("solveBiCGSTAB: tolerance must be finite and > 0.");
  }
  if (config.max_iterations <= 0) {
    throw std::invalid_argument("solveBiCGSTAB: max_iterations must be > 0.");
  }

  auto t_start = std::chrono::steady_clock::now();
  LinearSolverStats stats;

  if (static_cast<int>(x.size()) != n) {
    x.assign(static_cast<std::size_t>(n), 0.0);
  }

  std::vector<double> inv_diag(static_cast<std::size_t>(n), 1.0);
  for (int i = 0; i < n; ++i) {
    double d = A.diagonal(i);
    inv_diag[static_cast<std::size_t>(i)] =
        (std::abs(d) > 1e-30) ? (1.0 / d) : 1.0;
  }

  std::vector<double> r(static_cast<std::size_t>(n));
  std::vector<double> r0(static_cast<std::size_t>(n));
  std::vector<double> p(static_cast<std::size_t>(n), 0.0);
  std::vector<double> v(static_cast<std::size_t>(n), 0.0);
  std::vector<double> s(static_cast<std::size_t>(n));
  std::vector<double> t(static_cast<std::size_t>(n));
  std::vector<double> y(static_cast<std::size_t>(n));
  std::vector<double> z(static_cast<std::size_t>(n));

  A.multiply(x, v);
  for (int i = 0; i < n; ++i) {
    r[static_cast<std::size_t>(i)] =
        b[static_cast<std::size_t>(i)] - v[static_cast<std::size_t>(i)];
  }
  r0 = r;
  v.assign(static_cast<std::size_t>(n), 0.0);

  const double norm_b = std::max(norm2(b), 1e-16);
  double rel_res = norm2(r) / norm_b;
  if (rel_res < config.tolerance) {
    stats.converged = true;
    stats.iterations = 0;
    stats.relative_residual = rel_res;
    auto t_end = std::chrono::steady_clock::now();
    stats.solve_time_ms =
        std::chrono::duration<double, std::milli>(t_end - t_start).count();
    return stats;
  }

  double rho_old = 1.0;
  double alpha = 1.0;
  double omega = 1.0;

  // Deterministic RNG used only if shadow residual orthogonality breakdown occurs.
  std::mt19937 rng(42);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);

  for (int iter = 1; iter <= config.max_iterations; ++iter) {
    double rho = dotProduct(r0, r);
    int restarts = 0;
    while (std::abs(rho) < 1e-30 && restarts < 5) {
      for (int i = 0; i < n; ++i) {
        r0[static_cast<std::size_t>(i)] += dist(rng);
      }
      rho = dotProduct(r0, r);
      ++restarts;
    }
    if (std::abs(rho) < 1e-30) {
      stats.iterations = iter;
      stats.relative_residual = rel_res;
      break;
    }

    if (restarts > 0) {
      // Fresh Krylov restart with the perturbed shadow vector r0.
      p = r;
      v.assign(static_cast<std::size_t>(n), 0.0);
    } else {
      double beta = (rho / rho_old) * (alpha / omega);
      for (int i = 0; i < n; ++i) {
        p[static_cast<std::size_t>(i)] =
            r[static_cast<std::size_t>(i)] +
            beta * (p[static_cast<std::size_t>(i)] -
                    omega * v[static_cast<std::size_t>(i)]);
      }
    }

    // Jacobi preconditioning: y = M^{-1} p.
    for (int i = 0; i < n; ++i) {
      y[static_cast<std::size_t>(i)] =
          inv_diag[static_cast<std::size_t>(i)] * p[static_cast<std::size_t>(i)];
    }
    A.multiply(y, v);

    double r0v = dotProduct(r0, v);
    if (std::abs(r0v) < 1e-30) {
      stats.iterations = iter;
      stats.relative_residual = rel_res;
      break;
    }
    alpha = rho / r0v;

    for (int i = 0; i < n; ++i) {
      s[static_cast<std::size_t>(i)] =
          r[static_cast<std::size_t>(i)] - alpha * v[static_cast<std::size_t>(i)];
    }

    double s_rel = norm2(s) / norm_b;
    if (s_rel < config.tolerance) {
      for (int i = 0; i < n; ++i) {
        x[static_cast<std::size_t>(i)] += alpha * y[static_cast<std::size_t>(i)];
      }
      stats.converged = true;
      stats.iterations = iter;
      stats.relative_residual = s_rel;
      break;
    }

    // Jacobi preconditioning: z = M^{-1} s.
    for (int i = 0; i < n; ++i) {
      z[static_cast<std::size_t>(i)] =
          inv_diag[static_cast<std::size_t>(i)] * s[static_cast<std::size_t>(i)];
    }
    A.multiply(z, t);

    double tt = dotProduct(t, t);
    if (tt < 1e-30) {
      stats.iterations = iter;
      stats.relative_residual = s_rel;
      break;
    }
    omega = dotProduct(t, s) / tt;
    if (std::abs(omega) < 1e-30) {
      stats.iterations = iter;
      stats.relative_residual = s_rel;
      break;
    }

    for (int i = 0; i < n; ++i) {
      x[static_cast<std::size_t>(i)] +=
          alpha * y[static_cast<std::size_t>(i)] +
          omega * z[static_cast<std::size_t>(i)];
      r[static_cast<std::size_t>(i)] =
          s[static_cast<std::size_t>(i)] - omega * t[static_cast<std::size_t>(i)];
    }

    rel_res = norm2(r) / norm_b;
    stats.iterations = iter;
    stats.relative_residual = rel_res;
    if (!std::isfinite(rel_res)) {
      stats.converged = false;
      break;
    }
    if (rel_res < config.tolerance) {
      stats.converged = true;
      break;
    }
    rho_old = rho;
  }

  auto t_end = std::chrono::steady_clock::now();
  stats.solve_time_ms =
      std::chrono::duration<double, std::milli>(t_end - t_start).count();

  if (config.verbose) {
    std::cout << "  [BiCGSTAB-Jacobi] "
              << (stats.converged ? "Converged" : "Did NOT converge")
              << " in " << stats.iterations << " iterations (rel_res = "
              << stats.relative_residual << ", " << stats.solve_time_ms
              << " ms)\n";
  }
  return stats;
}

}  // namespace ibm_thermal
