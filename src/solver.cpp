// =============================================================================
// File: src/solver.cpp
// Description: Implementation of the ThermalPoissonSolver facade and analytical
//              benchmark functions.
// =============================================================================

#include "ibm_thermal/solver.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "ibm_thermal/finite_element.hpp"

namespace ibm_thermal {

SimulationResult ThermalPoissonSolver::solve(const SimulationConfig& config) {
  if (!std::isfinite(config.x_min) || !std::isfinite(config.x_max) ||
      !std::isfinite(config.y_min) || !std::isfinite(config.y_max) ||
      config.x_min >= config.x_max || config.y_min >= config.y_max) {
    throw std::invalid_argument(
        "ThermalPoissonSolver::solve: domain bounds must be finite with min < max.");
  }
  SimulationResult result;

  // 1. Generate structured background mesh.
  result.mesh = Mesh2D::generateStructured(config.x_min, config.x_max,
                                           config.y_min, config.y_max,
                                           config.nx, config.ny,
                                           config.element_type);

  // 2. Assemble IBM stiffness matrix K and load vector F.
  AssembledSystem sys = assembleThermalSystem(result.mesh, config.geometry,
                                              config.bcs, config.assembly);
  result.assembly_time_ms = sys.assembly_time_ms;
  result.matrix_nnz = sys.K.nnz();
  result.node_sdf = std::move(sys.node_sdf);
  result.node_phi = std::move(sys.node_phi);
  result.node_k = std::move(sys.node_k);

  // 3. Initialize guess with exact Dirichlet values on boundary rows.
  const int n = result.mesh.numNodes();
  result.temperature.assign(static_cast<std::size_t>(n), 0.0);
  const auto& row_ptr = sys.K.rowPtr();
  const auto& col_idx = sys.K.colIdx();
  for (int i = 0; i < n; ++i) {
    int start = row_ptr[static_cast<std::size_t>(i)];
    int end = row_ptr[static_cast<std::size_t>(i + 1)];
    if (end - start == 1 && col_idx[static_cast<std::size_t>(start)] == i) {
      result.temperature[static_cast<std::size_t>(i)] =
          sys.F[static_cast<std::size_t>(i)];
    }
  }

  // 4. Solve K * T = F with configured Krylov solver & preconditioner.
  result.solver_stats = solveLinearSystem(sys.K, sys.F, result.temperature,
                                          config.linear_solver);

  // 5. Evaluate continuous Gauss-integrated L2(Omega) and nodal L_inf errors.
  if (config.exact_solution) {
    result.exact_temperature.resize(static_cast<std::size_t>(n));
    result.absolute_error.resize(static_cast<std::size_t>(n));
    double max_err = 0.0;

    for (int i = 0; i < n; ++i) {
      const auto& pt = result.mesh.node(i);
      double t_exact = config.exact_solution(pt[0], pt[1]);
      double t_fem = result.temperature[static_cast<std::size_t>(i)];
      double err = std::abs(t_fem - t_exact);
      result.exact_temperature[static_cast<std::size_t>(i)] = t_exact;
      result.absolute_error[static_cast<std::size_t>(i)] = err;
      max_err = std::max(max_err, err);
    }

    const auto quad = getQuadratureRule2D(result.mesh.elementType(),
                                          config.assembly.quadrature_order);
    std::vector<ShapeEval2D> quad_shapes;
    quad_shapes.reserve(quad.size());
    for (const auto& qp : quad) {
      quad_shapes.push_back(evaluateShape2D(result.mesh.elementType(), qp.xi, qp.eta));
    }

    const int n_elems = result.mesh.numElements();
    const int n_en = result.mesh.nodesPerElement();
    double l2_num = 0.0;
    double l2_den = 0.0;

    for (int e = 0; e < n_elems; ++e) {
      const auto& conn = result.mesh.element(e);
      for (std::size_t q = 0; q < quad.size(); ++q) {
        const auto& sh = quad_shapes[q];
        double J00 = 0.0, J01 = 0.0, J10 = 0.0, J11 = 0.0;
        double x_gp = 0.0, y_gp = 0.0, t_gp = 0.0;
        for (int a = 0; a < n_en; ++a) {
          int nid = conn[static_cast<std::size_t>(a)];
          const auto& pt = result.mesh.node(nid);
          double Na = sh.N[static_cast<std::size_t>(a)];
          J00 += sh.dN[static_cast<std::size_t>(a)][0] * pt[0];
          J01 += sh.dN[static_cast<std::size_t>(a)][0] * pt[1];
          J10 += sh.dN[static_cast<std::size_t>(a)][1] * pt[0];
          J11 += sh.dN[static_cast<std::size_t>(a)][1] * pt[1];
          x_gp += Na * pt[0];
          y_gp += Na * pt[1];
          t_gp += Na * result.temperature[static_cast<std::size_t>(nid)];
        }
        double detJ = J00 * J11 - J01 * J10;
        double w_detJ = quad[q].weight * detJ;
        double t_ex = config.exact_solution(x_gp, y_gp);
        double diff = t_gp - t_ex;
        l2_num += diff * diff * w_detJ;
        l2_den += t_ex * t_ex * w_detJ;
      }
    }

    result.relative_l2_error =
        (l2_den > 1e-30) ? std::sqrt(l2_num / l2_den) : std::sqrt(l2_num);
    result.max_abs_error = max_err;
  }

  return result;
}

ScalarField2D makeCircularInclusionExactSolution(double cx, double cy,
                                                 double radius, double k_inner,
                                                 double k_outer) {
  const double a = (k_inner + k_outer) / (2.0 * k_outer);
  const double b = (radius * radius * (k_outer - k_inner)) / (2.0 * k_outer);
  return [cx, cy, radius, a, b](double x, double y) {
    double dx = x - cx;
    double dy = y - cy;
    double r = std::hypot(dx, dy);
    if (r < radius) {
      return dx;
    }
    return a * dx + (b * dx) / (r * r);
  };
}

ScalarField2D makeManufacturedSinExactSolution() {
  return [](double x, double y) {
    return std::sin(kPi * x) * std::sin(kPi * y);
  };
}

ScalarField2D makeManufacturedSinSource(double k) {
  return [k](double x, double y) {
    return 2.0 * k * kPi * kPi * std::sin(kPi * x) * std::sin(kPi * y);
  };
}

}  // namespace ibm_thermal
