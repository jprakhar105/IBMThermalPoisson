// =============================================================================
// File: src/solver3d.cpp
// Description: 3D weak-form IBM stiffness assembly (H1, H2, T1), surface
//              Neumann/Robin integration, O(nnz) symmetric Dirichlet elimination,
//              ThermalPoissonSolver3D facade, and 3D analytical benchmarks.
// =============================================================================

#include "ibm_thermal/solver3d.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "ibm_thermal/finite_element.hpp"
#include "ibm_thermal/finite_element3d.hpp"
#include "ibm_thermal/geometry.hpp"

namespace ibm_thermal {

namespace {

/**
 * @brief Inverts a 3x3 isoparametric Jacobian matrix J via cofactor adjugate.
 *
 * Mathematical Background:
 *   Row i of J stores partial(x, y, z) / partial(xi_i). Physical shape function
 *   gradients follow from the chain rule grad_x N = J^{-1} grad_xi N.
 *
 * Args:
 *   J: Input 3x3 row-major Jacobian matrix.
 *   invJ: Output 3x3 inverse Jacobian matrix (valid when return value > 0).
 *
 * Returns:
 *   Jacobian determinant det(J).
 */
double invert3x3(const double J[3][3], double invJ[3][3]) {
  double c00 =  (J[1][1] * J[2][2] - J[1][2] * J[2][1]);
  double c01 = -(J[1][0] * J[2][2] - J[1][2] * J[2][0]);
  double c02 =  (J[1][0] * J[2][1] - J[1][1] * J[2][0]);

  double c10 = -(J[0][1] * J[2][2] - J[0][2] * J[2][1]);
  double c11 =  (J[0][0] * J[2][2] - J[0][2] * J[2][0]);
  double c12 = -(J[0][0] * J[2][1] - J[0][1] * J[2][0]);

  double c20 =  (J[0][1] * J[1][2] - J[0][2] * J[1][1]);
  double c21 = -(J[0][0] * J[1][2] - J[0][2] * J[1][0]);
  double c22 =  (J[0][0] * J[1][1] - J[0][1] * J[1][0]);

  double det = J[0][0] * c00 + J[0][1] * c01 + J[0][2] * c02;
  if (det <= 0.0) return det;

  double inv_det = 1.0 / det;
  invJ[0][0] = c00 * inv_det; invJ[0][1] = c10 * inv_det; invJ[0][2] = c20 * inv_det;
  invJ[1][0] = c01 * inv_det; invJ[1][1] = c11 * inv_det; invJ[1][2] = c21 * inv_det;
  invJ[2][0] = c02 * inv_det; invJ[2][1] = c12 * inv_det; invJ[2][2] = c22 * inv_det;
  return det;
}

/**
 * @brief Integrates 3D Neumann and Robin boundary conditions over surface patches.
 *
 * Mathematical Background:
 *   Maps each 2D boundary patch (Q1 for H1, Q2 for H2, P1 for T1) from reference
 *   coordinates (xi, eta) to physical 3D space with surface Jacobian
 *   dS = ||dx/dxi x dx/deta||_2 dxi deta, assembling -int q_n N_i dS into F for
 *   Neumann faces and +int h N_i N_j dS (K), +int h T_inf N_i dS (F) for Robin
 *   convective faces.
 *
 * Args:
 *   mesh: Structured 3D mesh providing face patches matching bulk element traces.
 *   bcs: Per-face 3D boundary condition set.
 *   K_map: Global sparse stiffness map accumulated in place.
 *   F: Global load vector accumulated in place.
 */
void assembleNaturalBoundaryConditions3D(const Mesh3D& mesh,
                                         const BoundaryConditionSet3D& bcs,
                                         SparseRowMap& K_map,
                                         std::vector<double>& F) {
  const ElementType patch_type = mesh.boundaryPatchElementType();
  const auto quad2d = getQuadratureRule2D(
      patch_type, (patch_type == ElementType::Q2) ? 3 : 2);

  std::vector<ShapeEval2D> patch_shapes;
  patch_shapes.reserve(quad2d.size());
  for (const auto& qp : quad2d) {
    patch_shapes.push_back(evaluateShape2D(patch_type, qp.xi, qp.eta));
  }

  for (int f_idx = 0; f_idx < 6; ++f_idx) {
    const auto face = static_cast<BoundaryFace3D>(f_idx);
    const auto& bc = bcs.get(face);
    if (bc.type == BCType::Dirichlet) continue;

    const auto& patches = mesh.boundaryPatches(face);
    for (const auto& patch : patches) {
      const int n_p = static_cast<int>(patch.size());
      for (std::size_t q = 0; q < quad2d.size(); ++q) {
        const auto& sh = patch_shapes[q];
        double xp = 0.0, yp = 0.0, zp = 0.0;
        double dxdxi = 0.0, dydxi = 0.0, dzdxi = 0.0;
        double dxdeta = 0.0, dydeta = 0.0, dzdeta = 0.0;

        for (int a = 0; a < n_p; ++a) {
          const auto& pt = mesh.node(patch[static_cast<std::size_t>(a)]);
          double Na = sh.N[static_cast<std::size_t>(a)];
          double dxi = sh.dN[static_cast<std::size_t>(a)][0];
          double deta = sh.dN[static_cast<std::size_t>(a)][1];
          xp += Na * pt[0]; yp += Na * pt[1]; zp += Na * pt[2];
          dxdxi += dxi * pt[0]; dydxi += dxi * pt[1]; dzdxi += dxi * pt[2];
          dxdeta += deta * pt[0]; dydeta += deta * pt[1]; dzdeta += deta * pt[2];
        }

        // Surface Jacobian ||dx/dxi x dx/deta||_2.
        double cx = dydxi * dzdeta - dzdxi * dydeta;
        double cy = dzdxi * dxdeta - dxdxi * dzdeta;
        double cz = dxdxi * dydeta - dydxi * dxdeta;
        double dS = std::sqrt(cx * cx + cy * cy + cz * cz) * quad2d[q].weight;

        if (bc.type == BCType::Neumann) {
          double qn = bc.value(xp, yp, zp);
          for (int a = 0; a < n_p; ++a) {
            F[static_cast<std::size_t>(patch[static_cast<std::size_t>(a)])] -=
                sh.N[static_cast<std::size_t>(a)] * qn * dS;
          }
        } else if (bc.type == BCType::Robin) {
          double h = bc.robin_h;
          double t_inf = bc.value(xp, yp, zp);
          for (int a = 0; a < n_p; ++a) {
            int ga = patch[static_cast<std::size_t>(a)];
            F[static_cast<std::size_t>(ga)] +=
                h * sh.N[static_cast<std::size_t>(a)] * t_inf * dS;
            for (int b = 0; b < n_p; ++b) {
              int gb = patch[static_cast<std::size_t>(b)];
              K_map.add(ga, gb,
                        h * sh.N[static_cast<std::size_t>(a)] *
                            sh.N[static_cast<std::size_t>(b)] * dS);
            }
          }
        }
      }
    }
  }
}

/**
 * @brief Enforces 3D Dirichlet boundary conditions in O(nnz) symmetric form.
 *
 * Mathematical Background:
 *   Moves known boundary contributions K_ij * g_j to F_i on all free rows and
 *   replaces each Dirichlet row with the identity equation T_j = g_j so that
 *   the 3D global stiffness matrix remains symmetric positive definite.
 *
 * Args:
 *   mesh: Structured 3D mesh supplying face boundary nodes.
 *   bcs: Per-face 3D boundary condition set.
 *   K_map: Global sparse stiffness map modified in place.
 *   F: Global load vector modified in place.
 */
void applyDirichletSymmetric3D(const Mesh3D& mesh,
                               const BoundaryConditionSet3D& bcs,
                               SparseRowMap& K_map,
                               std::vector<double>& F) {
  const int n = mesh.numNodes();
  std::vector<bool> is_dirichlet(static_cast<std::size_t>(n), false);
  std::vector<double> dirichlet_val(static_cast<std::size_t>(n), 0.0);

  for (int f_idx = 0; f_idx < 6; ++f_idx) {
    const auto face = static_cast<BoundaryFace3D>(f_idx);
    const auto& bc = bcs.get(face);
    if (bc.type != BCType::Dirichlet) continue;

    for (int node_id : mesh.boundaryNodes(face)) {
      const auto& pt = mesh.node(node_id);
      is_dirichlet[static_cast<std::size_t>(node_id)] = true;
      dirichlet_val[static_cast<std::size_t>(node_id)] =
          bc.value(pt[0], pt[1], pt[2]);
    }
  }

  auto& rows = K_map.rows();
  for (int i = 0; i < n; ++i) {
    if (is_dirichlet[static_cast<std::size_t>(i)]) continue;
    auto& row = rows[static_cast<std::size_t>(i)];
    for (auto it = row.begin(); it != row.end();) {
      int col = it->first;
      if (is_dirichlet[static_cast<std::size_t>(col)]) {
        F[static_cast<std::size_t>(i)] -=
            it->second * dirichlet_val[static_cast<std::size_t>(col)];
        it = row.erase(it);
      } else {
        ++it;
      }
    }
  }

  for (int i = 0; i < n; ++i) {
    if (!is_dirichlet[static_cast<std::size_t>(i)]) continue;
    rows[static_cast<std::size_t>(i)].clear();
    rows[static_cast<std::size_t>(i)][i] = 1.0;
    F[static_cast<std::size_t>(i)] = dirichlet_val[static_cast<std::size_t>(i)];
  }
}

}  // namespace

SimulationResult3D ThermalPoissonSolver3D::solve(const SimulationConfig3D& config) {
  if (!std::isfinite(config.x_min) || !std::isfinite(config.x_max) ||
      !std::isfinite(config.y_min) || !std::isfinite(config.y_max) ||
      !std::isfinite(config.z_min) || !std::isfinite(config.z_max) ||
      config.x_min >= config.x_max || config.y_min >= config.y_max ||
      config.z_min >= config.z_max) {
    throw std::invalid_argument(
        "ThermalPoissonSolver3D::solve: domain bounds must be finite with min < max.");
  }
  if (!std::isfinite(config.assembly.k_inner) ||
      !std::isfinite(config.assembly.k_outer) ||
      config.assembly.k_inner <= 0.0 || config.assembly.k_outer <= 0.0) {
    throw std::invalid_argument(
        "ThermalPoissonSolver3D::solve: k_inner and k_outer must be finite and > 0.");
  }
  if (!std::isfinite(config.assembly.interface_width_factor) ||
      config.assembly.interface_width_factor <= 0.0) {
    throw std::invalid_argument(
        "ThermalPoissonSolver3D::solve: interface_width_factor must be finite and > 0.");
  }
  if (!std::isfinite(config.assembly.body_temperature)) {
    throw std::invalid_argument(
        "ThermalPoissonSolver3D::solve: body_temperature must be finite.");
  }

  SimulationResult3D result;
  result.mesh = Mesh3D::generateStructured(
      config.x_min, config.x_max, config.y_min, config.y_max,
      config.z_min, config.z_max, config.nx, config.ny, config.nz,
      config.element_type);

  auto t_asm_start = std::chrono::steady_clock::now();

  const int n_nodes = result.mesh.numNodes();
  const int n_elems = result.mesh.numElements();
  const int n_en = result.mesh.nodesPerElement();
  const double h = result.mesh.characteristicSpacing();
  const double eps = config.assembly.interface_width_factor * h;

  result.node_sdf.assign(static_cast<std::size_t>(n_nodes), 1.0);
  result.node_phi.assign(static_cast<std::size_t>(n_nodes), 0.0);
  result.node_k.assign(static_cast<std::size_t>(n_nodes), config.assembly.k_outer);

  if (config.geometry) {
    for (int i = 0; i < n_nodes; ++i) {
      const auto& pt = result.mesh.node(i);
      double d = config.geometry->signedDistance(pt[0], pt[1], pt[2]);
      double phi = evaluatePhaseFraction(d, config.assembly.interface_model, eps);
      result.node_sdf[static_cast<std::size_t>(i)] = d;
      result.node_phi[static_cast<std::size_t>(i)] = phi;
      result.node_k[static_cast<std::size_t>(i)] = evaluateConductivity(
          phi, config.assembly.k_inner, config.assembly.k_outer,
          config.assembly.blending);
    }
  }

  const auto quad = getQuadratureRule3D(config.element_type,
                                        config.assembly.quadrature_order);
  std::vector<ShapeEval3D> quad_shapes;
  quad_shapes.reserve(quad.size());
  for (const auto& qp : quad) {
    quad_shapes.push_back(
        evaluateShape3D(config.element_type, qp.xi, qp.eta, qp.zeta));
  }

  SparseRowMap K_map(n_nodes);
  std::vector<double> F(static_cast<std::size_t>(n_nodes), 0.0);
  std::vector<double> Ke(static_cast<std::size_t>(n_en * n_en), 0.0);
  std::vector<double> fe(static_cast<std::size_t>(n_en), 0.0);
  std::vector<std::array<double, 3>> dNdx(static_cast<std::size_t>(n_en));

  for (int e = 0; e < n_elems; ++e) {
    const auto& conn = result.mesh.element(e);
    std::fill(Ke.begin(), Ke.end(), 0.0);
    std::fill(fe.begin(), fe.end(), 0.0);

    double k_elem_const = config.assembly.k_outer;
    double phi_elem_const = 0.0;
    if (config.geometry &&
        config.assembly.interface_model == InterfaceModel::SharpElementWise) {
      double cx = 0.0, cy = 0.0, cz = 0.0;
      for (int a = 0; a < n_en; ++a) {
        const auto& pt = result.mesh.node(conn[static_cast<std::size_t>(a)]);
        cx += pt[0]; cy += pt[1]; cz += pt[2];
      }
      double inv_n = 1.0 / static_cast<double>(n_en);
      double d_c = config.geometry->signedDistance(cx * inv_n, cy * inv_n, cz * inv_n);
      phi_elem_const = (d_c < 0.0) ? 1.0 : 0.0;
      k_elem_const = evaluateConductivity(phi_elem_const, config.assembly.k_inner,
                                          config.assembly.k_outer,
                                          config.assembly.blending);
    }

    for (std::size_t q = 0; q < quad.size(); ++q) {
      const auto& sh = quad_shapes[q];
      double J[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
      double x_gp = 0.0, y_gp = 0.0, z_gp = 0.0;
      double phi_interp = 0.0;

      for (int a = 0; a < n_en; ++a) {
        int nid = conn[static_cast<std::size_t>(a)];
        const auto& pt = result.mesh.node(nid);
        double Na = sh.N[static_cast<std::size_t>(a)];
        const auto& g = sh.dN[static_cast<std::size_t>(a)];

        J[0][0] += g[0] * pt[0]; J[0][1] += g[0] * pt[1]; J[0][2] += g[0] * pt[2];
        J[1][0] += g[1] * pt[0]; J[1][1] += g[1] * pt[1]; J[1][2] += g[1] * pt[2];
        J[2][0] += g[2] * pt[0]; J[2][1] += g[2] * pt[1]; J[2][2] += g[2] * pt[2];

        x_gp += Na * pt[0]; y_gp += Na * pt[1]; z_gp += Na * pt[2];
        phi_interp += Na * result.node_phi[static_cast<std::size_t>(nid)];
      }

      double invJ[3][3];
      double detJ = invert3x3(J, invJ);
      if (detJ <= 0.0) {
        throw std::runtime_error(
            "ThermalPoissonSolver3D: non-positive 3D Jacobian determinant.");
      }

      for (int a = 0; a < n_en; ++a) {
        const auto& g = sh.dN[static_cast<std::size_t>(a)];
        dNdx[static_cast<std::size_t>(a)] = {
            invJ[0][0] * g[0] + invJ[0][1] * g[1] + invJ[0][2] * g[2],
            invJ[1][0] * g[0] + invJ[1][1] * g[1] + invJ[1][2] * g[2],
            invJ[2][0] * g[0] + invJ[2][1] * g[1] + invJ[2][2] * g[2]
        };
      }

      double k_gp = config.assembly.k_outer;
      double phi_gp = 0.0;
      if (config.geometry) {
        if (config.assembly.interface_model == InterfaceModel::SharpElementWise) {
          k_gp = k_elem_const;
          phi_gp = phi_elem_const;
        } else if (config.assembly.interface_model == InterfaceModel::SharpGaussPoint) {
          double d_gp = config.geometry->signedDistance(x_gp, y_gp, z_gp);
          phi_gp = (d_gp < 0.0) ? 1.0 : 0.0;
          k_gp = evaluateConductivity(phi_gp, config.assembly.k_inner,
                                      config.assembly.k_outer,
                                      config.assembly.blending);
        } else {
          phi_gp = std::clamp(phi_interp, 0.0, 1.0);
          k_gp = evaluateConductivity(phi_gp, config.assembly.k_inner,
                                      config.assembly.k_outer,
                                      config.assembly.blending);
        }
      }

      const double w_detJ = quad[q].weight * detJ;
      const double src = config.assembly.heat_source
                             ? config.assembly.heat_source(x_gp, y_gp, z_gp)
                             : 0.0;
      // Row-sum lumped penalty for linear 3D elements (H1, T1) eliminates
      // overshoot above T_body; quadratic H2 retains the consistent penalty form.
      const bool lump_penalty = (result.mesh.polynomialOrder() == 1);
      const double penalty_coeff =
          (config.geometry && config.assembly.enforce_body_temperature && phi_gp > 1e-6)
              ? (1.0e4 * std::max(config.assembly.k_inner, config.assembly.k_outer) / (h * h)) * phi_gp
              : 0.0;

      for (int i = 0; i < n_en; ++i) {
        const double Ni = sh.N[static_cast<std::size_t>(i)];
        const auto& gi = dNdx[static_cast<std::size_t>(i)];
        fe[static_cast<std::size_t>(i)] +=
            Ni * (src + penalty_coeff * config.assembly.body_temperature) * w_detJ;

        if (lump_penalty && penalty_coeff > 0.0) {
          Ke[static_cast<std::size_t>(i * n_en + i)] +=
              penalty_coeff * Ni * w_detJ;
        }

        for (int j = 0; j < n_en; ++j) {
          const double Nj = sh.N[static_cast<std::size_t>(j)];
          const auto& gj = dNdx[static_cast<std::size_t>(j)];
          double entry = k_gp * (gi[0] * gj[0] + gi[1] * gj[1] + gi[2] * gj[2]);
          if (!lump_penalty) {
            entry += penalty_coeff * Ni * Nj;
          }
          Ke[static_cast<std::size_t>(i * n_en + j)] += entry * w_detJ;
        }
      }
    }

    for (int i = 0; i < n_en; ++i) {
      int gi = conn[static_cast<std::size_t>(i)];
      F[static_cast<std::size_t>(gi)] += fe[static_cast<std::size_t>(i)];
      for (int j = 0; j < n_en; ++j) {
        double val = Ke[static_cast<std::size_t>(i * n_en + j)];
        if (std::abs(val) > 1e-16) {
          K_map.add(gi, conn[static_cast<std::size_t>(j)], val);
        }
      }
    }
  }

  assembleNaturalBoundaryConditions3D(result.mesh, config.bcs, K_map, F);
  applyDirichletSymmetric3D(result.mesh, config.bcs, K_map, F);
  CSRMatrix K = CSRMatrix::fromRowMap(K_map, 1e-16);

  auto t_asm_end = std::chrono::steady_clock::now();
  result.assembly_time_ms =
      std::chrono::duration<double, std::milli>(t_asm_end - t_asm_start).count();
  result.matrix_nnz = K.nnz();

  // Initialize guess with exact Dirichlet boundary values.
  result.temperature.assign(static_cast<std::size_t>(n_nodes), 0.0);
  const auto& row_ptr = K.rowPtr();
  const auto& col_idx = K.colIdx();
  for (int i = 0; i < n_nodes; ++i) {
    int start = row_ptr[static_cast<std::size_t>(i)];
    int end = row_ptr[static_cast<std::size_t>(i + 1)];
    if (end - start == 1 && col_idx[static_cast<std::size_t>(start)] == i) {
      result.temperature[static_cast<std::size_t>(i)] =
          F[static_cast<std::size_t>(i)];
    }
  }

  result.solver_stats = solveLinearSystem(K, F, result.temperature,
                                          config.linear_solver);

  if (config.exact_solution) {
    result.exact_temperature.resize(static_cast<std::size_t>(n_nodes));
    result.absolute_error.resize(static_cast<std::size_t>(n_nodes));
    double max_err = 0.0;
    for (int i = 0; i < n_nodes; ++i) {
      const auto& pt = result.mesh.node(i);
      double t_ex = config.exact_solution(pt[0], pt[1], pt[2]);
      double t_fem = result.temperature[static_cast<std::size_t>(i)];
      double err = std::abs(t_fem - t_ex);
      result.exact_temperature[static_cast<std::size_t>(i)] = t_ex;
      result.absolute_error[static_cast<std::size_t>(i)] = err;
      max_err = std::max(max_err, err);
    }

    // Continuous Gauss-integrated L2(Omega) norm to avoid boundary-node weighting bias.
    double l2_num = 0.0;
    double l2_den = 0.0;
    for (int e = 0; e < n_elems; ++e) {
      const auto& conn = result.mesh.element(e);
      for (std::size_t q = 0; q < quad.size(); ++q) {
        const auto& sh = quad_shapes[q];
        double J[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
        double x_gp = 0.0, y_gp = 0.0, z_gp = 0.0, t_gp = 0.0;
        for (int a = 0; a < n_en; ++a) {
          int nid = conn[static_cast<std::size_t>(a)];
          const auto& pt = result.mesh.node(nid);
          double Na = sh.N[static_cast<std::size_t>(a)];
          const auto& g = sh.dN[static_cast<std::size_t>(a)];
          J[0][0] += g[0] * pt[0]; J[0][1] += g[0] * pt[1]; J[0][2] += g[0] * pt[2];
          J[1][0] += g[1] * pt[0]; J[1][1] += g[1] * pt[1]; J[1][2] += g[1] * pt[2];
          J[2][0] += g[2] * pt[0]; J[2][1] += g[2] * pt[1]; J[2][2] += g[2] * pt[2];
          x_gp += Na * pt[0]; y_gp += Na * pt[1]; z_gp += Na * pt[2];
          t_gp += Na * result.temperature[static_cast<std::size_t>(nid)];
        }
        double invJ[3][3];
        double detJ = invert3x3(J, invJ);
        double w_detJ = quad[q].weight * detJ;
        double t_ex = config.exact_solution(x_gp, y_gp, z_gp);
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

ScalarField3D makeSphericalInclusionExactSolution(double cx, double cy,
                                                  double cz, double radius,
                                                  double k_inner,
                                                  double k_outer) {
  const double a = (k_inner + 2.0 * k_outer) / (3.0 * k_outer);
  const double b = (radius * radius * radius * (k_outer - k_inner)) / (3.0 * k_outer);
  return [cx, cy, cz, radius, a, b](double x, double y, double z) {
    double dx = x - cx;
    double dy = y - cy;
    double dz = z - cz;
    double r = std::sqrt(dx * dx + dy * dy + dz * dz);
    if (r < radius) {
      return dx;
    }
    return a * dx + (b * dx) / (r * r * r);
  };
}

ScalarField3D makeManufacturedSinExactSolution3D() {
  return [](double x, double y, double z) {
    return std::sin(kPi * x) * std::sin(kPi * y) * std::sin(kPi * z);
  };
}

ScalarField3D makeManufacturedSinSource3D(double k) {
  return [k](double x, double y, double z) {
    return 3.0 * k * kPi * kPi *
           std::sin(kPi * x) * std::sin(kPi * y) * std::sin(kPi * z);
  };
}

}  // namespace ibm_thermal
