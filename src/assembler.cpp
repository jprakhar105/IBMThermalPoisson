// =============================================================================
// File: src/assembler.cpp
// Description: Weak-form FEM stiffness/load assembly for the 2D IBM Thermal
//              Poisson equation with Dirichlet, Neumann, and Robin BCs.
// =============================================================================

#include "ibm_thermal/assembler.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "ibm_thermal/finite_element.hpp"

namespace ibm_thermal {

namespace {

/**
 * @brief Integrates natural (Neumann and Robin) boundary conditions on 2D edges.
 *
 * Mathematical Background:
 *   Integrating the diffusion term -div(k grad T) by parts yields the boundary
 *   integral -int_{partial Omega} v * (k dT/dn) dGamma. Substituting
 *   -k dT/dn = q_n on Gamma_N subtracts int_{Gamma_N} N_i q_n dGamma from F,
 *   while substituting -k dT/dn = h(T - T_inf) on Gamma_R adds
 *   int_{Gamma_R} h N_i N_j dGamma to K and int_{Gamma_R} h N_i T_inf dGamma
 *   to F, keeping K symmetric positive definite for h > 0.
 *
 * Args:
 *   mesh: Structured 2D finite element mesh supplying CCW boundary segments.
 *   bcs: Per-edge boundary condition specifications.
 *   K_map: Global sparse stiffness map accumulated in place.
 *   F: Global right-hand-side load vector accumulated in place.
 */
void assembleNaturalBoundaryConditions(const Mesh2D& mesh,
                                       const BoundaryConditionSet& bcs,
                                       SparseRowMap& K_map,
                                       std::vector<double>& F) {
  const int order = mesh.polynomialOrder();
  const auto q1d = getGaussLegendre1D(order == 2 ? 3 : 2);

  std::vector<double> N1d;
  std::vector<double> dN1d;

  for (int e_idx = 0; e_idx < 4; ++e_idx) {
    const auto edge = static_cast<BoundaryEdge>(e_idx);
    const auto& bc = bcs.get(edge);
    if (bc.type == BCType::Dirichlet) continue;

    const auto& segments = mesh.boundarySegments(edge);
    for (const auto& seg : segments) {
      const int n_seg = static_cast<int>(seg.size());
      for (const auto& gp : q1d) {
        evaluateShape1D(order, gp.xi, N1d, dN1d);

        double x_phys = 0.0;
        double y_phys = 0.0;
        double dx_dxi = 0.0;
        double dy_dxi = 0.0;
        for (int a = 0; a < n_seg; ++a) {
          const auto& pt = mesh.node(seg[static_cast<std::size_t>(a)]);
          x_phys += N1d[static_cast<std::size_t>(a)] * pt[0];
          y_phys += N1d[static_cast<std::size_t>(a)] * pt[1];
          dx_dxi += dN1d[static_cast<std::size_t>(a)] * pt[0];
          dy_dxi += dN1d[static_cast<std::size_t>(a)] * pt[1];
        }
        const double ds = std::hypot(dx_dxi, dy_dxi) * gp.weight;

        if (bc.type == BCType::Neumann) {
          // Weak form: F_i -= int_{Gamma_N} N_i * q_n dGamma.
          const double qn = bc.value(x_phys, y_phys);
          for (int a = 0; a < n_seg; ++a) {
            F[static_cast<std::size_t>(seg[static_cast<std::size_t>(a)])] -=
                N1d[static_cast<std::size_t>(a)] * qn * ds;
          }
        } else if (bc.type == BCType::Robin) {
          // Weak form: K_ij += int h N_i N_j dGamma, F_i += int h N_i T_inf dGamma.
          const double h = bc.robin_h;
          const double t_inf = bc.value(x_phys, y_phys);
          for (int a = 0; a < n_seg; ++a) {
            int ga = seg[static_cast<std::size_t>(a)];
            F[static_cast<std::size_t>(ga)] +=
                h * N1d[static_cast<std::size_t>(a)] * t_inf * ds;
            for (int b = 0; b < n_seg; ++b) {
              int gb = seg[static_cast<std::size_t>(b)];
              K_map.add(ga, gb,
                        h * N1d[static_cast<std::size_t>(a)] *
                            N1d[static_cast<std::size_t>(b)] * ds);
            }
          }
        }
      }
    }
  }
}

/**
 * @brief Enforces essential Dirichlet conditions while preserving matrix symmetry.
 *
 * Mathematical Background:
 *   Eliminates known boundary temperatures T_j = g_j from every free row i
 *   by shifting K_ij * g_j to F_i and removing column j, then replaces each
 *   Dirichlet row j with 1.0 * T_j = g_j. This preserves exact symmetry and
 *   positive definiteness of K in O(nnz) time so PCG remains directly valid.
 *
 * Args:
 *   mesh: Structured 2D mesh supplying boundary node indices and coordinates.
 *   bcs: Per-edge boundary condition specifications.
 *   K_map: Global sparse stiffness map modified in place.
 *   F: Global load vector modified in place.
 */
void applyDirichletSymmetric(const Mesh2D& mesh,
                             const BoundaryConditionSet& bcs,
                             SparseRowMap& K_map,
                             std::vector<double>& F) {
  const int n = mesh.numNodes();
  std::vector<bool> is_dirichlet(static_cast<std::size_t>(n), false);
  std::vector<double> dirichlet_val(static_cast<std::size_t>(n), 0.0);

  for (int e_idx = 0; e_idx < 4; ++e_idx) {
    const auto edge = static_cast<BoundaryEdge>(e_idx);
    const auto& bc = bcs.get(edge);
    if (bc.type != BCType::Dirichlet) continue;

    for (int node_id : mesh.boundaryNodes(edge)) {
      const auto& pt = mesh.node(node_id);
      is_dirichlet[static_cast<std::size_t>(node_id)] = true;
      dirichlet_val[static_cast<std::size_t>(node_id)] = bc.value(pt[0], pt[1]);
    }
  }

  auto& rows = K_map.rows();

  // Eliminate known Dirichlet columns from free rows in a single O(nnz) sweep.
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

  // Set Dirichlet rows to identity: 1.0 * T_dof = g_D.
  for (int i = 0; i < n; ++i) {
    if (!is_dirichlet[static_cast<std::size_t>(i)]) continue;
    rows[static_cast<std::size_t>(i)].clear();
    rows[static_cast<std::size_t>(i)][i] = 1.0;
    F[static_cast<std::size_t>(i)] = dirichlet_val[static_cast<std::size_t>(i)];
  }
}

}  // namespace

AssembledSystem assembleThermalSystem(const Mesh2D& mesh,
                                      const GeometryPtr& geometry,
                                      const BoundaryConditionSet& bcs,
                                      const AssemblyConfig& config) {
  if (!std::isfinite(config.k_inner) || !std::isfinite(config.k_outer) ||
      config.k_inner <= 0.0 || config.k_outer <= 0.0) {
    throw std::invalid_argument(
        "assembleThermalSystem: k_inner and k_outer must be finite and strictly positive.");
  }
  if (!std::isfinite(config.interface_width_factor) ||
      config.interface_width_factor <= 0.0) {
    throw std::invalid_argument(
        "assembleThermalSystem: interface_width_factor must be finite and strictly positive.");
  }
  if (!std::isfinite(config.body_temperature)) {
    throw std::invalid_argument(
        "assembleThermalSystem: body_temperature must be finite.");
  }

  auto t_start = std::chrono::steady_clock::now();

  const int n_nodes = mesh.numNodes();
  const int n_elems = mesh.numElements();
  const int n_en = mesh.nodesPerElement();
  const double h = mesh.characteristicSpacing();
  const double eps = config.interface_width_factor * h;

  AssembledSystem sys;
  sys.F.assign(static_cast<std::size_t>(n_nodes), 0.0);
  sys.node_sdf.assign(static_cast<std::size_t>(n_nodes), 1.0);
  sys.node_phi.assign(static_cast<std::size_t>(n_nodes), 0.0);
  sys.node_k.assign(static_cast<std::size_t>(n_nodes), config.k_outer);

  // 1. Evaluate nodal SDF, phase fraction, and conductivity diagnostics.
  if (geometry) {
    for (int i = 0; i < n_nodes; ++i) {
      const auto& pt = mesh.node(i);
      double d = geometry->signedDistance(pt[0], pt[1]);
      double phi = evaluatePhaseFraction(d, config.interface_model, eps);
      sys.node_sdf[static_cast<std::size_t>(i)] = d;
      sys.node_phi[static_cast<std::size_t>(i)] = phi;
      sys.node_k[static_cast<std::size_t>(i)] = evaluateConductivity(
          phi, config.k_inner, config.k_outer, config.blending);
    }
  }

  // 2. Precompute shape functions at all 2D Gauss quadrature points.
  const auto quad = getQuadratureRule2D(mesh.elementType(), config.quadrature_order);
  std::vector<ShapeEval2D> quad_shapes;
  quad_shapes.reserve(quad.size());
  for (const auto& qp : quad) {
    quad_shapes.push_back(evaluateShape2D(mesh.elementType(), qp.xi, qp.eta));
  }

  SparseRowMap K_map(n_nodes);
  std::vector<double> Ke(static_cast<std::size_t>(n_en * n_en), 0.0);
  std::vector<double> fe(static_cast<std::size_t>(n_en), 0.0);
  std::vector<std::array<double, 2>> dNdx(static_cast<std::size_t>(n_en));

  // 3. Element-by-element weak-form integration.
  for (int e = 0; e < n_elems; ++e) {
    const auto& conn = mesh.element(e);
    std::fill(Ke.begin(), Ke.end(), 0.0);
    std::fill(fe.begin(), fe.end(), 0.0);

    // Optional element-wise piecewise conductivity evaluated at element centroid.
    double k_elem_const = config.k_outer;
    double phi_elem_const = 0.0;
    if (geometry && config.interface_model == InterfaceModel::SharpElementWise) {
      double cx = 0.0;
      double cy = 0.0;
      for (int a = 0; a < n_en; ++a) {
        const auto& pt = mesh.node(conn[static_cast<std::size_t>(a)]);
        cx += pt[0];
        cy += pt[1];
      }
      cx /= static_cast<double>(n_en);
      cy /= static_cast<double>(n_en);
      double d_c = geometry->signedDistance(cx, cy);
      phi_elem_const = (d_c < 0.0) ? 1.0 : 0.0;
      k_elem_const = evaluateConductivity(phi_elem_const, config.k_inner,
                                          config.k_outer, config.blending);
    }

    for (std::size_t q = 0; q < quad.size(); ++q) {
      const auto& sh = quad_shapes[q];

      // Compute isoparametric Jacobian J = d(x, y) / d(xi, eta) and physical point.
      double J00 = 0.0, J01 = 0.0, J10 = 0.0, J11 = 0.0;
      double x_gp = 0.0, y_gp = 0.0;
      double phi_interp = 0.0;

      for (int a = 0; a < n_en; ++a) {
        int node_id = conn[static_cast<std::size_t>(a)];
        const auto& pt = mesh.node(node_id);
        double Na = sh.N[static_cast<std::size_t>(a)];
        double dN_dxi = sh.dN[static_cast<std::size_t>(a)][0];
        double dN_deta = sh.dN[static_cast<std::size_t>(a)][1];

        J00 += dN_dxi * pt[0];
        J01 += dN_dxi * pt[1];
        J10 += dN_deta * pt[0];
        J11 += dN_deta * pt[1];
        x_gp += Na * pt[0];
        y_gp += Na * pt[1];
        phi_interp += Na * sys.node_phi[static_cast<std::size_t>(node_id)];
      }

      const double detJ = J00 * J11 - J01 * J10;
      if (detJ <= 0.0) {
        throw std::runtime_error(
            "assembleThermalSystem: non-positive Jacobian determinant encountered.");
      }
      const double inv_detJ = 1.0 / detJ;
      const double invJ00 =  J11 * inv_detJ;
      const double invJ01 = -J01 * inv_detJ;
      const double invJ10 = -J10 * inv_detJ;
      const double invJ11 =  J00 * inv_detJ;

      for (int a = 0; a < n_en; ++a) {
        double dN_dxi = sh.dN[static_cast<std::size_t>(a)][0];
        double dN_deta = sh.dN[static_cast<std::size_t>(a)][1];
        dNdx[static_cast<std::size_t>(a)][0] = invJ00 * dN_dxi + invJ01 * dN_deta;
        dNdx[static_cast<std::size_t>(a)][1] = invJ10 * dN_dxi + invJ11 * dN_deta;
      }

      // Evaluate effective thermal conductivity k(x_gp, y_gp) and phase phi_gp.
      double k_gp = config.k_outer;
      double phi_gp = 0.0;
      if (geometry) {
        if (config.interface_model == InterfaceModel::SharpElementWise) {
          k_gp = k_elem_const;
          phi_gp = phi_elem_const;
        } else if (config.interface_model == InterfaceModel::SharpGaussPoint) {
          double d_gp = geometry->signedDistance(x_gp, y_gp);
          phi_gp = (d_gp < 0.0) ? 1.0 : 0.0;
          k_gp = evaluateConductivity(phi_gp, config.k_inner, config.k_outer,
                                      config.blending);
        } else {
          // DiffuseCosine / DiffuseTanh: isoparametrically interpolated phase.
          phi_gp = std::clamp(phi_interp, 0.0, 1.0);
          k_gp = evaluateConductivity(phi_gp, config.k_inner, config.k_outer,
                                      config.blending);
        }
      }

      const double w_detJ = quad[q].weight * detJ;
      const double src = config.heat_source ? config.heat_source(x_gp, y_gp) : 0.0;

      // Optional IBM Dirichlet penalty term: gamma * phi * (T - T_body) = 0.
      // Row-sum lumping is applied to linear elements (Q1, P1) to preserve the
      // discrete maximum principle and prevent temperature overshoot above T_body.
      // Quadratic elements (Q2, P2) retain the consistent mass form.
      const bool lump_penalty = (mesh.polynomialOrder() == 1);
      const double penalty_coeff =
          (geometry && config.enforce_body_temperature && phi_gp > 1e-6)
              ? (1.0e4 * std::max(config.k_inner, config.k_outer) / (h * h)) * phi_gp
              : 0.0;

      for (int i = 0; i < n_en; ++i) {
        const double Ni = sh.N[static_cast<std::size_t>(i)];
        const double dNi_dx = dNdx[static_cast<std::size_t>(i)][0];
        const double dNi_dy = dNdx[static_cast<std::size_t>(i)][1];
        fe[static_cast<std::size_t>(i)] +=
            Ni * (src + penalty_coeff * config.body_temperature) * w_detJ;

        if (lump_penalty && penalty_coeff > 0.0) {
          Ke[static_cast<std::size_t>(i * n_en + i)] +=
              penalty_coeff * Ni * w_detJ;
        }

        for (int j = 0; j < n_en; ++j) {
          const double Nj = sh.N[static_cast<std::size_t>(j)];
          const double dNj_dx = dNdx[static_cast<std::size_t>(j)][0];
          const double dNj_dy = dNdx[static_cast<std::size_t>(j)][1];
          double entry = k_gp * (dNi_dx * dNj_dx + dNi_dy * dNj_dy);
          if (!lump_penalty) {
            entry += penalty_coeff * Ni * Nj;
          }
          Ke[static_cast<std::size_t>(i * n_en + j)] += entry * w_detJ;
        }
      }
    }

    // Scatter local element stiffness and load into global system.
    for (int i = 0; i < n_en; ++i) {
      int gi = conn[static_cast<std::size_t>(i)];
      sys.F[static_cast<std::size_t>(gi)] += fe[static_cast<std::size_t>(i)];
      for (int j = 0; j < n_en; ++j) {
        double val = Ke[static_cast<std::size_t>(i * n_en + j)];
        if (std::abs(val) > 1e-16) {
          K_map.add(gi, conn[static_cast<std::size_t>(j)], val);
        }
      }
    }
  }

  // 4. Assemble Neumann / Robin boundary integrals, then apply Dirichlet BCs.
  assembleNaturalBoundaryConditions(mesh, bcs, K_map, sys.F);
  applyDirichletSymmetric(mesh, bcs, K_map, sys.F);

  // 5. Convert dynamic hash-map matrix to compact CSR format.
  sys.K = CSRMatrix::fromRowMap(K_map, 1e-16);

  auto t_end = std::chrono::steady_clock::now();
  sys.assembly_time_ms =
      std::chrono::duration<double, std::milli>(t_end - t_start).count();
  return sys;
}

}  // namespace ibm_thermal
