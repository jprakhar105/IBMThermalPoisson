// =============================================================================
// File: src/finite_element3d.cpp
// Description: Reference 3D Lagrange shape functions and quadrature rules for
//              H1 (8-node hex), H2 (27-node hex), and T1 (4-node tet).
// =============================================================================

#include "ibm_thermal/finite_element3d.hpp"

#include <cmath>
#include <stdexcept>

#include "ibm_thermal/finite_element.hpp"

namespace ibm_thermal {

namespace {

// 1D quadratic Lagrange basis on {-1, 0, +1}: value and derivative.
inline void lagrangeQuad1D(int s, double t, double& val, double& dval) {
  if (s == -1) {
    val = 0.5 * t * (t - 1.0);
    dval = t - 0.5;
  } else if (s == 0) {
    val = 1.0 - t * t;
    dval = -2.0 * t;
  } else {
    val = 0.5 * t * (t + 1.0);
    dval = t + 0.5;
  }
}

}  // namespace

ShapeEval3D evaluateShape3D(ElementType3D type, double xi, double eta,
                            double zeta) {
  ShapeEval3D res;
  switch (type) {
    case ElementType3D::H1: {
      res.N.resize(8);
      res.dN.resize(8);
      for (int a = 0; a < 8; ++a) {
        const double sx = static_cast<double>(kHex27NodeOffsets[static_cast<std::size_t>(a)][0]);
        const double sy = static_cast<double>(kHex27NodeOffsets[static_cast<std::size_t>(a)][1]);
        const double sz = static_cast<double>(kHex27NodeOffsets[static_cast<std::size_t>(a)][2]);

        const double lx = 1.0 + sx * xi;
        const double ly = 1.0 + sy * eta;
        const double lz = 1.0 + sz * zeta;

        res.N[static_cast<std::size_t>(a)] = 0.125 * lx * ly * lz;
        res.dN[static_cast<std::size_t>(a)] = {
            0.125 * sx * ly * lz,
            0.125 * lx * sy * lz,
            0.125 * lx * ly * sz
        };
      }
      break;
    }

    case ElementType3D::H2: {
      res.N.resize(27);
      res.dN.resize(27);
      for (int a = 0; a < 27; ++a) {
        const auto& off = kHex27NodeOffsets[static_cast<std::size_t>(a)];
        double lx, dlx, ly, dly, lz, dlz;
        lagrangeQuad1D(off[0], xi, lx, dlx);
        lagrangeQuad1D(off[1], eta, ly, dly);
        lagrangeQuad1D(off[2], zeta, lz, dlz);

        res.N[static_cast<std::size_t>(a)] = lx * ly * lz;
        res.dN[static_cast<std::size_t>(a)] = {
            dlx * ly * lz,
            lx * dly * lz,
            lx * ly * dlz
        };
      }
      break;
    }

    case ElementType3D::T1: {
      res.N.resize(4);
      res.dN.resize(4);
      res.N[0] = 1.0 - xi - eta - zeta;
      res.N[1] = xi;
      res.N[2] = eta;
      res.N[3] = zeta;

      res.dN[0] = {-1.0, -1.0, -1.0};
      res.dN[1] = { 1.0,  0.0,  0.0};
      res.dN[2] = { 0.0,  1.0,  0.0};
      res.dN[3] = { 0.0,  0.0,  1.0};
      break;
    }
  }
  return res;
}

std::vector<QuadraturePoint3D> getQuadratureRule3D(ElementType3D type,
                                                   int quad_order) {
  if (type == ElementType3D::H1 || type == ElementType3D::H2) {
    int n1d = quad_order;
    if (n1d <= 0) {
      n1d = (type == ElementType3D::H1) ? 2 : 3;
    }
    if (n1d < 1 || n1d > 5) {
      throw std::invalid_argument(
          "getQuadratureRule3D: quad_order for H1/H2 must be in [1, 5].");
    }
    auto q1d = getGaussLegendre1D(n1d);
    std::vector<QuadraturePoint3D> q3d;
    q3d.reserve(static_cast<std::size_t>(n1d * n1d * n1d));
    for (const auto& qz : q1d) {
      for (const auto& qy : q1d) {
        for (const auto& qx : q1d) {
          q3d.push_back({qx.xi, qy.xi, qz.xi,
                         qx.weight * qy.weight * qz.weight});
        }
      }
    }
    return q3d;
  }

  // Tetrahedral quadrature rules on the unit simplex (volume = 1/6).
  int tier = (quad_order <= 0) ? 2 : quad_order;
  if (tier <= 1) {
    // 1-point centroid rule (exact for degree 1).
    return {{0.25, 0.25, 0.25, 1.0 / 6.0}};
  }
  // 4-point symmetric positive-weight rule (exact for degree 2).
  const double a = (5.0 + 3.0 * std::sqrt(5.0)) / 20.0;
  const double b = (5.0 - std::sqrt(5.0)) / 20.0;
  const double w = 1.0 / 24.0;
  return {
      {b, b, b, w},
      {a, b, b, w},
      {b, a, b, w},
      {b, b, a, w}
  };
}

}  // namespace ibm_thermal
