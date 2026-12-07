// =============================================================================
// File: src/finite_element.cpp
// Description: Reference element shape functions and Gauss-Legendre / Dunavant
//              quadrature rules for Q1, Q2, P1, and P2 finite elements.
// =============================================================================

#include "ibm_thermal/finite_element.hpp"

#include <cmath>
#include <stdexcept>

namespace ibm_thermal {

ShapeEval2D evaluateShape2D(ElementType type, double xi, double eta) {
  ShapeEval2D res;
  switch (type) {
    case ElementType::Q1: {
      res.N.resize(4);
      res.dN.resize(4);
      res.N[0] = 0.25 * (1.0 - xi) * (1.0 - eta);
      res.N[1] = 0.25 * (1.0 + xi) * (1.0 - eta);
      res.N[2] = 0.25 * (1.0 + xi) * (1.0 + eta);
      res.N[3] = 0.25 * (1.0 - xi) * (1.0 + eta);

      res.dN[0] = {-0.25 * (1.0 - eta), -0.25 * (1.0 - xi)};
      res.dN[1] = { 0.25 * (1.0 - eta), -0.25 * (1.0 + xi)};
      res.dN[2] = { 0.25 * (1.0 + eta),  0.25 * (1.0 + xi)};
      res.dN[3] = {-0.25 * (1.0 + eta),  0.25 * (1.0 - xi)};
      break;
    }

    case ElementType::Q2: {
      res.N.resize(9);
      res.dN.resize(9);
      const double xi2 = xi * xi;
      const double eta2 = eta * eta;

      // VTK_BIQUADRATIC_QUAD ordering: 0-3 corners, 4-7 mid-edges, 8 center.
      res.N[0] = 0.25 * (xi2 - xi) * (eta2 - eta);
      res.N[1] = 0.25 * (xi2 + xi) * (eta2 - eta);
      res.N[2] = 0.25 * (xi2 + xi) * (eta2 + eta);
      res.N[3] = 0.25 * (xi2 - xi) * (eta2 + eta);
      res.N[4] = 0.50 * (1.0 - xi2) * (eta2 - eta);
      res.N[5] = 0.50 * (xi2 + xi) * (1.0 - eta2);
      res.N[6] = 0.50 * (1.0 - xi2) * (eta2 + eta);
      res.N[7] = 0.50 * (xi2 - xi) * (1.0 - eta2);
      res.N[8] = (1.0 - xi2) * (1.0 - eta2);

      // Partial derivatives [dN/dxi, dN/deta].
      res.dN[0] = {0.25 * (2.0 * xi - 1.0) * (eta2 - eta),
                   0.25 * (xi2 - xi) * (2.0 * eta - 1.0)};
      res.dN[1] = {0.25 * (2.0 * xi + 1.0) * (eta2 - eta),
                   0.25 * (xi2 + xi) * (2.0 * eta - 1.0)};
      res.dN[2] = {0.25 * (2.0 * xi + 1.0) * (eta2 + eta),
                   0.25 * (xi2 + xi) * (2.0 * eta + 1.0)};
      res.dN[3] = {0.25 * (2.0 * xi - 1.0) * (eta2 + eta),
                   0.25 * (xi2 - xi) * (2.0 * eta + 1.0)};
      res.dN[4] = {-xi * (eta2 - eta),
                   0.50 * (1.0 - xi2) * (2.0 * eta - 1.0)};
      res.dN[5] = {0.50 * (2.0 * xi + 1.0) * (1.0 - eta2),
                   -eta * (xi2 + xi)};
      res.dN[6] = {-xi * (eta2 + eta),
                   0.50 * (1.0 - xi2) * (2.0 * eta + 1.0)};
      res.dN[7] = {0.50 * (2.0 * xi - 1.0) * (1.0 - eta2),
                   -eta * (xi2 - xi)};
      res.dN[8] = {-2.0 * xi * (1.0 - eta2),
                   -2.0 * eta * (1.0 - xi2)};
      break;
    }

    case ElementType::P1: {
      res.N.resize(3);
      res.dN.resize(3);
      const double l0 = 1.0 - xi - eta;
      res.N[0] = l0;
      res.N[1] = xi;
      res.N[2] = eta;

      res.dN[0] = {-1.0, -1.0};
      res.dN[1] = { 1.0,  0.0};
      res.dN[2] = { 0.0,  1.0};
      break;
    }

    case ElementType::P2: {
      res.N.resize(6);
      res.dN.resize(6);
      const double l0 = 1.0 - xi - eta;
      const double l1 = xi;
      const double l2 = eta;

      // VTK_QUADRATIC_TRIANGLE ordering: vertices 0,1,2; midpoints 3,4,5.
      res.N[0] = l0 * (2.0 * l0 - 1.0);
      res.N[1] = l1 * (2.0 * l1 - 1.0);
      res.N[2] = l2 * (2.0 * l2 - 1.0);
      res.N[3] = 4.0 * l0 * l1;
      res.N[4] = 4.0 * l1 * l2;
      res.N[5] = 4.0 * l2 * l0;

      res.dN[0] = {1.0 - 4.0 * l0, 1.0 - 4.0 * l0};
      res.dN[1] = {4.0 * l1 - 1.0, 0.0};
      res.dN[2] = {0.0, 4.0 * l2 - 1.0};
      res.dN[3] = {4.0 * (l0 - l1), -4.0 * l1};
      res.dN[4] = {4.0 * l2, 4.0 * l1};
      res.dN[5] = {-4.0 * l2, 4.0 * (l0 - l2)};
      break;
    }
  }
  return res;
}

void evaluateShape1D(int order, double xi, std::vector<double>& N,
                     std::vector<double>& dNdxi) {
  if (order == 1) {
    N = {0.5 * (1.0 - xi), 0.5 * (1.0 + xi)};
    dNdxi = {-0.5, 0.5};
  } else if (order == 2) {
    N = {0.5 * xi * (xi - 1.0), 1.0 - xi * xi, 0.5 * xi * (xi + 1.0)};
    dNdxi = {xi - 0.5, -2.0 * xi, xi + 0.5};
  } else {
    throw std::invalid_argument("evaluateShape1D: order must be 1 or 2.");
  }
}

std::vector<QuadraturePoint1D> getGaussLegendre1D(int num_points) {
  switch (num_points) {
    case 1:
      return {{0.0, 2.0}};
    case 2: {
      const double p = 1.0 / std::sqrt(3.0);
      return {{-p, 1.0}, {p, 1.0}};
    }
    case 3: {
      const double p = std::sqrt(3.0 / 5.0);
      return {{-p, 5.0 / 9.0}, {0.0, 8.0 / 9.0}, {p, 5.0 / 9.0}};
    }
    case 4: {
      const double p1 = std::sqrt((3.0 + 2.0 * std::sqrt(6.0 / 5.0)) / 7.0);
      const double p2 = std::sqrt((3.0 - 2.0 * std::sqrt(6.0 / 5.0)) / 7.0);
      const double w1 = (18.0 - std::sqrt(30.0)) / 36.0;
      const double w2 = (18.0 + std::sqrt(30.0)) / 36.0;
      return {{-p1, w1}, {-p2, w2}, {p2, w2}, {p1, w1}};
    }
    case 5: {
      const double p1 = (1.0 / 3.0) * std::sqrt(5.0 + 2.0 * std::sqrt(10.0 / 7.0));
      const double p2 = (1.0 / 3.0) * std::sqrt(5.0 - 2.0 * std::sqrt(10.0 / 7.0));
      const double w1 = (322.0 - 13.0 * std::sqrt(70.0)) / 900.0;
      const double w2 = (322.0 + 13.0 * std::sqrt(70.0)) / 900.0;
      const double w0 = 128.0 / 225.0;
      return {{-p1, w1}, {-p2, w2}, {0.0, w0}, {p2, w2}, {p1, w1}};
    }
    default:
      throw std::invalid_argument(
          "getGaussLegendre1D: num_points must be between 1 and 5.");
  }
}

std::vector<QuadraturePoint2D> getQuadratureRule2D(ElementType type,
                                                   int quad_order) {
  if (type == ElementType::Q1 || type == ElementType::Q2) {
    int n1d = quad_order;
    if (n1d <= 0) {
      n1d = (type == ElementType::Q1) ? 3 : 4;
    }
    if (n1d < 1 || n1d > 5) {
      throw std::invalid_argument(
          "getQuadratureRule2D: quad_order for Q1/Q2 must be in [1, 5].");
    }
    auto q1d = getGaussLegendre1D(n1d);
    std::vector<QuadraturePoint2D> q2d;
    q2d.reserve(static_cast<std::size_t>(n1d * n1d));
    for (const auto& qy : q1d) {
      for (const auto& qx : q1d) {
        q2d.push_back({qx.xi, qy.xi, qx.weight * qy.weight});
      }
    }
    return q2d;
  }

  // Triangular Dunavant rules on unit reference triangle (area = 0.5).
  int tier = quad_order;
  if (tier <= 0) {
    tier = (type == ElementType::P1) ? 2 : 4;
  }

  if (tier <= 1) {
    // 1-point centroid rule (exact for degree 1).
    return {{1.0 / 3.0, 1.0 / 3.0, 0.5}};
  }
  if (tier == 2) {
    // 3-point symmetric rule (exact for degree 2).
    return {
        {1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0},
        {2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0},
        {1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0},
    };
  }
  if (tier <= 4) {
    // 6-point Dunavant rule (exact for degree 4, strictly positive weights).
    const double a1 = 0.445948490915965;
    const double b1 = 0.108103018168070;
    const double w1 = 0.111690794839005;
    const double a2 = 0.091576213509771;
    const double b2 = 0.816847572980459;
    const double w2 = 0.054975871827661;
    return {
        {a1, a1, w1}, {b1, a1, w1}, {a1, b1, w1},
        {a2, a2, w2}, {b2, a2, w2}, {a2, b2, w2},
    };
  }
  // 7-point Dunavant rule (exact for degree 5, strictly positive weights).
  const double a1 = 0.470142064105115;
  const double b1 = 0.059715871789770;
  const double w1 = 0.066197076394253;
  const double a2 = 0.101286507323456;
  const double b2 = 0.797426985353087;
  const double w2 = 0.062969590272413;
  const double w0 = 0.112500000000000;
  return {
      {1.0 / 3.0, 1.0 / 3.0, w0},
      {a1, a1, w1}, {b1, a1, w1}, {a1, b1, w1},
      {a2, a2, w2}, {b2, a2, w2}, {a2, b2, w2},
  };
}

}  // namespace ibm_thermal
