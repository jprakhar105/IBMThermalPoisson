// =============================================================================
// File: src/mesh.cpp
// Description: Unified structured 2D mesh generation for Q1, Q2, P1, and P2
//              elements with counter-clockwise orientation checks.
// =============================================================================

#include "ibm_thermal/mesh.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <unordered_set>

namespace ibm_thermal {

int Mesh2D::nodesPerElement() const {
  switch (element_type_) {
    case ElementType::Q1: return 4;
    case ElementType::Q2: return 9;
    case ElementType::P1: return 3;
    case ElementType::P2: return 6;
  }
  return 0;
}

double Mesh2D::characteristicSpacing() const {
  if (nx_ <= 0 || ny_ <= 0) return 0.0;
  double dx = (x_max_ - x_min_) / static_cast<double>(nx_);
  double dy = (y_max_ - y_min_) / static_cast<double>(ny_);
  return std::max(dx, dy);
}

Mesh2D Mesh2D::generateStructured(double x_min, double x_max,
                                  double y_min, double y_max,
                                  int nx, int ny,
                                  ElementType element_type) {
  if (x_max <= x_min || y_max <= y_min) {
    throw std::invalid_argument(
        "Mesh2D::generateStructured: requires x_max > x_min and y_max > y_min.");
  }
  if (nx < 1 || ny < 1) {
    throw std::invalid_argument(
        "Mesh2D::generateStructured: requires nx >= 1 and ny >= 1.");
  }

  Mesh2D mesh;
  mesh.x_min_ = x_min;
  mesh.x_max_ = x_max;
  mesh.y_min_ = y_min;
  mesh.y_max_ = y_max;
  mesh.nx_ = nx;
  mesh.ny_ = ny;
  mesh.element_type_ = element_type;

  const int order = mesh.polynomialOrder();  // 1 for Q1/P1, 2 for Q2/P2
  const int nnx = order * nx + 1;
  const int nny = order * ny + 1;
  const double lx = x_max - x_min;
  const double ly = y_max - y_min;

  // 1. Generate nodal coordinates on uniform Cartesian lattice.
  mesh.coords_.resize(static_cast<std::size_t>(nnx * nny));
  for (int j = 0; j < nny; ++j) {
    double y = y_min + ly * static_cast<double>(j) / static_cast<double>(nny - 1);
    for (int i = 0; i < nnx; ++i) {
      double x = x_min + lx * static_cast<double>(i) / static_cast<double>(nnx - 1);
      mesh.coords_[static_cast<std::size_t>(j * nnx + i)] = {x, y};
    }
  }

  // 2. Build element connectivity tables.
  if (element_type == ElementType::Q1) {
    mesh.elements_.reserve(static_cast<std::size_t>(nx * ny));
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        int n0 = j * nnx + i;            // Bottom-Left
        int n1 = j * nnx + (i + 1);      // Bottom-Right
        int n2 = (j + 1) * nnx + (i + 1);// Top-Right
        int n3 = (j + 1) * nnx + i;      // Top-Left
        mesh.elements_.push_back({n0, n1, n2, n3});
      }
    }
  } else if (element_type == ElementType::Q2) {
    mesh.elements_.reserve(static_cast<std::size_t>(nx * ny));
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        int n0 = (2 * j) * nnx + (2 * i);          // BL
        int n1 = (2 * j) * nnx + (2 * i + 2);      // BR
        int n2 = (2 * j + 2) * nnx + (2 * i + 2);  // TR
        int n3 = (2 * j + 2) * nnx + (2 * i);      // TL
        int n4 = (2 * j) * nnx + (2 * i + 1);      // Bottom-Mid
        int n5 = (2 * j + 1) * nnx + (2 * i + 2);  // Right-Mid
        int n6 = (2 * j + 2) * nnx + (2 * i + 1);  // Top-Mid
        int n7 = (2 * j + 1) * nnx + (2 * i);      // Left-Mid
        int n8 = (2 * j + 1) * nnx + (2 * i + 1);  // Center
        mesh.elements_.push_back({n0, n1, n2, n3, n4, n5, n6, n7, n8});
      }
    }
  } else if (element_type == ElementType::P1) {
    mesh.elements_.reserve(static_cast<std::size_t>(2 * nx * ny));
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        int n0 = j * nnx + i;             // BL
        int n1 = j * nnx + (i + 1);       // BR
        int n2 = (j + 1) * nnx + (i + 1); // TR
        int n3 = (j + 1) * nnx + i;       // TL
        // Split along BL-TR diagonal into two strictly CCW triangles.
        mesh.elements_.push_back({n0, n1, n2});
        mesh.elements_.push_back({n0, n2, n3});
      }
    }
  } else if (element_type == ElementType::P2) {
    mesh.elements_.reserve(static_cast<std::size_t>(2 * nx * ny));
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        int n0 = (2 * j) * nnx + (2 * i);          // BL
        int n1 = (2 * j) * nnx + (2 * i + 2);      // BR
        int n2 = (2 * j + 2) * nnx + (2 * i + 2);  // TR
        int n3 = (2 * j + 2) * nnx + (2 * i);      // TL
        int n4 = (2 * j) * nnx + (2 * i + 1);      // Bottom-Mid (mid n0-n1)
        int n5 = (2 * j + 1) * nnx + (2 * i + 2);  // Right-Mid  (mid n1-n2)
        int n6 = (2 * j + 2) * nnx + (2 * i + 1);  // Top-Mid    (mid n2-n3)
        int n7 = (2 * j + 1) * nnx + (2 * i);      // Left-Mid   (mid n3-n0)
        int n8 = (2 * j + 1) * nnx + (2 * i + 1);  // Center     (mid n0-n2)
        // VTK_QUADRATIC_TRIANGLE ordering: [v0, v1, v2, mid(0,1), mid(1,2), mid(2,0)]
        mesh.elements_.push_back({n0, n1, n2, n4, n5, n8});
        mesh.elements_.push_back({n0, n2, n3, n8, n6, n7});
      }
    }
  }

  // 3. Build CCW-ordered boundary edge segments for all 4 domain edges.
  auto& south = mesh.boundary_edges_[static_cast<int>(BoundaryEdge::South)];
  auto& east  = mesh.boundary_edges_[static_cast<int>(BoundaryEdge::East)];
  auto& north = mesh.boundary_edges_[static_cast<int>(BoundaryEdge::North)];
  auto& west  = mesh.boundary_edges_[static_cast<int>(BoundaryEdge::West)];

  south.resize(static_cast<std::size_t>(nx));
  for (int i = 0; i < nx; ++i) {
    if (order == 1) {
      south[i] = {i, i + 1};
    } else {
      south[i] = {2 * i, 2 * i + 1, 2 * i + 2};
    }
  }

  east.resize(static_cast<std::size_t>(ny));
  for (int j = 0; j < ny; ++j) {
    int col = nnx - 1;
    if (order == 1) {
      east[j] = {j * nnx + col, (j + 1) * nnx + col};
    } else {
      east[j] = {(2 * j) * nnx + col, (2 * j + 1) * nnx + col,
                 (2 * j + 2) * nnx + col};
    }
  }

  north.resize(static_cast<std::size_t>(nx));
  for (int i = 0; i < nx; ++i) {
    int base = (nny - 1) * nnx;
    if (order == 1) {
      north[i] = {base + (nx - i), base + (nx - i - 1)};
    } else {
      north[i] = {base + (2 * nx - 2 * i), base + (2 * nx - 2 * i - 1),
                  base + (2 * nx - 2 * i - 2)};
    }
  }

  west.resize(static_cast<std::size_t>(ny));
  for (int j = 0; j < ny; ++j) {
    if (order == 1) {
      west[j] = {(ny - j) * nnx, (ny - j - 1) * nnx};
    } else {
      west[j] = {(2 * ny - 2 * j) * nnx, (2 * ny - 2 * j - 1) * nnx,
                 (2 * ny - 2 * j - 2) * nnx};
    }
  }

  mesh.validateOrientation();
  return mesh;
}

void Mesh2D::validateOrientation() const {
  for (std::size_t e = 0; e < elements_.size(); ++e) {
    const auto& el = elements_[e];
    // Corner vertices 0, 1, 2 define orientation for both quads and triangles.
    const auto& p0 = coords_[static_cast<std::size_t>(el[0])];
    const auto& p1 = coords_[static_cast<std::size_t>(el[1])];
    const auto& p2 = coords_[static_cast<std::size_t>(el[2])];
    double cross = (p1[0] - p0[0]) * (p2[1] - p0[1]) -
                   (p2[0] - p0[0]) * (p1[1] - p0[1]);
    if (cross <= 0.0) {
      throw std::runtime_error(
          "Mesh2D::validateOrientation: degenerate or inverted element detected.");
    }
  }
}

std::vector<int> Mesh2D::boundaryNodes(BoundaryEdge edge) const {
  const auto& segments = boundary_edges_[static_cast<int>(edge)];
  std::vector<int> nodes;
  std::unordered_set<int> seen;
  for (const auto& seg : segments) {
    for (int id : seg) {
      if (seen.insert(id).second) {
        nodes.push_back(id);
      }
    }
  }
  return nodes;
}

}  // namespace ibm_thermal
