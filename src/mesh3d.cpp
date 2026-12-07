// =============================================================================
// File: src/mesh3d.cpp
// Description: Unified structured 3D mesh generation for H1, H2, and T1
//              elements with 6-tet conforming Kuhn subdivision and face patches.
// =============================================================================

#include "ibm_thermal/mesh3d.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <unordered_set>

#include "ibm_thermal/finite_element3d.hpp"

namespace ibm_thermal {

int Mesh3D::nodesPerElement() const {
  switch (element_type_) {
    case ElementType3D::H1: return 8;
    case ElementType3D::H2: return 27;
    case ElementType3D::T1: return 4;
  }
  return 0;
}

double Mesh3D::characteristicSpacing() const {
  if (nx_ <= 0 || ny_ <= 0 || nz_ <= 0) return 0.0;
  double dx = (x_max_ - x_min_) / static_cast<double>(nx_);
  double dy = (y_max_ - y_min_) / static_cast<double>(ny_);
  double dz = (z_max_ - z_min_) / static_cast<double>(nz_);
  return std::max({dx, dy, dz});
}

Mesh3D Mesh3D::generateStructured(double x_min, double x_max,
                                  double y_min, double y_max,
                                  double z_min, double z_max,
                                  int nx, int ny, int nz,
                                  ElementType3D element_type) {
  if (x_max <= x_min || y_max <= y_min || z_max <= z_min) {
    throw std::invalid_argument(
        "Mesh3D::generateStructured: requires max > min on all axes.");
  }
  if (nx < 1 || ny < 1 || nz < 1) {
    throw std::invalid_argument(
        "Mesh3D::generateStructured: requires nx, ny, nz >= 1.");
  }

  Mesh3D mesh;
  mesh.x_min_ = x_min;
  mesh.x_max_ = x_max;
  mesh.y_min_ = y_min;
  mesh.y_max_ = y_max;
  mesh.z_min_ = z_min;
  mesh.z_max_ = z_max;
  mesh.nx_ = nx;
  mesh.ny_ = ny;
  mesh.nz_ = nz;
  mesh.element_type_ = element_type;

  const int order = mesh.polynomialOrder();
  const int nnx = order * nx + 1;
  const int nny = order * ny + 1;
  const int nnz = order * nz + 1;
  const double lx = x_max - x_min;
  const double ly = y_max - y_min;
  const double lz = z_max - z_min;

  auto nodeId = [nnx, nny](int ix, int iy, int iz) -> int {
    return (iz * nny + iy) * nnx + ix;
  };

  // 1. Generate uniform 3D Cartesian node lattice.
  mesh.coords_.resize(static_cast<std::size_t>(nnx * nny * nnz));
  for (int iz = 0; iz < nnz; ++iz) {
    double z = z_min + lz * static_cast<double>(iz) / static_cast<double>(nnz - 1);
    for (int iy = 0; iy < nny; ++iy) {
      double y = y_min + ly * static_cast<double>(iy) / static_cast<double>(nny - 1);
      for (int ix = 0; ix < nnx; ++ix) {
        double x = x_min + lx * static_cast<double>(ix) / static_cast<double>(nnx - 1);
        mesh.coords_[static_cast<std::size_t>(nodeId(ix, iy, iz))] = {x, y, z};
      }
    }
  }

  // 2. Build 3D element connectivity tables.
  if (element_type == ElementType3D::H1) {
    mesh.elements_.reserve(static_cast<std::size_t>(nx * ny * nz));
    for (int k = 0; k < nz; ++k) {
      for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
          mesh.elements_.push_back({
              nodeId(i,     j,     k),      // 0: (-,-,-)
              nodeId(i + 1, j,     k),      // 1: (+,-,-)
              nodeId(i + 1, j + 1, k),      // 2: (+,+,-)
              nodeId(i,     j + 1, k),      // 3: (-,+,-)
              nodeId(i,     j,     k + 1),  // 4: (-,-,+)
              nodeId(i + 1, j,     k + 1),  // 5: (+,-,+)
              nodeId(i + 1, j + 1, k + 1),  // 6: (+,+,+)
              nodeId(i,     j + 1, k + 1)   // 7: (-,+,+)
          });
        }
      }
    }
  } else if (element_type == ElementType3D::H2) {
    mesh.elements_.reserve(static_cast<std::size_t>(nx * ny * nz));
    for (int k = 0; k < nz; ++k) {
      for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
          std::vector<int> conn(27);
          const int cx = 2 * i + 1;
          const int cy = 2 * j + 1;
          const int cz = 2 * k + 1;
          for (int a = 0; a < 27; ++a) {
            const auto& off = kHex27NodeOffsets[static_cast<std::size_t>(a)];
            conn[static_cast<std::size_t>(a)] =
                nodeId(cx + off[0], cy + off[1], cz + off[2]);
          }
          mesh.elements_.push_back(std::move(conn));
        }
      }
    }
  } else if (element_type == ElementType3D::T1) {
    // 6-tetrahedron conforming Kuhn subdivision of each hexahedral voxel.
    mesh.elements_.reserve(static_cast<std::size_t>(6 * nx * ny * nz));
    for (int k = 0; k < nz; ++k) {
      for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
          int c000 = nodeId(i,     j,     k);
          int c100 = nodeId(i + 1, j,     k);
          int c110 = nodeId(i + 1, j + 1, k);
          int c010 = nodeId(i,     j + 1, k);
          int c001 = nodeId(i,     j,     k + 1);
          int c101 = nodeId(i + 1, j,     k + 1);
          int c111 = nodeId(i + 1, j + 1, k + 1);
          int c011 = nodeId(i,     j + 1, k + 1);

          // All 6 tetrahedra oriented with strictly positive signed volume (+V/6).
          mesh.elements_.push_back({c000, c100, c110, c111});
          mesh.elements_.push_back({c000, c100, c111, c101});
          mesh.elements_.push_back({c000, c010, c111, c110});
          mesh.elements_.push_back({c000, c010, c011, c111});
          mesh.elements_.push_back({c000, c001, c101, c111});
          mesh.elements_.push_back({c000, c001, c111, c011});
        }
      }
    }
  }

  // 3. Build 2D boundary surface patches on all 6 faces of the box.
  auto addFacePatches = [&](BoundaryFace3D face, int nu, int nv,
                            auto mapUVToNode) {
    auto& patches = mesh.boundary_faces_[static_cast<int>(face)];
    if (element_type == ElementType3D::H1) {
      patches.reserve(static_cast<std::size_t>(nu * nv));
      for (int v = 0; v < nv; ++v) {
        for (int u = 0; u < nu; ++u) {
          patches.push_back({
              mapUVToNode(u,     v),
              mapUVToNode(u + 1, v),
              mapUVToNode(u + 1, v + 1),
              mapUVToNode(u,     v + 1)
          });
        }
      }
    } else if (element_type == ElementType3D::H2) {
      patches.reserve(static_cast<std::size_t>(nu * nv));
      for (int v = 0; v < nv; ++v) {
        for (int u = 0; u < nu; ++u) {
          int u0 = 2 * u, u1 = 2 * u + 1, u2 = 2 * u + 2;
          int v0 = 2 * v, v1 = 2 * v + 1, v2 = 2 * v + 2;
          // VTK_BIQUADRATIC_QUAD ordering matching evaluateShape2D(Q2).
          patches.push_back({
              mapUVToNode(u0, v0), mapUVToNode(u2, v0),
              mapUVToNode(u2, v2), mapUVToNode(u0, v2),
              mapUVToNode(u1, v0), mapUVToNode(u2, v1),
              mapUVToNode(u1, v2), mapUVToNode(u0, v1),
              mapUVToNode(u1, v1)
          });
        }
      }
    } else {
      // T1: split each face quad along the (0,0)-(1,1) diagonal into 2 P1 triangles.
      patches.reserve(static_cast<std::size_t>(2 * nu * nv));
      for (int v = 0; v < nv; ++v) {
        for (int u = 0; u < nu; ++u) {
          int p00 = mapUVToNode(u,     v);
          int p10 = mapUVToNode(u + 1, v);
          int p11 = mapUVToNode(u + 1, v + 1);
          int p01 = mapUVToNode(u,     v + 1);
          patches.push_back({p00, p10, p11});
          patches.push_back({p00, p11, p01});
        }
      }
    }
  };

  addFacePatches(BoundaryFace3D::XMin, ny, nz,
                 [&](int u, int v) { return nodeId(0, u, v); });
  addFacePatches(BoundaryFace3D::XMax, ny, nz,
                 [&](int u, int v) { return nodeId(nnx - 1, u, v); });
  addFacePatches(BoundaryFace3D::YMin, nx, nz,
                 [&](int u, int v) { return nodeId(u, 0, v); });
  addFacePatches(BoundaryFace3D::YMax, nx, nz,
                 [&](int u, int v) { return nodeId(u, nny - 1, v); });
  addFacePatches(BoundaryFace3D::ZMin, nx, ny,
                 [&](int u, int v) { return nodeId(u, v, 0); });
  addFacePatches(BoundaryFace3D::ZMax, nx, ny,
                 [&](int u, int v) { return nodeId(u, v, nnz - 1); });

  mesh.validateOrientation();
  return mesh;
}

void Mesh3D::validateOrientation() const {
  auto tripleProduct = [](const Point3D& o, const Point3D& a,
                          const Point3D& b, const Point3D& c) {
    double ax = a[0] - o[0], ay = a[1] - o[1], az = a[2] - o[2];
    double bx = b[0] - o[0], by = b[1] - o[1], bz = b[2] - o[2];
    double cx = c[0] - o[0], cy = c[1] - o[1], cz = c[2] - o[2];
    return ax * (by * cz - bz * cy) -
           ay * (bx * cz - bz * cx) +
           az * (bx * cy - by * cx);
  };

  for (const auto& el : elements_) {
    double det = 0.0;
    if (element_type_ == ElementType3D::T1) {
      det = tripleProduct(node(el[0]), node(el[1]), node(el[2]), node(el[3]));
    } else {
      // Hex corners 0->1 (+x), 0->3 (+y), 0->4 (+z) form a right-handed frame.
      det = tripleProduct(node(el[0]), node(el[1]), node(el[3]), node(el[4]));
    }
    if (det <= 0.0) {
      throw std::runtime_error(
          "Mesh3D::validateOrientation: inverted or degenerate 3D element.");
    }
  }
}

std::vector<int> Mesh3D::boundaryNodes(BoundaryFace3D face) const {
  const auto& patches = boundary_faces_[static_cast<int>(face)];
  std::vector<int> nodes;
  std::unordered_set<int> seen;
  for (const auto& p : patches) {
    for (int id : p) {
      if (seen.insert(id).second) {
        nodes.push_back(id);
      }
    }
  }
  return nodes;
}

}  // namespace ibm_thermal
