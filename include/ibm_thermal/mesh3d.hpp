// =============================================================================
// File: include/ibm_thermal/mesh3d.hpp
// Description: Unified structured 3D finite element mesh generator supporting
//              H1 (8-node hex), H2 (27-node hex), and T1 (4-node Kuhn tet)
//              elements with boundary face patch extraction.
// =============================================================================

#ifndef IBM_THERMAL_MESH3D_HPP
#define IBM_THERMAL_MESH3D_HPP

#include <array>
#include <vector>

#include "ibm_thermal/types.hpp"

namespace ibm_thermal {

/**
 * @brief Structured 3D rectangular prism background mesh for Immersed Boundary FEM.
 *
 * Supported Element Topologies (matching VTK standard node ordering):
 *   - H1 (8-node hex, VTK_HEXAHEDRON=12): bottom [0..3], top [4..7].
 *   - H2 (27-node hex, VTK_TRIQUADRATIC_HEXAHEDRON=29): corners [0..7],
 *     mid-edges [8..19], face centers [20..25], body center [26].
 *   - T1 (4-node tet, VTK_TETRA=10): 6-tet conforming Kuhn subdivision per
 *     voxel, guaranteeing positive Jacobian determinant on every tetrahedron.
 */
class Mesh3D {
 public:
  Mesh3D() = default;

  /**
   * @brief Generates a structured 3D mesh over [x_min,x_max] x [y_min,y_max] x [z_min,z_max].
   *
   * Args:
   *   x_min: Lower x domain bound.
   *   x_max: Upper x domain bound (> x_min).
   *   y_min: Lower y domain bound.
   *   y_max: Upper y domain bound (> y_min).
   *   z_min: Lower z domain bound.
   *   z_max: Upper z domain bound (> z_min).
   *   nx: Background cells along x (>= 1).
   *   ny: Background cells along y (>= 1).
   *   nz: Background cells along z (>= 1).
   *   element_type: 3D element family (H1, H2, or T1).
   *
   * Returns:
   *   Constructed and orientation-validated Mesh3D instance.
   *
   * Throws:
   *   std::invalid_argument: If domain bounds or cell counts are invalid.
   *   std::runtime_error: If any generated element has non-positive signed volume.
   */
  static Mesh3D generateStructured(double x_min, double x_max,
                                   double y_min, double y_max,
                                   double z_min, double z_max,
                                   int nx, int ny, int nz,
                                   ElementType3D element_type);

  /**
   * @brief Verifies strictly positive Jacobian/signed volume for all 3D elements.
   *
   * Throws:
   *   std::runtime_error: If an inverted or degenerate element is detected.
   */
  void validateOrientation() const;

  /**
   * @brief Returns unique global node indices lying on a given boundary face.
   *
   * Args:
   *   face: Domain face identifier (XMin, XMax, YMin, YMax, ZMin, or ZMax).
   *
   * Returns:
   *   Vector of unique global node indices on that boundary face.
   */
  std::vector<int> boundaryNodes(BoundaryFace3D face) const;

  /**
   * @brief Returns 2D surface element patches on a given boundary face.
   *
   * Patch topology matches the trace of the 3D element:
   *   - H1 -> Q1 (4-node quad)
   *   - H2 -> Q2 (9-node quad)
   *   - T1 -> P1 (3-node triangle)
   *
   * Args:
   *   face: Domain face identifier.
   *
   * Returns:
   *   Reference to vector of node-index lists for each boundary surface patch.
   */
  const std::vector<std::vector<int>>& boundaryPatches(BoundaryFace3D face) const {
    return boundary_faces_[static_cast<int>(face)];
  }

  /// Surface patch 2D element type corresponding to the 3D bulk element.
  ElementType boundaryPatchElementType() const {
    switch (element_type_) {
      case ElementType3D::H1: return ElementType::Q1;
      case ElementType3D::H2: return ElementType::Q2;
      case ElementType3D::T1: return ElementType::P1;
    }
    return ElementType::Q1;
  }

  /// Characteristic mesh spacing h = max(dx, dy, dz).
  double characteristicSpacing() const;

  /// Polynomial order (1 for H1/T1, 2 for H2).
  int polynomialOrder() const {
    return (element_type_ == ElementType3D::H2) ? 2 : 1;
  }

  /// Number of nodes per 3D element (8 for H1, 27 for H2, 4 for T1).
  int nodesPerElement() const;

  // Accessors
  int numNodes() const { return static_cast<int>(coords_.size()); }
  int numElements() const { return static_cast<int>(elements_.size()); }
  int nx() const { return nx_; }
  int ny() const { return ny_; }
  int nz() const { return nz_; }
  int nodesX() const { return polynomialOrder() * nx_ + 1; }
  int nodesY() const { return polynomialOrder() * ny_ + 1; }
  int nodesZ() const { return polynomialOrder() * nz_ + 1; }
  double xMin() const { return x_min_; }
  double xMax() const { return x_max_; }
  double yMin() const { return y_min_; }
  double yMax() const { return y_max_; }
  double zMin() const { return z_min_; }
  double zMax() const { return z_max_; }
  ElementType3D elementType() const { return element_type_; }

  const std::vector<Point3D>& coords() const { return coords_; }
  const Point3D& node(int idx) const { return coords_[static_cast<std::size_t>(idx)]; }
  const std::vector<std::vector<int>>& elements() const { return elements_; }
  const std::vector<int>& element(int idx) const {
    return elements_[static_cast<std::size_t>(idx)];
  }

 private:
  double x_min_ = -1.0, x_max_ = 1.0;
  double y_min_ = -1.0, y_max_ = 1.0;
  double z_min_ = -1.0, z_max_ = 1.0;
  int nx_ = 0, ny_ = 0, nz_ = 0;
  ElementType3D element_type_ = ElementType3D::H1;

  std::vector<Point3D> coords_;
  std::vector<std::vector<int>> elements_;
  std::array<std::vector<std::vector<int>>, 6> boundary_faces_;
};

}  // namespace ibm_thermal

#endif  // IBM_THERMAL_MESH3D_HPP
