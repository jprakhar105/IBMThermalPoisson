// =============================================================================
// File: include/ibm_thermal/mesh.hpp
// Description: Unified structured 2D finite element mesh generator supporting
//              Q1 (4-node quad), Q2 (9-node quad), P1 (3-node tri), and
//              P2 (6-node tri) elements with boundary edge connectivity.
// =============================================================================

#ifndef IBM_THERMAL_MESH_HPP
#define IBM_THERMAL_MESH_HPP

#include <array>
#include <vector>

#include "ibm_thermal/types.hpp"

namespace ibm_thermal {

/**
 * @brief Structured 2D rectangular background mesh for Immersed Boundary FEM.
 *
 * Scientific Role:
 *   In the Immersed Boundary Method (IBM), a simple body-unfitted structured
 *   Cartesian background mesh discretizes the bounding domain
 *   Omega = [x_min, x_max] x [y_min, y_max], avoiding costly body-fitted
 *   remeshing for complex or evolving immersed geometries.
 *
 * Supported Element Topologies (following VTK standard node ordering):
 *   - Q1 (4-node quad): corners [BL, BR, TR, TL].
 *   - Q2 (9-node quad): corners [BL, BR, TR, TL], mid-edges [B, R, T, L], center.
 *   - P1 (3-node tri):  2 CCW triangles per cell along BL-TR diagonal.
 *   - P2 (6-node tri):  2 CCW quadratic triangles per cell; vertices [0,1,2]
 *     followed by edge midpoints [mid(0,1), mid(1,2), mid(2,0)].
 */
class Mesh2D {
 public:
  /**
   * @brief Default constructor creating an uninitialized empty mesh.
   */
  Mesh2D() = default;

  /**
   * @brief Generates a structured rectangular mesh over [x_min, x_max] x [y_min, y_max].
   *
   * Args:
   *   x_min: Left domain boundary coordinate.
   *   x_max: Right domain boundary coordinate (must be > x_min).
   *   y_min: Bottom domain boundary coordinate.
   *   y_max: Top domain boundary coordinate (must be > y_min).
   *   nx: Number of background cells along x (must be >= 1).
   *   ny: Number of background cells along y (must be >= 1).
   *   element_type: Element family and polynomial order (Q1, Q2, P1, or P2).
   *
   * Returns:
   *   Constructed and orientation-validated Mesh2D instance.
   *
   * Throws:
   *   std::invalid_argument: If domain bounds or cell counts are invalid.
   *   std::runtime_error: If any generated element has non-positive Jacobian area.
   */
  static Mesh2D generateStructured(double x_min, double x_max,
                                   double y_min, double y_max,
                                   int nx, int ny,
                                   ElementType element_type);

  /**
   * @brief Verifies that all elements have positive counter-clockwise orientation.
   *
   * Throws:
   *   std::runtime_error: If any degenerate or inverted element is detected.
   */
  void validateOrientation() const;

  /**
   * @brief Returns unique global node indices lying on a given boundary edge.
   *
   * Args:
   *   edge: Domain boundary edge (South, East, North, or West).
   *
   * Returns:
   *   Ordered list of unique global node indices along the requested edge.
   */
  std::vector<int> boundaryNodes(BoundaryEdge edge) const;

  /**
   * @brief Returns ordered boundary edge segments along a given domain edge.
   *
   * Each segment contains 2 nodes (for Q1/P1) or 3 nodes (for Q2/P2) ordered
   * counter-clockwise along the domain boundary, suitable for 1D Gauss-Legendre
   * line integration of Neumann and Robin boundary conditions.
   *
   * Args:
   *   edge: Domain boundary edge (South, East, North, or West).
   *
   * Returns:
   *   Reference to vector of node-index lists for each boundary edge element.
   */
  const std::vector<std::vector<int>>& boundarySegments(BoundaryEdge edge) const {
    return boundary_edges_[static_cast<int>(edge)];
  }

  /// Characteristic mesh spacing h = max(dx, dy).
  double characteristicSpacing() const;

  /// Polynomial order (1 for Q1/P1, 2 for Q2/P2).
  int polynomialOrder() const {
    return (element_type_ == ElementType::Q2 || element_type_ == ElementType::P2)
               ? 2
               : 1;
  }

  /// Number of nodes per element (4 for Q1, 9 for Q2, 3 for P1, 6 for P2).
  int nodesPerElement() const;

  /// True if the mesh uses triangular elements (P1 or P2).
  bool isTriangular() const {
    return element_type_ == ElementType::P1 || element_type_ == ElementType::P2;
  }

  // Accessors
  int numNodes() const { return static_cast<int>(coords_.size()); }
  int numElements() const { return static_cast<int>(elements_.size()); }
  int nx() const { return nx_; }
  int ny() const { return ny_; }
  double xMin() const { return x_min_; }
  double xMax() const { return x_max_; }
  double yMin() const { return y_min_; }
  double yMax() const { return y_max_; }
  ElementType elementType() const { return element_type_; }

  const std::vector<Point2D>& coords() const { return coords_; }
  const Point2D& node(int idx) const { return coords_[idx]; }
  const std::vector<std::vector<int>>& elements() const { return elements_; }
  const std::vector<int>& element(int idx) const { return elements_[idx]; }

 private:
  double x_min_ = -1.0;
  double x_max_ = 1.0;
  double y_min_ = -1.0;
  double y_max_ = 1.0;
  int nx_ = 0;
  int ny_ = 0;
  ElementType element_type_ = ElementType::Q2;

  std::vector<Point2D> coords_;
  std::vector<std::vector<int>> elements_;
  std::array<std::vector<std::vector<int>>, 4> boundary_edges_;
};

}  // namespace ibm_thermal

#endif  // IBM_THERMAL_MESH_HPP
