// =============================================================================
// File: include/ibm_thermal/geometry3d.hpp
// Description: Signed Distance Field (SDF) 3D geometry primitives and
//              Constructive Solid Geometry (CSG) combinators for 3D immersed
//              boundary thermal simulations.
// =============================================================================

#ifndef IBM_THERMAL_GEOMETRY3D_HPP
#define IBM_THERMAL_GEOMETRY3D_HPP

#include <memory>
#include <string>
#include <vector>

#include "ibm_thermal/types.hpp"

namespace ibm_thermal {

/**
 * @brief Abstract base class for 3D immersed geometries via Signed Distance Fields.
 *
 * Mathematical Background:
 *   A closed 3D immersed body Omega_1 subset R^3 is represented implicitly by
 *   its Signed Distance Function d(x, y, z):
 *     - d(x, y, z) < 0  inside Omega_1 (immersed solid),
 *     - d(x, y, z) = 0  on the immersed surface Gamma_I = partial Omega_1,
 *     - d(x, y, z) > 0  in the surrounding matrix Omega_2.
 */
class Geometry3D {
 public:
  virtual ~Geometry3D() = default;

  /**
   * @brief Evaluates the signed distance d(x, y, z) to the immersed surface.
   *
   * Args:
   *   x: X Cartesian coordinate.
   *   y: Y Cartesian coordinate.
   *   z: Z Cartesian coordinate.
   *
   * Returns:
   *   Signed distance value (< 0 inside, 0 on surface, > 0 outside).
   */
  virtual double signedDistance(double x, double y, double z) const = 0;

  /**
   * @brief Returns a descriptive human-readable name for the 3D geometry.
   *
   * Returns:
   *   String describing the geometry type and key parameters.
   */
  virtual std::string name() const = 0;

  /**
   * @brief Tests whether point (x, y, z) lies inside or on the surface.
   *
   * Args:
   *   x: X coordinate.
   *   y: Y coordinate.
   *   z: Z coordinate.
   *
   * Returns:
   *   True if signedDistance(x, y, z) <= 0.0.
   */
  bool contains(double x, double y, double z) const {
    return signedDistance(x, y, z) <= 0.0;
  }
};

using Geometry3DPtr = std::shared_ptr<const Geometry3D>;

// =============================================================================
// 3D Analytic Primitives
// =============================================================================

/**
 * @brief Spherical immersed inclusion: d(x) = ||x - c||_2 - R (exact SDF).
 */
class SphereGeometry3D final : public Geometry3D {
 public:
  /**
   * @brief Constructs a sphere centered at (cx, cy, cz) with radius R.
   *
   * Args:
   *   cx: Center x-coordinate.
   *   cy: Center y-coordinate.
   *   cz: Center z-coordinate.
   *   radius: Sphere radius R > 0.
   *
   * Throws:
   *   std::invalid_argument: If radius <= 0.
   */
  SphereGeometry3D(double cx, double cy, double cz, double radius);

  double signedDistance(double x, double y, double z) const override;
  std::string name() const override;

  double radius() const { return radius_; }

 private:
  double cx_, cy_, cz_, radius_;
};

/**
 * @brief Axis-aligned 3D rectangular prism (box) with exact Euclidean SDF.
 */
class BoxGeometry3D final : public Geometry3D {
 public:
  /**
   * @brief Constructs a 3D box centered at (cx, cy, cz) with full dimensions (lx, ly, lz).
   *
   * Args:
   *   cx: Center x-coordinate.
   *   cy: Center y-coordinate.
   *   cz: Center z-coordinate.
   *   lx: Full length along x (> 0).
   *   ly: Full length along y (> 0).
   *   lz: Full length along z (> 0).
   *
   * Throws:
   *   std::invalid_argument: If any dimension is non-positive.
   */
  BoxGeometry3D(double cx, double cy, double cz, double lx, double ly, double lz);

  double signedDistance(double x, double y, double z) const override;
  std::string name() const override;

 private:
  double cx_, cy_, cz_, hx_, hy_, hz_;
};

/**
 * @brief Finite capped circular cylinder aligned with the z-axis (exact SDF).
 */
class CylinderGeometry3D final : public Geometry3D {
 public:
  /**
   * @brief Constructs a vertical cylinder centered at (cx, cy, cz).
   *
   * Args:
   *   cx: Center x-coordinate.
   *   cy: Center y-coordinate.
   *   cz: Center z-coordinate.
   *   radius: Cylinder radius R > 0.
   *   height: Full cylinder height along z (> 0).
   *
   * Throws:
   *   std::invalid_argument: If radius <= 0 or height <= 0.
   */
  CylinderGeometry3D(double cx, double cy, double cz, double radius, double height);

  double signedDistance(double x, double y, double z) const override;
  std::string name() const override;

 private:
  double cx_, cy_, cz_, radius_, half_height_;
};

/**
 * @brief Axis-aligned 3D ellipsoid with first-order gradient-corrected SDF.
 *
 * Mathematical Background:
 *   Uses the Quilez gradient-normalized approximation
 *     k0 = ||p / r||, k1 = ||p / r^2||, d = k0 * (k0 - 1) / k1,
 *   which is exact on all three principal axes and preserves |grad d| ~= 1
 *   near the surface for uniform diffuse interface smoothing.
 */
class EllipsoidGeometry3D final : public Geometry3D {
 public:
  /**
   * @brief Constructs a 3D ellipsoid centered at (cx, cy, cz) with semi-axes (rx, ry, rz).
   *
   * Args:
   *   cx: Center x-coordinate.
   *   cy: Center y-coordinate.
   *   cz: Center z-coordinate.
   *   rx: Semi-axis along x (> 0).
   *   ry: Semi-axis along y (> 0).
   *   rz: Semi-axis along z (> 0).
   *
   * Throws:
   *   std::invalid_argument: If any semi-axis is non-positive.
   */
  EllipsoidGeometry3D(double cx, double cy, double cz,
                      double rx, double ry, double rz);

  double signedDistance(double x, double y, double z) const override;
  std::string name() const override;

 private:
  double cx_, cy_, cz_, rx_, ry_, rz_;
};

/**
 * @brief 3D Torus centered at (cx, cy, cz) lying in the xy-plane (exact SDF).
 *
 * Mathematical Background:
 *   d(x, y, z) = sqrt((sqrt(dx^2 + dy^2) - R_major)^2 + dz^2) - r_minor.
 */
class TorusGeometry3D final : public Geometry3D {
 public:
  /**
   * @brief Constructs a 3D torus.
   *
   * Args:
   *   cx: Center x-coordinate.
   *   cy: Center y-coordinate.
   *   cz: Center z-coordinate.
   *   major_radius: Distance from center to tube centerline (> 0).
   *   minor_radius: Tube cross-section radius (> 0).
   *
   * Throws:
   *   std::invalid_argument: If either radius is non-positive.
   */
  TorusGeometry3D(double cx, double cy, double cz,
                  double major_radius, double minor_radius);

  double signedDistance(double x, double y, double z) const override;
  std::string name() const override;

 private:
  double cx_, cy_, cz_, major_r_, minor_r_;
};

/**
 * @brief Hollow spherical shell (R_in < r < R_out) with exact Euclidean SDF.
 */
class HollowSphereGeometry3D final : public Geometry3D {
 public:
  /**
   * @brief Constructs a hollow sphere centered at (cx, cy, cz).
   *
   * Args:
   *   cx: Center x-coordinate.
   *   cy: Center y-coordinate.
   *   cz: Center z-coordinate.
   *   inner_radius: Inner cavity radius (> 0).
   *   outer_radius: Outer shell radius (> inner_radius).
   *
   * Throws:
   *   std::invalid_argument: If inner_radius <= 0 or outer_radius <= inner_radius.
   */
  HollowSphereGeometry3D(double cx, double cy, double cz,
                         double inner_radius, double outer_radius);

  double signedDistance(double x, double y, double z) const override;
  std::string name() const override;

 private:
  double cx_, cy_, cz_, r_in_, r_out_;
};

// =============================================================================
// 3D Constructive Solid Geometry (CSG) Combinators & Custom SDF
// =============================================================================

/**
 * @brief 3D CSG Union: d(x) = min_i d_i(x) (with optional C^1 smooth fillet).
 */
class CSGUnion3D final : public Geometry3D {
 public:
  /**
   * @brief Constructs a 3D CSG union of child geometries.
   *
   * Args:
   *   children: Non-empty vector of 3D geometries.
   *   smooth_k: Optional smooth-minimum fillet radius (>= 0.0).
   *
   * Throws:
   *   std::invalid_argument: If children is empty, has nulls, or smooth_k < 0.
   */
  explicit CSGUnion3D(std::vector<Geometry3DPtr> children, double smooth_k = 0.0);

  double signedDistance(double x, double y, double z) const override;
  std::string name() const override;

 private:
  std::vector<Geometry3DPtr> children_;
  double smooth_k_;
};

/**
 * @brief 3D CSG Intersection: d(x) = max(d_A(x), d_B(x)).
 *
 * Scientific Role:
 *   Retains the region belonging simultaneously to both solids A and B.
 */
class CSGIntersection3D final : public Geometry3D {
 public:
  /**
   * @brief Constructs the 3D set intersection lhs cap rhs.
   *
   * Args:
   *   lhs: First 3D geometry A.
   *   rhs: Second 3D geometry B.
   *
   * Throws:
   *   std::invalid_argument: If lhs or rhs is null.
   */
  CSGIntersection3D(Geometry3DPtr lhs, Geometry3DPtr rhs);
  double signedDistance(double x, double y, double z) const override;
  std::string name() const override;

 private:
  Geometry3DPtr lhs_;
  Geometry3DPtr rhs_;
};

/**
 * @brief 3D CSG Difference (base \ cutout): d(x) = max(d_base(x), -d_cutout(x)).
 *
 * Scientific Role:
 *   Carves internal channels, cavities, or cooling passages out of a base solid
 *   while preserving a valid implicit boundary d = 0 for Immersed Boundary FEM.
 */
class CSGDifference3D final : public Geometry3D {
 public:
  /**
   * @brief Constructs the 3D set difference base \ cutout.
   *
   * Args:
   *   base: Base solid geometry A.
   *   cutout: Subtracted cavity geometry B.
   *
   * Throws:
   *   std::invalid_argument: If base or cutout is null.
   */
  CSGDifference3D(Geometry3DPtr base, Geometry3DPtr cutout);
  double signedDistance(double x, double y, double z) const override;
  std::string name() const override;

 private:
  Geometry3DPtr base_;
  Geometry3DPtr cutout_;
};

/**
 * @brief User-defined 3D geometry wrapping an arbitrary SDF callable d(x, y, z).
 */
class CustomGeometry3D final : public Geometry3D {
 public:
  /**
   * @brief Constructs a custom 3D SDF geometry from a user callable.
   *
   * Args:
   *   sdf_func: Callable evaluating signed distance (< 0 inside, > 0 outside).
   *   label: Descriptive label used in CLI logs and VTK/JSON metadata.
   *
   * Throws:
   *   std::invalid_argument: If sdf_func is empty.
   */
  CustomGeometry3D(ScalarField3D sdf_func, std::string label = "CustomSDF3D");
  double signedDistance(double x, double y, double z) const override;
  std::string name() const override;

 private:
  ScalarField3D sdf_;
  std::string label_;
};

}  // namespace ibm_thermal

#endif  // IBM_THERMAL_GEOMETRY3D_HPP
