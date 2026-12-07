// =============================================================================
// File: include/ibm_thermal/geometry.hpp
// Description: Signed Distance Field (SDF) geometry primitives and Constructive
//              Solid Geometry (CSG) combinators for 2D immersed boundaries.
// =============================================================================

#ifndef IBM_THERMAL_GEOMETRY_HPP
#define IBM_THERMAL_GEOMETRY_HPP

#include <memory>
#include <string>
#include <vector>

#include "ibm_thermal/types.hpp"

namespace ibm_thermal {

/**
 * @brief Abstract base class for 2D immersed geometries via Signed Distance Fields.
 *
 * Mathematical Background:
 *   A closed 2D immersed region Omega_1 subset R^2 is represented implicitly by
 *   its Signed Distance Function (SDF) d(x, y):
 *     - d(x, y) < 0  for points strictly inside Omega_1 (immersed object),
 *     - d(x, y) = 0  for points on the immersed boundary Gamma_I = partial Omega_1,
 *     - d(x, y) > 0  for points strictly outside Omega_1 (surrounding matrix).
 *
 *   For exact Euclidean SDFs, |grad d| = 1 almost everywhere (Eikonal equation),
 *   which guarantees that a diffuse-interface transition layer of half-width eps
 *   has uniform physical thickness 2*eps around the entire boundary.
 */
class Geometry2D {
 public:
  virtual ~Geometry2D() = default;

  /**
   * @brief Evaluates the signed distance d(x, y) to the immersed boundary.
   *
   * Args:
   *   x: Horizontal Cartesian coordinate.
   *   y: Vertical Cartesian coordinate.
   *
   * Returns:
   *   Signed distance value (< 0 inside, 0 on boundary, > 0 outside).
   */
  virtual double signedDistance(double x, double y) const = 0;

  /**
   * @brief Returns a descriptive human-readable name for the geometry.
   *
   * Returns:
   *   String describing the geometry type and its defining parameters.
   */
  virtual std::string name() const = 0;

  /**
   * @brief Tests whether point (x, y) lies inside or on the boundary of the body.
   *
   * Args:
   *   x: Horizontal Cartesian coordinate.
   *   y: Vertical Cartesian coordinate.
   *
   * Returns:
   *   True if signedDistance(x, y) <= 0.0, false otherwise.
   */
  bool contains(double x, double y) const { return signedDistance(x, y) <= 0.0; }
};

using GeometryPtr = std::shared_ptr<const Geometry2D>;

// =============================================================================
// Analytic 2D Primitives
// =============================================================================

/**
 * @brief Circular immersed inclusion: d(x) = ||x - c||_2 - R.
 */
class CircleGeometry final : public Geometry2D {
 public:
  /**
   * @brief Constructs a circular geometry.
   *
   * Args:
   *   cx: X-coordinate of circle center.
   *   cy: Y-coordinate of circle center.
   *   radius: Circle radius R (must be strictly positive).
   *
   * Throws:
   *   std::invalid_argument: If radius <= 0.
   */
  CircleGeometry(double cx, double cy, double radius);

  double signedDistance(double x, double y) const override;
  std::string name() const override;

  double cx() const { return cx_; }
  double cy() const { return cy_; }
  double radius() const { return radius_; }

 private:
  double cx_;
  double cy_;
  double radius_;
};

/**
 * @brief Elliptical immersed inclusion with exact Euclidean SDF via Newton projection.
 *
 * Mathematical Background:
 *   Unlike algebraic approximations (sqrt((x/a)^2 + (y/b)^2) - 1), whose
 *   gradient magnitude varies along the perimeter and distorts diffuse-interface
 *   thickness, this class computes the exact Euclidean distance to the ellipse
 *   (x'/a)^2 + (y'/b)^2 = 1 in the first quadrant using Newton-Raphson iteration.
 */
class EllipseGeometry final : public Geometry2D {
 public:
  /**
   * @brief Constructs an optionally rotated elliptical geometry.
   *
   * Args:
   *   cx: X-coordinate of ellipse center.
   *   cy: Y-coordinate of ellipse center.
   *   semi_major: Semi-axis length along local x'-axis (a > 0).
   *   semi_minor: Semi-axis length along local y'-axis (b > 0).
   *   angle_rad: Counter-clockwise rotation angle in radians (default 0.0).
   *
   * Throws:
   *   std::invalid_argument: If semi_major <= 0 or semi_minor <= 0.
   */
  EllipseGeometry(double cx, double cy, double semi_major, double semi_minor,
                  double angle_rad = 0.0);

  double signedDistance(double x, double y) const override;
  std::string name() const override;

 private:
  double cx_;
  double cy_;
  double a_;
  double b_;
  double angle_rad_;
  double cos_a_;
  double sin_a_;
};

/**
 * @brief Axis-aligned or rotated rectangular immersed inclusion (exact SDF).
 */
class RectangleGeometry final : public Geometry2D {
 public:
  /**
   * @brief Constructs a rectangular geometry.
   *
   * Args:
   *   cx: X-coordinate of rectangle center.
   *   cy: Y-coordinate of rectangle center.
   *   width: Full width along local x'-axis (must be > 0).
   *   height: Full height along local y'-axis (must be > 0).
   *   angle_rad: Counter-clockwise rotation angle in radians (default 0.0).
   *
   * Throws:
   *   std::invalid_argument: If width <= 0 or height <= 0.
   */
  RectangleGeometry(double cx, double cy, double width, double height,
                    double angle_rad = 0.0);

  double signedDistance(double x, double y) const override;
  std::string name() const override;

 private:
  double cx_;
  double cy_;
  double hx_;
  double hy_;
  double angle_rad_;
  double cos_a_;
  double sin_a_;
};

/**
 * @brief Rectangle with filleted (rounded) corners of radius r (exact SDF).
 *
 * Mathematical Background:
 *   Equivalent to the Minkowski sum of a shrunk inner rectangle of half-extents
 *   (hx - r, hy - r) with a disk of radius r, eliminating corner singularities
 *   in thermal flux fields.
 */
class RoundedRectangleGeometry final : public Geometry2D {
 public:
  /**
   * @brief Constructs a rounded rectangular geometry.
   *
   * Args:
   *   cx: X-coordinate of center.
   *   cy: Y-coordinate of center.
   *   width: Full width (> 0).
   *   height: Full height (> 0).
   *   corner_radius: Fillet radius r in [0, 0.5 * min(width, height)].
   *   angle_rad: Counter-clockwise rotation angle in radians (default 0.0).
   *
   * Throws:
   *   std::invalid_argument: If dimensions are non-positive or corner_radius is invalid.
   */
  RoundedRectangleGeometry(double cx, double cy, double width, double height,
                           double corner_radius, double angle_rad = 0.0);

  double signedDistance(double x, double y) const override;
  std::string name() const override;

 private:
  double cx_;
  double cy_;
  double hx_;
  double hy_;
  double radius_;
  double angle_rad_;
  double cos_a_;
  double sin_a_;
};

/**
 * @brief Annular ring (hollow circular cylinder cross-section) with exact SDF.
 *
 * Mathematical Background:
 *   d(x) = max(||x - c|| - R_outer, R_inner - ||x - c||).
 *   Negative inside the annular wall R_inner < r < R_outer.
 */
class AnnulusGeometry final : public Geometry2D {
 public:
  /**
   * @brief Constructs an annular ring geometry.
   *
   * Args:
   *   cx: X-coordinate of center.
   *   cy: Y-coordinate of center.
   *   inner_radius: Inner radius R_in (> 0).
   *   outer_radius: Outer radius R_out (> R_in).
   *
   * Throws:
   *   std::invalid_argument: If inner_radius <= 0 or outer_radius <= inner_radius.
   */
  AnnulusGeometry(double cx, double cy, double inner_radius, double outer_radius);

  double signedDistance(double x, double y) const override;
  std::string name() const override;

 private:
  double cx_;
  double cy_;
  double r_in_;
  double r_out_;
};

/**
 * @brief Arbitrary simple closed 2D polygon with exact Euclidean SDF.
 *
 * Mathematical Background:
 *   Computes the exact minimum Euclidean distance to all polygon edges and
 *   determines the interior sign via the even-odd ray-crossing rule.
 */
class PolygonGeometry : public Geometry2D {
 public:
  /**
   * @brief Constructs a simple polygon from an ordered list of vertices.
   *
   * Args:
   *   vertices: Ordered 2D vertex coordinates (minimum 3 vertices).
   *   label: Optional human-readable label (default "Polygon").
   *
   * Throws:
   *   std::invalid_argument: If vertices.size() < 3.
   */
  explicit PolygonGeometry(std::vector<Point2D> vertices,
                           std::string label = "Polygon");

  double signedDistance(double x, double y) const override;
  std::string name() const override;

  const std::vector<Point2D>& vertices() const { return vertices_; }

 private:
  std::vector<Point2D> vertices_;
  std::string label_;
};

/**
 * @brief Factory helper creating a regular N-sided polygon (e.g., triangle, hexagon).
 *
 * Args:
 *   cx: X-coordinate of center.
 *   cy: Y-coordinate of center.
 *   circumradius: Distance from center to each vertex (> 0).
 *   num_sides: Number of polygon sides (must be >= 3).
 *   angle_rad: Initial vertex angle offset in radians (default 0.0).
 *
 * Returns:
 *   Shared pointer to the constructed PolygonGeometry.
 *
 * Throws:
 *   std::invalid_argument: If circumradius <= 0 or num_sides < 3.
 */
GeometryPtr makeRegularPolygon(double cx, double cy, double circumradius,
                               int num_sides, double angle_rad = 0.0);

/**
 * @brief Factory helper creating an N-pointed star polygon.
 *
 * Args:
 *   cx: X-coordinate of center.
 *   cy: Y-coordinate of center.
 *   outer_radius: Radius of outer star tips (> inner_radius).
 *   inner_radius: Radius of inner star valleys (> 0).
 *   num_points: Number of star points (must be >= 3).
 *   angle_rad: Rotation offset in radians (default 0.0).
 *
 * Returns:
 *   Shared pointer to the constructed PolygonGeometry.
 *
 * Throws:
 *   std::invalid_argument: If radii are invalid or num_points < 3.
 */
GeometryPtr makeStarGeometry(double cx, double cy, double outer_radius,
                             double inner_radius, int num_points,
                             double angle_rad = 0.0);

// =============================================================================
// Constructive Solid Geometry (CSG) Combinators & Custom SDF
// =============================================================================

/**
 * @brief CSG Union of two or more geometries: d(x) = min_i d_i(x).
 *
 * Optionally supports polynomial smooth-minimum blending (smooth_k > 0) for
 * C^1-continuous fillets where shapes meet.
 */
class CSGUnion final : public Geometry2D {
 public:
  /**
   * @brief Constructs a CSG union of a collection of child geometries.
   *
   * Args:
   *   children: Non-empty vector of child geometries.
   *   smooth_k: Optional smooth-minimum fillet radius (>= 0.0; 0.0 = exact min).
   *
   * Throws:
   *   std::invalid_argument: If children is empty or contains null pointers,
   *     or if smooth_k < 0.
   */
  explicit CSGUnion(std::vector<GeometryPtr> children, double smooth_k = 0.0);

  double signedDistance(double x, double y) const override;
  std::string name() const override;

 private:
  std::vector<GeometryPtr> children_;
  double smooth_k_;
};

/**
 * @brief CSG Intersection of two geometries: d(x) = max(d_A(x), d_B(x)).
 */
class CSGIntersection final : public Geometry2D {
 public:
  /**
   * @brief Constructs the intersection A cap B.
   *
   * Args:
   *   lhs: First geometry A.
   *   rhs: Second geometry B.
   *
   * Throws:
   *   std::invalid_argument: If lhs or rhs is null.
   */
  CSGIntersection(GeometryPtr lhs, GeometryPtr rhs);

  double signedDistance(double x, double y) const override;
  std::string name() const override;

 private:
  GeometryPtr lhs_;
  GeometryPtr rhs_;
};

/**
 * @brief CSG Difference (subtraction) of two geometries: d(x) = max(d_A(x), -d_B(x)).
 *
 * Represents the region A \ B (points inside A and outside B).
 */
class CSGDifference final : public Geometry2D {
 public:
  /**
   * @brief Constructs the set difference base \ cutout.
   *
   * Args:
   *   base: Base geometry A.
   *   cutout: Subtracted geometry B.
   *
   * Throws:
   *   std::invalid_argument: If base or cutout is null.
   */
  CSGDifference(GeometryPtr base, GeometryPtr cutout);

  double signedDistance(double x, double y) const override;
  std::string name() const override;

 private:
  GeometryPtr base_;
  GeometryPtr cutout_;
};

/**
 * @brief Rigid Euclidean transformation (translation + rotation) of a geometry.
 *
 * Since rigid motions are isometries, the transformed SDF remains an exact
 * Euclidean signed distance function.
 */
class TransformedGeometry final : public Geometry2D {
 public:
  /**
   * @brief Constructs a translated and rotated copy of a child geometry.
   *
   * Args:
   *   child: Underlying geometry.
   *   tx: Translation along x-axis.
   *   ty: Translation along y-axis.
   *   angle_rad: Counter-clockwise rotation angle in radians around origin
   *     applied before translation.
   *
   * Throws:
   *   std::invalid_argument: If child is null.
   */
  TransformedGeometry(GeometryPtr child, double tx, double ty,
                      double angle_rad = 0.0);

  double signedDistance(double x, double y) const override;
  std::string name() const override;

 private:
  GeometryPtr child_;
  double tx_;
  double ty_;
  double angle_rad_;
  double cos_a_;
  double sin_a_;
};

/**
 * @brief User-defined geometry wrapping an arbitrary SDF callable d(x, y).
 */
class CustomGeometry final : public Geometry2D {
 public:
  /**
   * @brief Constructs a geometry from a user-supplied SDF lambda or function.
   *
   * Args:
   *   sdf_func: Callable returning signed distance (< 0 inside, > 0 outside).
   *   label: Descriptive name for logging and output headers.
   *
   * Throws:
   *   std::invalid_argument: If sdf_func is empty.
   */
  CustomGeometry(ScalarField2D sdf_func, std::string label = "CustomSDF");

  double signedDistance(double x, double y) const override;
  std::string name() const override;

 private:
  ScalarField2D sdf_;
  std::string label_;
};

// =============================================================================
// Phase Fraction & Effective Conductivity Helpers
// =============================================================================

/**
 * @brief Maps a signed distance d(x) to a phase fraction phi in [0, 1].
 *
 * Mathematical Background:
 *   phi = 1 corresponds to the interior of the immersed body (d < 0),
 *   phi = 0 corresponds to the exterior matrix (d > 0).
 *   For DiffuseCosine, phi(d) is the C^1-smooth trigonometric Heaviside:
 *     phi(d) = 0.5 * (1 - d/eps - (1/pi)*sin(pi*d/eps))  for |d| <= eps.
 *   For DiffuseTanh, phi(d) is the C^inf-smooth hyperbolic tangent profile:
 *     phi(d) = 0.5 * (1 - tanh(2*d/eps)).
 *   For Sharp* models, phi(d) = (d < 0) ? 1.0 : 0.0.
 *
 * Args:
 *   signed_distance: Signed distance d(x, y) to the immersed boundary.
 *   model: Interface smoothing model.
 *   interface_half_width: Half-width eps of the diffuse transition layer (> 0
 *     for diffuse models).
 *
 * Returns:
 *   Phase indicator phi in [0, 1].
 */
double evaluatePhaseFraction(double signed_distance, InterfaceModel model,
                             double interface_half_width);

/**
 * @brief Computes effective thermal conductivity k_eff(phi) from phase fraction.
 *
 * Args:
 *   phi: Phase indicator in [0, 1] (1 = inner body k1, 0 = outer matrix k2).
 *   k_inner: Thermal conductivity k1 inside the immersed geometry (> 0).
 *   k_outer: Thermal conductivity k2 in the surrounding domain (> 0).
 *   blending: Arithmetic (Voigt) or Harmonic (Reuss) averaging rule.
 *
 * Returns:
 *   Effective thermal conductivity k_eff > 0.
 */
double evaluateConductivity(double phi, double k_inner, double k_outer,
                            ConductivityBlending blending);

}  // namespace ibm_thermal

#endif  // IBM_THERMAL_GEOMETRY_HPP
