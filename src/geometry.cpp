// =============================================================================
// File: src/geometry.cpp
// Description: Implementation of 2D Signed Distance Field (SDF) geometries,
//              CSG combinators, and IBM phase/conductivity evaluators.
// =============================================================================

#include "ibm_thermal/geometry.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace ibm_thermal {

namespace {

// Polynomial smooth minimum for C^1-blended CSG union (Inigo Quilez formula).
double smoothMin(double a, double b, double k) {
  if (k <= 0.0) return std::min(a, b);
  double h = std::max(k - std::abs(a - b), 0.0) / k;
  return std::min(a, b) - 0.25 * h * h * k;
}

// Exact Euclidean distance from point (px, py) to axis-aligned ellipse (a, b)
// in the first quadrant via Newton-Raphson closest-point projection.
double exactEllipseSDF(double px, double py, double a, double b) {
  px = std::abs(px);
  py = std::abs(py);

  // Degenerate circle fast path.
  if (std::abs(a - b) < 1e-14 * std::max(a, b)) {
    return std::hypot(px, py) - a;
  }

  // Handle points directly on the minor/major axes carefully.
  if (a < b) {
    std::swap(a, b);
    std::swap(px, py);
  }

  const double e2 = a * a - b * b;

  // Exact closed-form solution on the major axis inside the evolute
  // (includes the center (0, 0), where t = 0 is a local maximum of distance).
  if (py < 1e-14 && px * a < e2) {
    double cos_t = (a * px) / e2;
    double sin_t = std::sqrt(std::max(0.0, 1.0 - cos_t * cos_t));
    double ex = a * cos_t;
    double ey = b * sin_t;
    return -std::hypot(px - ex, py - ey);
  }

  // Initial guess for parametric angle t in [0, pi/2] on the ellipse.
  double t = std::atan2(a * py, b * px);
  if (t < 1e-6 && py > 0.0) t = 1e-6;

  // Newton-Raphson on F(t) = (a^2 - b^2) cos(t) sin(t) - a*px*sin(t) + b*py*cos(t) = 0.
  for (int iter = 0; iter < 16; ++iter) {
    double ct = std::cos(t);
    double st = std::sin(t);
    double f = e2 * ct * st - a * px * st + b * py * ct;
    double df = e2 * (ct * ct - st * st) - a * px * ct - b * py * st;
    if (std::abs(df) < 1e-15) break;
    double dt = f / df;
    t = std::clamp(t - dt, 0.0, 0.5 * kPi);
    if (std::abs(dt) < 1e-14) break;
  }

  double ex = a * std::cos(t);
  double ey = b * std::sin(t);
  double dist = std::hypot(px - ex, py - ey);

  // Determine sign via normalized ellipse equation (px/a)^2 + (py/b)^2 < 1.
  double norm_r2 = (px / a) * (px / a) + (py / b) * (py / b);
  return (norm_r2 < 1.0) ? -dist : dist;
}

}  // namespace

// =============================================================================
// CircleGeometry
// =============================================================================

CircleGeometry::CircleGeometry(double cx, double cy, double radius)
    : cx_(cx), cy_(cy), radius_(radius) {
  if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(radius) ||
      radius <= 0.0) {
    throw std::invalid_argument(
        "CircleGeometry: center must be finite and radius must be strictly positive.");
  }
}

double CircleGeometry::signedDistance(double x, double y) const {
  return std::hypot(x - cx_, y - cy_) - radius_;
}

std::string CircleGeometry::name() const {
  std::ostringstream oss;
  oss << "Circle(center=(" << cx_ << "," << cy_ << "), R=" << radius_ << ")";
  return oss.str();
}

// =============================================================================
// EllipseGeometry
// =============================================================================

EllipseGeometry::EllipseGeometry(double cx, double cy, double semi_major,
                                 double semi_minor, double angle_rad)
    : cx_(cx),
      cy_(cy),
      a_(semi_major),
      b_(semi_minor),
      angle_rad_(angle_rad),
      cos_a_(std::cos(angle_rad)),
      sin_a_(std::sin(angle_rad)) {
  if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(semi_major) ||
      !std::isfinite(semi_minor) || !std::isfinite(angle_rad) ||
      semi_major <= 0.0 || semi_minor <= 0.0) {
    throw std::invalid_argument(
        "EllipseGeometry: parameters must be finite and semi-axes strictly positive.");
  }
}

double EllipseGeometry::signedDistance(double x, double y) const {
  double dx = x - cx_;
  double dy = y - cy_;
  // Rotate into local ellipse frame by -angle_rad.
  double lx = cos_a_ * dx + sin_a_ * dy;
  double ly = -sin_a_ * dx + cos_a_ * dy;
  return exactEllipseSDF(lx, ly, a_, b_);
}

std::string EllipseGeometry::name() const {
  std::ostringstream oss;
  oss << "Ellipse(center=(" << cx_ << "," << cy_ << "), a=" << a_
      << ", b=" << b_ << ", angle=" << angle_rad_ << ")";
  return oss.str();
}

// =============================================================================
// RectangleGeometry
// =============================================================================

RectangleGeometry::RectangleGeometry(double cx, double cy, double width,
                                     double height, double angle_rad)
    : cx_(cx),
      cy_(cy),
      hx_(0.5 * width),
      hy_(0.5 * height),
      angle_rad_(angle_rad),
      cos_a_(std::cos(angle_rad)),
      sin_a_(std::sin(angle_rad)) {
  if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(width) ||
      !std::isfinite(height) || !std::isfinite(angle_rad) ||
      width <= 0.0 || height <= 0.0) {
    throw std::invalid_argument(
        "RectangleGeometry: parameters must be finite and width/height strictly positive.");
  }
}

double RectangleGeometry::signedDistance(double x, double y) const {
  double dx = x - cx_;
  double dy = y - cy_;
  double lx = cos_a_ * dx + sin_a_ * dy;
  double ly = -sin_a_ * dx + cos_a_ * dy;

  double qx = std::abs(lx) - hx_;
  double qy = std::abs(ly) - hy_;
  double outside_dist = std::hypot(std::max(qx, 0.0), std::max(qy, 0.0));
  double inside_dist = std::min(std::max(qx, qy), 0.0);
  return outside_dist + inside_dist;
}

std::string RectangleGeometry::name() const {
  std::ostringstream oss;
  oss << "Rectangle(center=(" << cx_ << "," << cy_ << "), W=" << (2.0 * hx_)
      << ", H=" << (2.0 * hy_) << ", angle=" << angle_rad_ << ")";
  return oss.str();
}

// =============================================================================
// RoundedRectangleGeometry
// =============================================================================

RoundedRectangleGeometry::RoundedRectangleGeometry(double cx, double cy,
                                                   double width, double height,
                                                   double corner_radius,
                                                   double angle_rad)
    : cx_(cx),
      cy_(cy),
      hx_(0.5 * width),
      hy_(0.5 * height),
      radius_(corner_radius),
      angle_rad_(angle_rad),
      cos_a_(std::cos(angle_rad)),
      sin_a_(std::sin(angle_rad)) {
  if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(width) ||
      !std::isfinite(height) || !std::isfinite(corner_radius) ||
      !std::isfinite(angle_rad) || width <= 0.0 || height <= 0.0) {
    throw std::invalid_argument(
        "RoundedRectangleGeometry: parameters must be finite and width/height strictly positive.");
  }
  if (corner_radius < 0.0 || corner_radius > std::min(hx_, hy_)) {
    throw std::invalid_argument(
        "RoundedRectangleGeometry: corner_radius must be in [0, min(W,H)/2].");
  }
}

double RoundedRectangleGeometry::signedDistance(double x, double y) const {
  double dx = x - cx_;
  double dy = y - cy_;
  double lx = cos_a_ * dx + sin_a_ * dy;
  double ly = -sin_a_ * dx + cos_a_ * dy;

  double qx = std::abs(lx) - (hx_ - radius_);
  double qy = std::abs(ly) - (hy_ - radius_);
  double outside_dist = std::hypot(std::max(qx, 0.0), std::max(qy, 0.0));
  double inside_dist = std::min(std::max(qx, qy), 0.0);
  return outside_dist + inside_dist - radius_;
}

std::string RoundedRectangleGeometry::name() const {
  std::ostringstream oss;
  oss << "RoundedRectangle(center=(" << cx_ << "," << cy_
      << "), W=" << (2.0 * hx_) << ", H=" << (2.0 * hy_) << ", r=" << radius_
      << ")";
  return oss.str();
}

// =============================================================================
// AnnulusGeometry
// =============================================================================

AnnulusGeometry::AnnulusGeometry(double cx, double cy, double inner_radius,
                                 double outer_radius)
    : cx_(cx), cy_(cy), r_in_(inner_radius), r_out_(outer_radius) {
  if (!std::isfinite(cx) || !std::isfinite(cy) ||
      !std::isfinite(inner_radius) || !std::isfinite(outer_radius) ||
      inner_radius <= 0.0 || outer_radius <= inner_radius) {
    throw std::invalid_argument(
        "AnnulusGeometry: requires finite center and 0 < inner_radius < outer_radius.");
  }
}

double AnnulusGeometry::signedDistance(double x, double y) const {
  double r = std::hypot(x - cx_, y - cy_);
  return std::max(r - r_out_, r_in_ - r);
}

std::string AnnulusGeometry::name() const {
  std::ostringstream oss;
  oss << "Annulus(center=(" << cx_ << "," << cy_ << "), R_in=" << r_in_
      << ", R_out=" << r_out_ << ")";
  return oss.str();
}

// =============================================================================
// PolygonGeometry & Factories
// =============================================================================

PolygonGeometry::PolygonGeometry(std::vector<Point2D> vertices,
                                 std::string label)
    : vertices_(std::move(vertices)), label_(std::move(label)) {
  if (vertices_.size() < 3) {
    throw std::invalid_argument(
        "PolygonGeometry: at least 3 vertices are required.");
  }
}

double PolygonGeometry::signedDistance(double x, double y) const {
  const std::size_t n = vertices_.size();
  double min_dist_sq = std::numeric_limits<double>::max();
  bool inside = false;

  for (std::size_t i = 0, j = n - 1; i < n; j = i++) {
    const double ax = vertices_[j][0];
    const double ay = vertices_[j][1];
    const double bx = vertices_[i][0];
    const double by = vertices_[i][1];

    // Squared distance to segment AB.
    double ex = bx - ax;
    double ey = by - ay;
    double wx = x - ax;
    double wy = y - ay;
    double seg_len_sq = ex * ex + ey * ey;
    double t = (seg_len_sq > 1e-30)
                   ? std::clamp((wx * ex + wy * ey) / seg_len_sq, 0.0, 1.0)
                   : 0.0;
    double px = wx - t * ex;
    double py = wy - t * ey;
    min_dist_sq = std::min(min_dist_sq, px * px + py * py);

    // Jordan curve / ray-casting parity test for interior sign.
    bool cond = ((ay > y) != (by > y));
    if (cond) {
      double x_intersect = ax + (y - ay) * (bx - ax) / (by - ay);
      if (x < x_intersect) inside = !inside;
    }
  }

  double dist = std::sqrt(min_dist_sq);
  return inside ? -dist : dist;
}

std::string PolygonGeometry::name() const { return label_; }

GeometryPtr makeRegularPolygon(double cx, double cy, double circumradius,
                               int num_sides, double angle_rad) {
  if (circumradius <= 0.0 || num_sides < 3) {
    throw std::invalid_argument(
        "makeRegularPolygon: requires circumradius > 0 and num_sides >= 3.");
  }
  std::vector<Point2D> verts;
  verts.reserve(static_cast<std::size_t>(num_sides));
  for (int i = 0; i < num_sides; ++i) {
    double theta = angle_rad + (2.0 * kPi * i) / num_sides;
    verts.push_back(
        {cx + circumradius * std::cos(theta), cy + circumradius * std::sin(theta)});
  }
  std::ostringstream oss;
  oss << "RegularPolygon(N=" << num_sides << ", R=" << circumradius << ")";
  return std::make_shared<PolygonGeometry>(std::move(verts), oss.str());
}

GeometryPtr makeStarGeometry(double cx, double cy, double outer_radius,
                             double inner_radius, int num_points,
                             double angle_rad) {
  if (inner_radius <= 0.0 || outer_radius <= inner_radius || num_points < 3) {
    throw std::invalid_argument(
        "makeStarGeometry: requires 0 < inner_radius < outer_radius and num_points >= 3.");
  }
  std::vector<Point2D> verts;
  verts.reserve(static_cast<std::size_t>(2 * num_points));
  for (int i = 0; i < 2 * num_points; ++i) {
    double r = (i % 2 == 0) ? outer_radius : inner_radius;
    double theta = angle_rad + (kPi * i) / num_points;
    verts.push_back({cx + r * std::cos(theta), cy + r * std::sin(theta)});
  }
  std::ostringstream oss;
  oss << "Star(points=" << num_points << ", R_out=" << outer_radius
      << ", R_in=" << inner_radius << ")";
  return std::make_shared<PolygonGeometry>(std::move(verts), oss.str());
}

// =============================================================================
// CSG Combinators & Custom SDF
// =============================================================================

CSGUnion::CSGUnion(std::vector<GeometryPtr> children, double smooth_k)
    : children_(std::move(children)), smooth_k_(smooth_k) {
  if (children_.empty()) {
    throw std::invalid_argument("CSGUnion: children list cannot be empty.");
  }
  if (smooth_k < 0.0) {
    throw std::invalid_argument("CSGUnion: smooth_k must be non-negative.");
  }
  for (const auto& c : children_) {
    if (!c) {
      throw std::invalid_argument("CSGUnion: null child geometry encountered.");
    }
  }
}

double CSGUnion::signedDistance(double x, double y) const {
  double d = children_[0]->signedDistance(x, y);
  for (std::size_t i = 1; i < children_.size(); ++i) {
    d = smoothMin(d, children_[i]->signedDistance(x, y), smooth_k_);
  }
  return d;
}

std::string CSGUnion::name() const {
  std::ostringstream oss;
  oss << "CSGUnion(";
  for (std::size_t i = 0; i < children_.size(); ++i) {
    if (i > 0) oss << " U ";
    oss << children_[i]->name();
  }
  oss << ")";
  return oss.str();
}

CSGIntersection::CSGIntersection(GeometryPtr lhs, GeometryPtr rhs)
    : lhs_(std::move(lhs)), rhs_(std::move(rhs)) {
  if (!lhs_ || !rhs_) {
    throw std::invalid_argument("CSGIntersection: children cannot be null.");
  }
}

double CSGIntersection::signedDistance(double x, double y) const {
  return std::max(lhs_->signedDistance(x, y), rhs_->signedDistance(x, y));
}

std::string CSGIntersection::name() const {
  return "CSGIntersection(" + lhs_->name() + " & " + rhs_->name() + ")";
}

CSGDifference::CSGDifference(GeometryPtr base, GeometryPtr cutout)
    : base_(std::move(base)), cutout_(std::move(cutout)) {
  if (!base_ || !cutout_) {
    throw std::invalid_argument("CSGDifference: children cannot be null.");
  }
}

double CSGDifference::signedDistance(double x, double y) const {
  return std::max(base_->signedDistance(x, y), -cutout_->signedDistance(x, y));
}

std::string CSGDifference::name() const {
  return "CSGDifference(" + base_->name() + " \\ " + cutout_->name() + ")";
}

TransformedGeometry::TransformedGeometry(GeometryPtr child, double tx, double ty,
                                         double angle_rad)
    : child_(std::move(child)),
      tx_(tx),
      ty_(ty),
      angle_rad_(angle_rad),
      cos_a_(std::cos(angle_rad)),
      sin_a_(std::sin(angle_rad)) {
  if (!child_ || !std::isfinite(tx) || !std::isfinite(ty) ||
      !std::isfinite(angle_rad)) {
    throw std::invalid_argument(
        "TransformedGeometry: child cannot be null and transform must be finite.");
  }
}

double TransformedGeometry::signedDistance(double x, double y) const {
  double dx = x - tx_;
  double dy = y - ty_;
  double lx = cos_a_ * dx + sin_a_ * dy;
  double ly = -sin_a_ * dx + cos_a_ * dy;
  return child_->signedDistance(lx, ly);
}

std::string TransformedGeometry::name() const {
  std::ostringstream oss;
  oss << "Transform(" << child_->name() << ", t=(" << tx_ << "," << ty_
      << "), angle=" << angle_rad_ << ")";
  return oss.str();
}

CustomGeometry::CustomGeometry(ScalarField2D sdf_func, std::string label)
    : sdf_(std::move(sdf_func)), label_(std::move(label)) {
  if (!sdf_) {
    throw std::invalid_argument("CustomGeometry: sdf_func cannot be empty.");
  }
}

double CustomGeometry::signedDistance(double x, double y) const {
  return sdf_(x, y);
}

std::string CustomGeometry::name() const { return label_; }

// =============================================================================
// Phase Fraction & Effective Conductivity
// =============================================================================

double evaluatePhaseFraction(double signed_distance, InterfaceModel model,
                             double interface_half_width) {
  switch (model) {
    case InterfaceModel::DiffuseCosine: {
      if (interface_half_width <= 0.0) {
        return (signed_distance < 0.0) ? 1.0 : 0.0;
      }
      if (signed_distance <= -interface_half_width) return 1.0;
      if (signed_distance >= interface_half_width) return 0.0;
      double s = signed_distance / interface_half_width;
      return 0.5 * (1.0 - s - (1.0 / kPi) * std::sin(kPi * s));
    }
    case InterfaceModel::DiffuseTanh: {
      if (interface_half_width <= 0.0) {
        return (signed_distance < 0.0) ? 1.0 : 0.0;
      }
      // Factor of 2 maps d = +/-eps to tanh(+/-2) ~= +/-0.964.
      return 0.5 * (1.0 - std::tanh(2.0 * signed_distance / interface_half_width));
    }
    case InterfaceModel::SharpGaussPoint:
    case InterfaceModel::SharpElementWise:
      return (signed_distance < 0.0) ? 1.0 : 0.0;
  }
  return 0.0;
}

double evaluateConductivity(double phi, double k_inner, double k_outer,
                            ConductivityBlending blending) {
  double p = std::clamp(phi, 0.0, 1.0);
  if (blending == ConductivityBlending::Harmonic) {
    return 1.0 / (p / k_inner + (1.0 - p) / k_outer);
  }
  return p * k_inner + (1.0 - p) * k_outer;
}

}  // namespace ibm_thermal
