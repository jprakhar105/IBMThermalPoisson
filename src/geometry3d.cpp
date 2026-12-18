// =============================================================================
// File: src/geometry3d.cpp
// Description: Implementation of 3D Signed Distance Field (SDF) primitives and
//              3D Constructive Solid Geometry (CSG) combinators.
// =============================================================================

#include "ibm_thermal/geometry3d.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace ibm_thermal {

namespace {

double smoothMin3D(double a, double b, double k) {
  if (k <= 0.0) return std::min(a, b);
  double h = std::max(k - std::abs(a - b), 0.0) / k;
  return std::min(a, b) - 0.25 * h * h * k;
}

inline double norm3(double x, double y, double z) {
  return std::sqrt(x * x + y * y + z * z);
}

}  // namespace

// =============================================================================
// SphereGeometry3D
// =============================================================================

SphereGeometry3D::SphereGeometry3D(double cx, double cy, double cz, double radius)
    : cx_(cx), cy_(cy), cz_(cz), radius_(radius) {
  if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(cz) ||
      !std::isfinite(radius) || radius <= 0.0) {
    throw std::invalid_argument(
        "SphereGeometry3D: center must be finite and radius must be > 0.");
  }
}

double SphereGeometry3D::signedDistance(double x, double y, double z) const {
  return norm3(x - cx_, y - cy_, z - cz_) - radius_;
}

std::string SphereGeometry3D::name() const {
  std::ostringstream oss;
  oss << "Sphere(center=(" << cx_ << "," << cy_ << "," << cz_
      << "), R=" << radius_ << ")";
  return oss.str();
}

// =============================================================================
// BoxGeometry3D
// =============================================================================

BoxGeometry3D::BoxGeometry3D(double cx, double cy, double cz,
                             double lx, double ly, double lz)
    : cx_(cx), cy_(cy), cz_(cz), hx_(0.5 * lx), hy_(0.5 * ly), hz_(0.5 * lz) {
  if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(cz) ||
      !std::isfinite(lx) || !std::isfinite(ly) || !std::isfinite(lz) ||
      lx <= 0.0 || ly <= 0.0 || lz <= 0.0) {
    throw std::invalid_argument(
        "BoxGeometry3D: center must be finite and all dimensions must be > 0.");
  }
}

double BoxGeometry3D::signedDistance(double x, double y, double z) const {
  double qx = std::abs(x - cx_) - hx_;
  double qy = std::abs(y - cy_) - hy_;
  double qz = std::abs(z - cz_) - hz_;
  double out = norm3(std::max(qx, 0.0), std::max(qy, 0.0), std::max(qz, 0.0));
  double in = std::min(std::max({qx, qy, qz}), 0.0);
  return out + in;
}

std::string BoxGeometry3D::name() const {
  std::ostringstream oss;
  oss << "Box(center=(" << cx_ << "," << cy_ << "," << cz_
      << "), L=(" << (2.0 * hx_) << "," << (2.0 * hy_) << "," << (2.0 * hz_)
      << "))";
  return oss.str();
}

// =============================================================================
// CylinderGeometry3D
// =============================================================================

CylinderGeometry3D::CylinderGeometry3D(double cx, double cy, double cz,
                                       double radius, double height)
    : cx_(cx), cy_(cy), cz_(cz), radius_(radius), half_height_(0.5 * height) {
  if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(cz) ||
      !std::isfinite(radius) || !std::isfinite(height) ||
      radius <= 0.0 || height <= 0.0) {
    throw std::invalid_argument(
        "CylinderGeometry3D: parameters must be finite and radius/height > 0.");
  }
}

double CylinderGeometry3D::signedDistance(double x, double y, double z) const {
  double dr = std::hypot(x - cx_, y - cy_) - radius_;
  double dz = std::abs(z - cz_) - half_height_;
  double out = std::hypot(std::max(dr, 0.0), std::max(dz, 0.0));
  double in = std::min(std::max(dr, dz), 0.0);
  return out + in;
}

std::string CylinderGeometry3D::name() const {
  std::ostringstream oss;
  oss << "Cylinder(center=(" << cx_ << "," << cy_ << "," << cz_
      << "), R=" << radius_ << ", H=" << (2.0 * half_height_) << ")";
  return oss.str();
}

// =============================================================================
// EllipsoidGeometry3D
// =============================================================================

EllipsoidGeometry3D::EllipsoidGeometry3D(double cx, double cy, double cz,
                                         double rx, double ry, double rz)
    : cx_(cx), cy_(cy), cz_(cz), rx_(rx), ry_(ry), rz_(rz) {
  if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(cz) ||
      !std::isfinite(rx) || !std::isfinite(ry) || !std::isfinite(rz) ||
      rx <= 0.0 || ry <= 0.0 || rz <= 0.0) {
    throw std::invalid_argument(
        "EllipsoidGeometry3D: parameters must be finite and semi-axes > 0.");
  }
}

double EllipsoidGeometry3D::signedDistance(double x, double y, double z) const {
  double px = x - cx_;
  double py = y - cy_;
  double pz = z - cz_;
  double k0 = norm3(px / rx_, py / ry_, pz / rz_);
  if (k0 < 1e-14) {
    return -std::min({rx_, ry_, rz_});
  }
  double k1 = norm3(px / (rx_ * rx_), py / (ry_ * ry_), pz / (rz_ * rz_));
  return k0 * (k0 - 1.0) / k1;
}

std::string EllipsoidGeometry3D::name() const {
  std::ostringstream oss;
  oss << "Ellipsoid(center=(" << cx_ << "," << cy_ << "," << cz_
      << "), r=(" << rx_ << "," << ry_ << "," << rz_ << "))";
  return oss.str();
}

// =============================================================================
// TorusGeometry3D
// =============================================================================

TorusGeometry3D::TorusGeometry3D(double cx, double cy, double cz,
                                 double major_radius, double minor_radius)
    : cx_(cx), cy_(cy), cz_(cz), major_r_(major_radius), minor_r_(minor_radius) {
  if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(cz) ||
      !std::isfinite(major_radius) || !std::isfinite(minor_radius) ||
      major_radius <= 0.0 || minor_radius <= 0.0) {
    throw std::invalid_argument(
        "TorusGeometry3D: parameters must be finite and radii > 0.");
  }
}

double TorusGeometry3D::signedDistance(double x, double y, double z) const {
  double q = std::hypot(x - cx_, y - cy_) - major_r_;
  return std::hypot(q, z - cz_) - minor_r_;
}

std::string TorusGeometry3D::name() const {
  std::ostringstream oss;
  oss << "Torus(center=(" << cx_ << "," << cy_ << "," << cz_
      << "), R=" << major_r_ << ", r=" << minor_r_ << ")";
  return oss.str();
}

// =============================================================================
// HollowSphereGeometry3D
// =============================================================================

HollowSphereGeometry3D::HollowSphereGeometry3D(double cx, double cy, double cz,
                                               double inner_radius,
                                               double outer_radius)
    : cx_(cx), cy_(cy), cz_(cz), r_in_(inner_radius), r_out_(outer_radius) {
  if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(cz) ||
      !std::isfinite(inner_radius) || !std::isfinite(outer_radius) ||
      inner_radius <= 0.0 || outer_radius <= inner_radius) {
    throw std::invalid_argument(
        "HollowSphereGeometry3D: requires finite center and 0 < inner_radius < outer_radius.");
  }
}

double HollowSphereGeometry3D::signedDistance(double x, double y, double z) const {
  double r = norm3(x - cx_, y - cy_, z - cz_);
  return std::max(r - r_out_, r_in_ - r);
}

std::string HollowSphereGeometry3D::name() const {
  std::ostringstream oss;
  oss << "HollowSphere(R_in=" << r_in_ << ", R_out=" << r_out_ << ")";
  return oss.str();
}

// =============================================================================
// 3D CSG Combinators & Custom SDF
// =============================================================================

CSGUnion3D::CSGUnion3D(std::vector<Geometry3DPtr> children, double smooth_k)
    : children_(std::move(children)), smooth_k_(smooth_k) {
  if (children_.empty() || !std::isfinite(smooth_k) || smooth_k < 0.0) {
    throw std::invalid_argument(
        "CSGUnion3D: requires non-empty children and finite smooth_k >= 0.");
  }
  for (const auto& c : children_) {
    if (!c) throw std::invalid_argument("CSGUnion3D: null child geometry.");
  }
}

double CSGUnion3D::signedDistance(double x, double y, double z) const {
  double d = children_[0]->signedDistance(x, y, z);
  for (std::size_t i = 1; i < children_.size(); ++i) {
    d = smoothMin3D(d, children_[i]->signedDistance(x, y, z), smooth_k_);
  }
  return d;
}

std::string CSGUnion3D::name() const {
  std::ostringstream oss;
  oss << "CSGUnion3D(";
  for (std::size_t i = 0; i < children_.size(); ++i) {
    if (i > 0) oss << " U ";
    oss << children_[i]->name();
  }
  oss << ")";
  return oss.str();
}

CSGIntersection3D::CSGIntersection3D(Geometry3DPtr lhs, Geometry3DPtr rhs)
    : lhs_(std::move(lhs)), rhs_(std::move(rhs)) {
  if (!lhs_ || !rhs_) {
    throw std::invalid_argument("CSGIntersection3D: children cannot be null.");
  }
}

double CSGIntersection3D::signedDistance(double x, double y, double z) const {
  return std::max(lhs_->signedDistance(x, y, z), rhs_->signedDistance(x, y, z));
}

std::string CSGIntersection3D::name() const {
  return "CSGIntersection3D(" + lhs_->name() + " & " + rhs_->name() + ")";
}

CSGDifference3D::CSGDifference3D(Geometry3DPtr base, Geometry3DPtr cutout)
    : base_(std::move(base)), cutout_(std::move(cutout)) {
  if (!base_ || !cutout_) {
    throw std::invalid_argument("CSGDifference3D: children cannot be null.");
  }
}

double CSGDifference3D::signedDistance(double x, double y, double z) const {
  return std::max(base_->signedDistance(x, y, z),
                  -cutout_->signedDistance(x, y, z));
}

std::string CSGDifference3D::name() const {
  return "CSGDifference3D(" + base_->name() + " \\ " + cutout_->name() + ")";
}

CustomGeometry3D::CustomGeometry3D(ScalarField3D sdf_func, std::string label)
    : sdf_(std::move(sdf_func)), label_(std::move(label)) {
  if (!sdf_) {
    throw std::invalid_argument("CustomGeometry3D: sdf_func cannot be empty.");
  }
}

double CustomGeometry3D::signedDistance(double x, double y, double z) const {
  return sdf_(x, y, z);
}

std::string CustomGeometry3D::name() const { return label_; }

}  // namespace ibm_thermal
