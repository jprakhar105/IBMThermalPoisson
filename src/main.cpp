// =============================================================================
// File: src/main.cpp
// Description: Unified 2D/3D command-line interface for IBMThermalPoisson,
//              supporting selectable geometries, elements (Q1/Q2/P1/P2 in 2D;
//              H1/H2/T1 in 3D), IBM models, preconditioners, BCs, convergence
//              studies, and JSON metadata output for the local Web GUI.
// =============================================================================

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "ibm_thermal/boundary_conditions.hpp"
#include "ibm_thermal/geometry.hpp"
#include "ibm_thermal/geometry3d.hpp"
#include "ibm_thermal/io.hpp"
#include "ibm_thermal/solver.hpp"
#include "ibm_thermal/solver3d.hpp"
#include "ibm_thermal/types.hpp"

using namespace ibm_thermal;

namespace {

void printUsage(const char* prog) {
  std::cout
      << "IBMThermalPoisson - 2D & 3D Immersed Boundary Thermal Poisson FEM Solver\n\n"
      << "Usage:\n"
      << "  " << prog << " [options]\n\n"
      << "Options:\n"
      << "  --dim <2|3>           Spatial dimension (default: 2)\n"
      << "  --geometry <name>     Immersed geometry:\n"
      << "                        2D: circle | ellipse | rectangle | rounded_rect |\n"
      << "                            annulus | hexagon | star | csg_demo\n"
      << "                        3D: sphere | box | cylinder | ellipsoid | torus |\n"
      << "                            hollow_sphere | csg_demo\n"
      << "  --cx <double>         Immersed body center X (default: 0.0)\n"
      << "  --cy <double>         Immersed body center Y (default: 0.0)\n"
      << "  --cz <double>         Immersed body center Z in 3D (default: 0.0)\n"
      << "  --radius <double>     Characteristic body radius > 0 (default: 0.5)\n"
      << "  --angle <double>      2D rotation angle in degrees (default: 0.0)\n"
      << "  --csg-spec <str>      Semicolon-separated CSG recipe: op:shape:cx:cy:cz:r:angle\n"
      << "                        where op is base | union | smooth_union | diff | intersect\n"
      << "  --element <type>      Finite element type:\n"
      << "                        2D: Q1 | Q2 | P1 | P2  (default: Q1)\n"
      << "                        3D: H1 | H2 | T1       (default: H1)\n"
      << "  --nx <int>            Elements along x (default: 40 in 2D, 12 in 3D)\n"
      << "  --ny <int>            Elements along y (default: same as nx)\n"
      << "  --nz <int>            Elements along z in 3D (default: same as nx)\n"
      << "  --k1 <double>         Inner body thermal conductivity > 0 (default: 1.0)\n"
      << "  --k2 <double>         Outer matrix thermal conductivity > 0 (default: 10.0)\n"
      << "  --interface <model>   IBM interface model (default: sharp_gauss):\n"
      << "                        sharp_gauss | diffuse_cosine | diffuse_tanh | sharp_element\n"
      << "  --eps-factor <double> Diffuse half-width factor eps/h > 0 (default: 2.0 in 2D, 1.5 in 3D)\n"
      << "  --blending <rule>     Conductivity blending (default: arithmetic):\n"
      << "                        arithmetic | harmonic\n"
      << "  --solver <type>       Linear solver: cg | bicgstab (default: cg)\n"
      << "  --precond <type>      CG preconditioner: none | jacobi | ssor (default: ssor)\n"
      << "  --omega <double>      SSOR relaxation parameter in (0,2) (default: 1.2)\n"
      << "  --tol <double>        Solver relative residual tolerance > 0 (default: 1e-12)\n"
      << "  --max-iters <int>     Maximum Krylov iterations > 0 (default: 20000)\n"
      << "  --bc <preset>         Boundary preset (default: benchmark):\n"
      << "                        benchmark | heated_plate | heated_body | convective | custom\n"
      << "  --wall-bcs <spec>     Per-wall BCs for --bc custom: wall:type:val:h;...\n"
      << "                        2D walls: west|east|south|north; 3D: xmin|xmax|ymin|ymax|zmin|zmax\n"
      << "                        types: dirichlet | neumann | insulated | robin\n"
      << "  --pin-body            In --bc custom mode, also pin immersed solid to --t-body\n"
      << "  --t-body <double>     Target body/hot-wall temperature (default: 100.0)\n"
      << "  --t-fluid <double>    Surrounding fluid/cold-wall temperature (default: 20.0)\n"
      << "  --source <double>     Constant volumetric heat source f (default: 0.0)\n"
      << "  --convergence         Run h-refinement convergence study\n"
      << "  --output <prefix>     Output file prefix for .csv and .vtk (default: results_ibm)\n"
      << "  --json-summary <path> Optional JSON summary file path (used by Web GUI)\n"
      << "  --help                Display this help message\n";
}

double parseFiniteDouble(const std::string& label, const std::string& raw) {
  std::size_t pos = 0;
  double val = std::stod(raw, &pos);
  if (pos != raw.size() || !std::isfinite(val)) {
    throw std::invalid_argument(label + " must be a finite number (got: " + raw + ").");
  }
  return val;
}

int parsePositiveInt(const std::string& label, const std::string& raw) {
  std::size_t pos = 0;
  int val = std::stoi(raw, &pos);
  if (pos != raw.size() || val <= 0) {
    throw std::invalid_argument(label + " must be a positive integer (got: " + raw + ").");
  }
  return val;
}

std::string jsonEscape(const std::string& s) {
  std::string out;
  out.reserve(s.size() + 8);
  for (char c : s) {
    if (c == '\\') out += "\\\\";
    else if (c == '"') out += "\\\"";
    else out += c;
  }
  return out;
}

GeometryPtr buildGeometry2D(const std::string& name, double cx, double cy,
                            double radius, double angle_deg) {
  if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(radius) ||
      !std::isfinite(angle_deg) || radius <= 0.0) {
    throw std::invalid_argument(
        "2D geometry requires finite parameters and radius > 0.");
  }
  const double rad = angle_deg * kPi / 180.0;
  const double r = radius;

  if (name == "circle") {
    return std::make_shared<CircleGeometry>(cx, cy, r);
  }
  if (name == "ellipse") {
    return std::make_shared<EllipseGeometry>(cx, cy, r * 1.25, r * 0.70, rad);
  }
  if (name == "rectangle") {
    return std::make_shared<RectangleGeometry>(cx, cy, r * 1.8, r * 1.0, rad);
  }
  if (name == "rounded_rect") {
    return std::make_shared<RoundedRectangleGeometry>(cx, cy, r * 1.8, r * 1.1,
                                                      r * 0.24, rad);
  }
  if (name == "annulus") {
    return std::make_shared<AnnulusGeometry>(cx, cy, r * 0.52, r * 1.1);
  }
  if (name == "hexagon") {
    return makeRegularPolygon(cx, cy, r * 1.05, 6, rad);
  }
  if (name == "star") {
    return makeStarGeometry(cx, cy, r * 1.18, r * 0.52, 5, rad + kPi / 2.0);
  }
  if (name == "csg_demo") {
    auto left_disk = std::make_shared<CircleGeometry>(-r * 0.55, 0.0, r * 0.82);
    auto right_disk = std::make_shared<CircleGeometry>(r * 0.55, 0.0, r * 0.82);
    auto merged = std::make_shared<CSGUnion>(
        std::vector<GeometryPtr>{left_disk, right_disk}, r * 0.16);
    auto slot = std::make_shared<RectangleGeometry>(0.0, 0.0, r * 0.45, r * 0.9, 0.0);
    auto combined = std::make_shared<CSGDifference>(merged, slot);
    return std::make_shared<TransformedGeometry>(combined, cx, cy, rad);
  }
  throw std::invalid_argument("Unknown 2D geometry preset: " + name);
}

Geometry3DPtr buildGeometry3D(const std::string& name, double cx, double cy,
                              double cz, double radius) {
  if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(cz) ||
      !std::isfinite(radius) || radius <= 0.0) {
    throw std::invalid_argument(
        "3D geometry requires finite parameters and radius > 0.");
  }
  const double r = radius;

  if (name == "sphere") {
    return std::make_shared<SphereGeometry3D>(cx, cy, cz, r);
  }
  if (name == "box") {
    return std::make_shared<BoxGeometry3D>(cx, cy, cz, r * 1.9, r * 1.4, r * 1.2);
  }
  if (name == "cylinder") {
    return std::make_shared<CylinderGeometry3D>(cx, cy, cz, r * 0.85, r * 2.2);
  }
  if (name == "ellipsoid") {
    return std::make_shared<EllipsoidGeometry3D>(cx, cy, cz, r * 1.25, r * 0.88, r * 0.70);
  }
  if (name == "torus") {
    return std::make_shared<TorusGeometry3D>(cx, cy, cz, r * 0.95, r * 0.36);
  }
  if (name == "hollow_sphere") {
    return std::make_shared<HollowSphereGeometry3D>(cx, cy, cz, r * 0.55, r * 1.1);
  }
  if (name == "csg_demo") {
    auto block = std::make_shared<BoxGeometry3D>(cx, cy, cz, r * 2.0, r * 1.7, r * 1.7);
    auto hole = std::make_shared<CylinderGeometry3D>(cx, cy, cz, r * 0.52, r * 2.6);
    return std::make_shared<CSGDifference3D>(block, hole);
  }
  throw std::invalid_argument("Unknown 3D geometry preset: " + name);
}

std::vector<std::string> splitString(const std::string& s, char delim) {
  std::vector<std::string> parts;
  std::stringstream ss(s);
  std::string item;
  while (std::getline(ss, item, delim)) {
    if (!item.empty()) parts.push_back(item);
  }
  return parts;
}

/**
 * @brief Parses a semicolon-separated 2D CSG specification into a GeometryPtr.
 *
 * Scientific Role:
 *   Constructs arbitrary multi-body or perforated 2D immersed domains from CLI
 *   or GUI recipes by folding SDF primitives under exact union, smooth union,
 *   set difference (cutouts), and intersection.
 *
 * Args:
 *   spec: Semicolon-delimited terms of form "op:shape:cx:cy:cz:r:angle".
 *
 * Returns:
 *   Composite 2D SDF GeometryPtr.
 *
 * Throws:
 *   std::invalid_argument: If spec is empty, malformed, or uses an unknown op.
 */
GeometryPtr buildCustomCSG2D(const std::string& spec) {
  auto terms = splitString(spec, ';');
  if (terms.empty()) {
    throw std::invalid_argument("Empty --csg-spec string.");
  }
  GeometryPtr acc = nullptr;
  for (const auto& term : terms) {
    auto tok = splitString(term, ':');
    if (tok.size() < 7) {
      throw std::invalid_argument("Invalid 2D CSG term (need op:shape:cx:cy:cz:r:angle): " + term);
    }
    const std::string& op = tok[0];
    auto part = buildGeometry2D(tok[1],
                                parseFiniteDouble("csg cx", tok[2]),
                                parseFiniteDouble("csg cy", tok[3]),
                                parseFiniteDouble("csg radius", tok[5]),
                                parseFiniteDouble("csg angle", tok[6]));
    if (!acc || op == "base") {
      acc = part;
    } else if (op == "union") {
      acc = std::make_shared<CSGUnion>(std::vector<GeometryPtr>{acc, part}, 0.0);
    } else if (op == "smooth_union") {
      acc = std::make_shared<CSGUnion>(std::vector<GeometryPtr>{acc, part}, 0.08);
    } else if (op == "diff") {
      acc = std::make_shared<CSGDifference>(acc, part);
    } else if (op == "intersect") {
      acc = std::make_shared<CSGIntersection>(acc, part);
    } else {
      throw std::invalid_argument("Unknown CSG operation: " + op);
    }
  }
  return acc;
}

/**
 * @brief Parses a semicolon-separated 3D CSG specification into a Geometry3DPtr.
 *
 * Args:
 *   spec: Semicolon-delimited terms of form "op:shape:cx:cy:cz:r:angle".
 *
 * Returns:
 *   Composite 3D SDF Geometry3DPtr.
 *
 * Throws:
 *   std::invalid_argument: If spec is empty, malformed, or uses an unknown op.
 */
Geometry3DPtr buildCustomCSG3D(const std::string& spec) {
  auto terms = splitString(spec, ';');
  if (terms.empty()) {
    throw std::invalid_argument("Empty --csg-spec string.");
  }
  Geometry3DPtr acc = nullptr;
  for (const auto& term : terms) {
    auto tok = splitString(term, ':');
    if (tok.size() < 7) {
      throw std::invalid_argument("Invalid 3D CSG term (need op:shape:cx:cy:cz:r:angle): " + term);
    }
    const std::string& op = tok[0];
    auto part = buildGeometry3D(tok[1],
                                parseFiniteDouble("csg cx", tok[2]),
                                parseFiniteDouble("csg cy", tok[3]),
                                parseFiniteDouble("csg cz", tok[4]),
                                parseFiniteDouble("csg radius", tok[5]));
    if (!acc || op == "base") {
      acc = part;
    } else if (op == "union") {
      acc = std::make_shared<CSGUnion3D>(std::vector<Geometry3DPtr>{acc, part}, 0.0);
    } else if (op == "smooth_union") {
      acc = std::make_shared<CSGUnion3D>(std::vector<Geometry3DPtr>{acc, part}, 0.08);
    } else if (op == "diff") {
      acc = std::make_shared<CSGDifference3D>(acc, part);
    } else if (op == "intersect") {
      acc = std::make_shared<CSGIntersection3D>(acc, part);
    } else {
      throw std::invalid_argument("Unknown 3D CSG operation: " + op);
    }
  }
  return acc;
}

ElementType parseElement2D(const std::string& s) {
  if (s == "Q1" || s == "q1") return ElementType::Q1;
  if (s == "Q2" || s == "q2") return ElementType::Q2;
  if (s == "P1" || s == "p1") return ElementType::P1;
  if (s == "P2" || s == "p2") return ElementType::P2;
  throw std::invalid_argument("Unknown 2D element type: " + s);
}

ElementType3D parseElement3D(const std::string& s) {
  if (s == "H1" || s == "h1") return ElementType3D::H1;
  if (s == "H2" || s == "h2") return ElementType3D::H2;
  if (s == "T1" || s == "t1") return ElementType3D::T1;
  throw std::invalid_argument("Unknown 3D element type: " + s);
}

InterfaceModel parseInterface(const std::string& s) {
  if (s == "diffuse_cosine") return InterfaceModel::DiffuseCosine;
  if (s == "diffuse_tanh") return InterfaceModel::DiffuseTanh;
  if (s == "sharp_gauss") return InterfaceModel::SharpGaussPoint;
  if (s == "sharp_element") return InterfaceModel::SharpElementWise;
  throw std::invalid_argument("Unknown interface model: " + s);
}

ConductivityBlending parseBlending(const std::string& s) {
  if (s == "arithmetic") return ConductivityBlending::Arithmetic;
  if (s == "harmonic") return ConductivityBlending::Harmonic;
  throw std::invalid_argument("Unknown blending mode: " + s);
}

LinearSolverType parseSolver(const std::string& s) {
  if (s == "cg" || s == "CG") return LinearSolverType::CG;
  if (s == "bicgstab" || s == "BiCGSTAB") return LinearSolverType::BiCGSTAB;
  throw std::invalid_argument("Unknown linear solver: " + s);
}

PreconditionerType parsePrecond(const std::string& s) {
  if (s == "none" || s == "None") return PreconditionerType::None;
  if (s == "jacobi" || s == "Jacobi") return PreconditionerType::Jacobi;
  if (s == "ssor" || s == "SSOR") return PreconditionerType::SSOR;
  throw std::invalid_argument("Unknown preconditioner: " + s);
}

/**
 * @brief Parses a per-wall 2D boundary condition specification string.
 *
 * Scientific Role:
 *   Maps user-supplied Dirichlet, Neumann, insulated, or convective Robin
 *   conditions onto the four edges of the 2D computational box and checks
 *   that the resulting elliptic boundary value problem is well-posed (at least
 *   one Dirichlet/Robin edge or an active IBM solid temperature penalty).
 *
 * Args:
 *   spec: Semicolon-delimited terms of form "wall:type:val:h" where wall is
 *     west|east|south|north and type is dirichlet|neumann|insulated|robin.
 *   pin_body: True if the immersed solid temperature penalty is active.
 *
 * Returns:
 *   Populated BoundaryConditionSet for all four edges.
 *
 * Throws:
 *   std::invalid_argument: On malformed terms, invalid Robin h <= 0, or a
 *     pure-Neumann singular system without a reference temperature.
 */
BoundaryConditionSet parseWallBCs2D(const std::string& spec, bool pin_body) {
  BoundaryConditionSet bcs;
  bcs.set(BoundaryEdge::West, EdgeBoundaryCondition::adiabatic());
  bcs.set(BoundaryEdge::East, EdgeBoundaryCondition::adiabatic());
  bcs.set(BoundaryEdge::South, EdgeBoundaryCondition::adiabatic());
  bcs.set(BoundaryEdge::North, EdgeBoundaryCondition::adiabatic());

  auto terms = splitString(spec, ';');
  if (terms.empty()) {
    throw std::invalid_argument("--wall-bcs cannot be empty when --bc custom is used.");
  }

  for (const auto& term : terms) {
    auto tok = splitString(term, ':');
    if (tok.size() < 2) {
      throw std::invalid_argument("Invalid 2D wall BC term: " + term);
    }
    const std::string& wall = tok[0];
    const std::string& type = tok[1];
    double val = (tok.size() >= 3) ? parseFiniteDouble("wall BC value", tok[2]) : 0.0;
    double h = (tok.size() >= 4) ? parseFiniteDouble("wall BC h", tok[3]) : 5.0;

    BoundaryEdge edge;
    if (wall == "west" || wall == "xmin") edge = BoundaryEdge::West;
    else if (wall == "east" || wall == "xmax") edge = BoundaryEdge::East;
    else if (wall == "south" || wall == "ymin") edge = BoundaryEdge::South;
    else if (wall == "north" || wall == "ymax") edge = BoundaryEdge::North;
    else throw std::invalid_argument("Unknown 2D wall name: " + wall);

    if (type == "dirichlet") {
      bcs.set(edge, EdgeBoundaryCondition::dirichletConst(val));
    } else if (type == "neumann") {
      bcs.set(edge, EdgeBoundaryCondition::neumann([val](double, double) { return val; }));
    } else if (type == "insulated" || type == "adiabatic") {
      bcs.set(edge, EdgeBoundaryCondition::adiabatic());
    } else if (type == "robin") {
      bcs.set(edge, EdgeBoundaryCondition::robin(h, [val](double, double) { return val; }));
    } else {
      throw std::invalid_argument("Unknown wall BC type: " + type);
    }
  }

  bool well_posed = pin_body;
  for (int e = 0; e < 4; ++e) {
    auto t = bcs.get(static_cast<BoundaryEdge>(e)).type;
    if (t == BCType::Dirichlet || t == BCType::Robin) well_posed = true;
  }
  if (!well_posed) {
    throw std::invalid_argument(
        "Custom wall BCs require at least one Dirichlet or Robin wall (or --pin-body) "
        "so the steady-state Poisson problem has a unique solution.");
  }
  return bcs;
}

/**
 * @brief Parses a per-face 3D boundary condition specification string.
 *
 * Scientific Role:
 *   Configures Dirichlet, Neumann, insulated, or Robin convective conditions
 *   independently on the six faces of the 3D background box and verifies
 *   coercivity (existence of a unique steady-state temperature solution).
 *
 * Args:
 *   spec: Semicolon-delimited terms of form "face:type:val:h" where face is
 *     xmin|xmax|ymin|ymax|zmin|zmax (aliases west|east|south|north|back|front).
 *   pin_body: True if the immersed solid temperature penalty is active.
 *
 * Returns:
 *   Populated BoundaryConditionSet3D for all six faces.
 *
 * Throws:
 *   std::invalid_argument: On malformed terms, invalid Robin h <= 0, or a
 *     pure-Neumann singular system without a reference temperature.
 */
BoundaryConditionSet3D parseWallBCs3D(const std::string& spec, bool pin_body) {
  BoundaryConditionSet3D bcs;
  for (int f = 0; f < 6; ++f) {
    bcs.set(static_cast<BoundaryFace3D>(f), FaceBoundaryCondition3D::adiabatic());
  }

  auto terms = splitString(spec, ';');
  if (terms.empty()) {
    throw std::invalid_argument("--wall-bcs cannot be empty when --bc custom is used.");
  }

  for (const auto& term : terms) {
    auto tok = splitString(term, ':');
    if (tok.size() < 2) {
      throw std::invalid_argument("Invalid 3D wall BC term: " + term);
    }
    const std::string& wall = tok[0];
    const std::string& type = tok[1];
    double val = (tok.size() >= 3) ? parseFiniteDouble("wall BC value", tok[2]) : 0.0;
    double h = (tok.size() >= 4) ? parseFiniteDouble("wall BC h", tok[3]) : 5.0;

    BoundaryFace3D face;
    if (wall == "xmin" || wall == "west") face = BoundaryFace3D::XMin;
    else if (wall == "xmax" || wall == "east") face = BoundaryFace3D::XMax;
    else if (wall == "ymin" || wall == "south") face = BoundaryFace3D::YMin;
    else if (wall == "ymax" || wall == "north") face = BoundaryFace3D::YMax;
    else if (wall == "zmin" || wall == "back") face = BoundaryFace3D::ZMin;
    else if (wall == "zmax" || wall == "front") face = BoundaryFace3D::ZMax;
    else throw std::invalid_argument("Unknown 3D face name: " + wall);

    if (type == "dirichlet") {
      bcs.set(face, FaceBoundaryCondition3D::dirichletConst(val));
    } else if (type == "neumann") {
      bcs.set(face, FaceBoundaryCondition3D::neumann(
                        [val](double, double, double) { return val; }));
    } else if (type == "insulated" || type == "adiabatic") {
      bcs.set(face, FaceBoundaryCondition3D::adiabatic());
    } else if (type == "robin") {
      bcs.set(face, FaceBoundaryCondition3D::robin(
                        h, [val](double, double, double) { return val; }));
    } else {
      throw std::invalid_argument("Unknown 3D wall BC type: " + type);
    }
  }

  bool well_posed = pin_body;
  for (int f = 0; f < 6; ++f) {
    auto t = bcs.get(static_cast<BoundaryFace3D>(f)).type;
    if (t == BCType::Dirichlet || t == BCType::Robin) well_posed = true;
  }
  if (!well_posed) {
    throw std::invalid_argument(
        "Custom 3D wall BCs require at least one Dirichlet or Robin face (or --pin-body) "
        "so the steady-state Poisson problem has a unique solution.");
  }
  return bcs;
}

void writeSummaryJSON(const std::string& path, int dim,
                      const std::string& geom_desc,
                      const std::string& elem_name,
                      int nnx, int nny, int nnz,
                      int n_elems, int n_dofs, int matrix_nnz,
                      double asm_ms, const LinearSolverStats& stats,
                      std::optional<double> rel_l2,
                      std::optional<double> max_err,
                      const std::string& csv_path,
                      const std::string& vtk_path) {
  std::ofstream ofs(path);
  if (!ofs.is_open()) return;
  ofs << std::setprecision(10);
  ofs << "{\n"
      << "  \"dim\": " << dim << ",\n"
      << "  \"geometry\": \"" << jsonEscape(geom_desc) << "\",\n"
      << "  \"element\": \"" << jsonEscape(elem_name) << "\",\n"
      << "  \"nodes_x\": " << nnx << ",\n"
      << "  \"nodes_y\": " << nny << ",\n"
      << "  \"nodes_z\": " << nnz << ",\n"
      << "  \"num_elements\": " << n_elems << ",\n"
      << "  \"num_dofs\": " << n_dofs << ",\n"
      << "  \"matrix_nnz\": " << matrix_nnz << ",\n"
      << "  \"assembly_time_ms\": " << asm_ms << ",\n"
      << "  \"solve_time_ms\": " << stats.solve_time_ms << ",\n"
      << "  \"iterations\": " << stats.iterations << ",\n"
      << "  \"converged\": " << (stats.converged ? "true" : "false") << ",\n"
      << "  \"relative_residual\": " << stats.relative_residual << ",\n"
      << "  \"relative_l2_error\": "
      << (rel_l2.has_value() ? std::to_string(*rel_l2) : "null") << ",\n"
      << "  \"max_abs_error\": "
      << (max_err.has_value() ? std::to_string(*max_err) : "null") << ",\n"
      << "  \"csv_path\": \"" << jsonEscape(csv_path) << "\",\n"
      << "  \"vtk_path\": \"" << jsonEscape(vtk_path) << "\"\n"
      << "}\n";
}

}  // namespace

int main(int argc, char* argv[]) {
  try {
    int dim = 2;
    std::string geom_name;
    std::string csg_spec;
    std::string elem_str;
    std::string bc_preset = "benchmark";
    std::string wall_bcs_spec;
    bool pin_body = false;
    std::string output_prefix = "results_ibm";
    std::string json_summary_path;
    bool run_convergence = false;
    bool nx_set = false, ny_set = false, nz_set = false, eps_set = false;
    int nx = 40, ny = 40, nz = 12;
    double cx = 0.0, cy = 0.0, cz = 0.0, radius = 0.5, angle_deg = 0.0;
    double k1 = 1.0, k2 = 10.0, eps_factor = 2.0, const_source = 0.0;
    double t_body = 100.0, t_fluid = 20.0;
    InterfaceModel iface = InterfaceModel::SharpGaussPoint;
    ConductivityBlending blending = ConductivityBlending::Arithmetic;
    LinearSolverConfig lin_cfg;
    lin_cfg.verbose = true;

    for (int i = 1; i < argc; ++i) {
      std::string arg = argv[i];
      auto requireVal = [&](const std::string& flag) -> std::string {
        if (i + 1 >= argc) {
          throw std::invalid_argument("Missing value for flag: " + flag);
        }
        return argv[++i];
      };

      if (arg == "--help" || arg == "-h") {
        printUsage(argv[0]);
        return 0;
      } else if (arg == "--dim") {
        dim = parsePositiveInt(arg, requireVal(arg));
        if (dim != 2 && dim != 3) {
          throw std::invalid_argument("--dim must be 2 or 3.");
        }
      } else if (arg == "--geometry") {
        geom_name = requireVal(arg);
      } else if (arg == "--cx") {
        cx = parseFiniteDouble(arg, requireVal(arg));
      } else if (arg == "--cy") {
        cy = parseFiniteDouble(arg, requireVal(arg));
      } else if (arg == "--cz") {
        cz = parseFiniteDouble(arg, requireVal(arg));
      } else if (arg == "--radius") {
        radius = parseFiniteDouble(arg, requireVal(arg));
      } else if (arg == "--angle") {
        angle_deg = parseFiniteDouble(arg, requireVal(arg));
      } else if (arg == "--csg-spec") {
        csg_spec = requireVal(arg);
      } else if (arg == "--element") {
        elem_str = requireVal(arg);
      } else if (arg == "--nx") {
        nx = parsePositiveInt(arg, requireVal(arg));
        nx_set = true;
      } else if (arg == "--ny") {
        ny = parsePositiveInt(arg, requireVal(arg));
        ny_set = true;
      } else if (arg == "--nz") {
        nz = parsePositiveInt(arg, requireVal(arg));
        nz_set = true;
      } else if (arg == "--k1") {
        k1 = parseFiniteDouble(arg, requireVal(arg));
      } else if (arg == "--k2") {
        k2 = parseFiniteDouble(arg, requireVal(arg));
      } else if (arg == "--interface") {
        iface = parseInterface(requireVal(arg));
      } else if (arg == "--eps-factor") {
        eps_factor = parseFiniteDouble(arg, requireVal(arg));
        eps_set = true;
      } else if (arg == "--blending") {
        blending = parseBlending(requireVal(arg));
      } else if (arg == "--solver") {
        lin_cfg.solver = parseSolver(requireVal(arg));
      } else if (arg == "--precond") {
        lin_cfg.preconditioner = parsePrecond(requireVal(arg));
      } else if (arg == "--omega") {
        lin_cfg.ssor_omega = parseFiniteDouble(arg, requireVal(arg));
      } else if (arg == "--tol") {
        lin_cfg.tolerance = parseFiniteDouble(arg, requireVal(arg));
      } else if (arg == "--max-iters") {
        lin_cfg.max_iterations = parsePositiveInt(arg, requireVal(arg));
      } else if (arg == "--bc") {
        bc_preset = requireVal(arg);
      } else if (arg == "--wall-bcs") {
        wall_bcs_spec = requireVal(arg);
      } else if (arg == "--pin-body") {
        pin_body = true;
      } else if (arg == "--t-body") {
        t_body = parseFiniteDouble(arg, requireVal(arg));
      } else if (arg == "--t-fluid") {
        t_fluid = parseFiniteDouble(arg, requireVal(arg));
      } else if (arg == "--source") {
        const_source = parseFiniteDouble(arg, requireVal(arg));
      } else if (arg == "--convergence") {
        run_convergence = true;
      } else if (arg == "--output") {
        output_prefix = requireVal(arg);
      } else if (arg == "--json-summary") {
        json_summary_path = requireVal(arg);
      } else {
        throw std::invalid_argument("Unrecognized option: " + arg);
      }
    }

    if (radius <= 0.0) {
      throw std::invalid_argument("--radius must be strictly positive.");
    }
    if (eps_factor <= 0.0) {
      throw std::invalid_argument("--eps-factor must be strictly positive.");
    }
    if (k1 <= 0.0 || k2 <= 0.0) {
      throw std::invalid_argument("--k1 and --k2 must be strictly positive.");
    }
    if (lin_cfg.tolerance <= 0.0) {
      throw std::invalid_argument("--tol must be strictly positive.");
    }
    if (lin_cfg.ssor_omega <= 0.0 || lin_cfg.ssor_omega >= 2.0) {
      throw std::invalid_argument("--omega must be strictly in (0, 2).");
    }

    const std::string csv_path = output_prefix + ".csv";
    const std::string vtk_path = output_prefix + ".vtk";
    bool all_converged = true;

    if (dim == 2) {
      if (geom_name.empty()) geom_name = "circle";
      if (elem_str.empty()) elem_str = "Q1";
      if (!nx_set) nx = 40;
      if (!ny_set) ny = nx;
      if (!eps_set) eps_factor = 2.0;

      SimulationConfig config;
      config.nx = nx;
      config.ny = ny;
      config.element_type = parseElement2D(elem_str);
      config.geometry = !csg_spec.empty()
                            ? buildCustomCSG2D(csg_spec)
                            : buildGeometry2D(geom_name, cx, cy, radius, angle_deg);
      config.assembly.k_inner = k1;
      config.assembly.k_outer = k2;
      config.assembly.interface_model = iface;
      config.assembly.blending = blending;
      config.assembly.interface_width_factor = eps_factor;
      config.assembly.heat_source = [const_source](double, double) {
        return const_source;
      };
      config.linear_solver = lin_cfg;

      if (bc_preset == "benchmark") {
        auto exact = makeCircularInclusionExactSolution(cx, cy, radius, k1, k2);
        config.bcs.setAllDirichlet(exact);
        if (csg_spec.empty() && geom_name == "circle" && std::abs(const_source) < 1e-15) {
          config.exact_solution = exact;
        }
      } else if (bc_preset == "heated_plate") {
        config.bcs.set(BoundaryEdge::West, EdgeBoundaryCondition::dirichletConst(t_body));
        config.bcs.set(BoundaryEdge::East, EdgeBoundaryCondition::dirichletConst(t_fluid));
        config.bcs.set(BoundaryEdge::South, EdgeBoundaryCondition::adiabatic());
        config.bcs.set(BoundaryEdge::North, EdgeBoundaryCondition::adiabatic());
      } else if (bc_preset == "heated_body") {
        config.assembly.enforce_body_temperature = true;
        config.assembly.body_temperature = t_body;
        config.bcs.setAllDirichlet([t_fluid](double, double) { return t_fluid; });
      } else if (bc_preset == "convective") {
        config.bcs.set(BoundaryEdge::West, EdgeBoundaryCondition::dirichletConst(t_body));
        config.bcs.set(BoundaryEdge::East,
                       EdgeBoundaryCondition::robin(5.0, [t_fluid](double, double) { return t_fluid; }));
        config.bcs.set(BoundaryEdge::South, EdgeBoundaryCondition::adiabatic());
        config.bcs.set(BoundaryEdge::North, EdgeBoundaryCondition::adiabatic());
      } else if (bc_preset == "custom") {
        config.bcs = parseWallBCs2D(wall_bcs_spec, pin_body);
        if (pin_body) {
          config.assembly.enforce_body_temperature = true;
          config.assembly.body_temperature = t_body;
        }
      } else {
        throw std::invalid_argument("Unknown boundary preset: " + bc_preset);
      }

      std::cout << "============================================================\n";
      std::cout << " IBMThermalPoisson (2D) - Immersed Boundary FEM Solver\n";
      std::cout << "============================================================\n";
      std::cout << " Geometry   : " << config.geometry->name() << "\n";
      std::cout << " Element    : " << to_string(config.element_type) << "\n";
      std::cout << " Interface  : " << to_string(iface)
                << " (blending=" << to_string(blending) << ")\n";
      std::cout << " Material   : k1=" << k1 << ", k2=" << k2 << "\n";
      std::cout << " Solver     : " << to_string(lin_cfg.solver)
                << " + " << to_string(lin_cfg.preconditioner) << "\n";
      std::cout << "------------------------------------------------------------\n";

      if (run_convergence) {
        std::vector<int> resolutions = {10, 20, 40, 80};
        std::ofstream conv_csv(output_prefix + "_convergence.csv");
        conv_csv << "N,h,DOFs,Iterations,SolveTimeMs,RelL2Error,MaxAbsError\n";
        double prev_h = 0.0, prev_err = 0.0;
        SimulationResult last_res;

        for (int n : resolutions) {
          config.nx = n;
          config.ny = n;
          config.linear_solver.verbose = false;
          auto res = ThermalPoissonSolver::solve(config);
          if (!res.solver_stats.converged) all_converged = false;
          double h = res.mesh.characteristicSpacing();
          double err = res.relative_l2_error.value_or(0.0);
          double max_e = res.max_abs_error.value_or(0.0);
          double rate = (prev_h > 0.0 && prev_err > 0.0 && err > 0.0)
                            ? std::log(prev_err / err) / std::log(prev_h / h)
                            : 0.0;
          std::cout << " N=" << std::setw(3) << n << " | h=" << std::fixed
                    << std::setprecision(4) << h << " | DOFs=" << std::setw(6)
                    << res.mesh.numNodes() << " | Iters=" << std::setw(4)
                    << res.solver_stats.iterations << " | L2=" << std::scientific
                    << std::setprecision(3) << err << " | Rate=" << std::fixed
                    << std::setprecision(2) << rate << "\n";
          conv_csv << n << "," << h << "," << res.mesh.numNodes() << ","
                   << res.solver_stats.iterations << ","
                   << res.solver_stats.solve_time_ms << "," << err << ","
                   << max_e << "\n";
          prev_h = h;
          prev_err = err;
          last_res = std::move(res);
        }
        writeCSV(csv_path, last_res);
        writeVTK(vtk_path, last_res);
      } else {
        auto res = ThermalPoissonSolver::solve(config);
          if (!res.solver_stats.converged) all_converged = false;
        std::cout << " Mesh       : " << config.nx << "x" << config.ny << " ("
                  << res.mesh.numElements() << " elements, "
                  << res.mesh.numNodes() << " DOFs, " << res.matrix_nnz << " nnz)\n";
        std::cout << " Assembly   : " << std::fixed << std::setprecision(2)
                  << res.assembly_time_ms << " ms\n";
        std::cout << " Solve      : " << res.solver_stats.solve_time_ms
                  << " ms (" << res.solver_stats.iterations << " iters)\n";
        if (res.relative_l2_error.has_value()) {
          std::cout << " Rel L2 Err : " << std::scientific << std::setprecision(4)
                    << *res.relative_l2_error << "\n";
          std::cout << " Max Error  : " << *res.max_abs_error << "\n";
        }
        writeCSV(csv_path, res);
        writeVTK(vtk_path, res);

        if (!json_summary_path.empty()) {
          int ord = res.mesh.polynomialOrder();
          writeSummaryJSON(json_summary_path, 2, config.geometry->name(),
                           to_string(config.element_type),
                           ord * config.nx + 1, ord * config.ny + 1, 1,
                           res.mesh.numElements(), res.mesh.numNodes(),
                           res.matrix_nnz, res.assembly_time_ms,
                           res.solver_stats, res.relative_l2_error,
                           res.max_abs_error, csv_path, vtk_path);
        }
      }
    } else {
      // 3D Simulation Mode
      if (geom_name.empty()) geom_name = "sphere";
      if (elem_str.empty()) elem_str = "H1";
      if (!nx_set) nx = 12;
      if (!ny_set) ny = nx;
      if (!nz_set) nz = nx;
      if (!eps_set) eps_factor = 1.5;

      SimulationConfig3D config;
      config.nx = nx;
      config.ny = ny;
      config.nz = nz;
      config.element_type = parseElement3D(elem_str);
      config.geometry = !csg_spec.empty()
                            ? buildCustomCSG3D(csg_spec)
                            : buildGeometry3D(geom_name, cx, cy, cz, radius);
      config.assembly.k_inner = k1;
      config.assembly.k_outer = k2;
      config.assembly.interface_model = iface;
      config.assembly.blending = blending;
      config.assembly.interface_width_factor = eps_factor;
      config.assembly.heat_source = [const_source](double, double, double) {
        return const_source;
      };
      config.linear_solver = lin_cfg;

      if (bc_preset == "benchmark") {
        auto exact = makeSphericalInclusionExactSolution(cx, cy, cz, radius, k1, k2);
        config.bcs.setAllDirichlet(exact);
        if (csg_spec.empty() && geom_name == "sphere" && std::abs(const_source) < 1e-15) {
          config.exact_solution = exact;
        }
      } else if (bc_preset == "heated_plate") {
        config.bcs.set(BoundaryFace3D::XMin, FaceBoundaryCondition3D::dirichletConst(t_body));
        config.bcs.set(BoundaryFace3D::XMax, FaceBoundaryCondition3D::dirichletConst(t_fluid));
        config.bcs.set(BoundaryFace3D::YMin, FaceBoundaryCondition3D::adiabatic());
        config.bcs.set(BoundaryFace3D::YMax, FaceBoundaryCondition3D::adiabatic());
        config.bcs.set(BoundaryFace3D::ZMin, FaceBoundaryCondition3D::adiabatic());
        config.bcs.set(BoundaryFace3D::ZMax, FaceBoundaryCondition3D::adiabatic());
      } else if (bc_preset == "heated_body") {
        config.assembly.enforce_body_temperature = true;
        config.assembly.body_temperature = t_body;
        config.bcs.setAllDirichlet([t_fluid](double, double, double) { return t_fluid; });
      } else if (bc_preset == "convective") {
        config.bcs.set(BoundaryFace3D::XMin, FaceBoundaryCondition3D::dirichletConst(t_body));
        config.bcs.set(BoundaryFace3D::XMax,
                       FaceBoundaryCondition3D::robin(
                           5.0, [t_fluid](double, double, double) { return t_fluid; }));
        config.bcs.set(BoundaryFace3D::YMin, FaceBoundaryCondition3D::adiabatic());
        config.bcs.set(BoundaryFace3D::YMax, FaceBoundaryCondition3D::adiabatic());
        config.bcs.set(BoundaryFace3D::ZMin, FaceBoundaryCondition3D::adiabatic());
        config.bcs.set(BoundaryFace3D::ZMax, FaceBoundaryCondition3D::adiabatic());
      } else if (bc_preset == "custom") {
        config.bcs = parseWallBCs3D(wall_bcs_spec, pin_body);
        if (pin_body) {
          config.assembly.enforce_body_temperature = true;
          config.assembly.body_temperature = t_body;
        }
      } else {
        throw std::invalid_argument("Unknown boundary preset: " + bc_preset);
      }

      std::cout << "============================================================\n";
      std::cout << " IBMThermalPoisson (3D) - Immersed Boundary FEM Solver\n";
      std::cout << "============================================================\n";
      std::cout << " Geometry   : " << config.geometry->name() << "\n";
      std::cout << " Element    : " << to_string(config.element_type) << "\n";
      std::cout << " Interface  : " << to_string(iface)
                << " (blending=" << to_string(blending) << ")\n";
      std::cout << " Material   : k1=" << k1 << ", k2=" << k2 << "\n";
      std::cout << " Solver     : " << to_string(lin_cfg.solver)
                << " + " << to_string(lin_cfg.preconditioner) << "\n";
      std::cout << "------------------------------------------------------------\n";

      if (run_convergence) {
        std::vector<int> resolutions = {6, 10, 16};
        std::ofstream conv_csv(output_prefix + "_convergence.csv");
        conv_csv << "N,h,DOFs,Iterations,SolveTimeMs,RelL2Error,MaxAbsError\n";
        double prev_h = 0.0, prev_err = 0.0;
        SimulationResult3D last_res;

        for (int n : resolutions) {
          config.nx = n;
          config.ny = n;
          config.nz = n;
          config.linear_solver.verbose = false;
          auto res = ThermalPoissonSolver3D::solve(config);
          if (!res.solver_stats.converged) all_converged = false;
          double h = res.mesh.characteristicSpacing();
          double err = res.relative_l2_error.value_or(0.0);
          double max_e = res.max_abs_error.value_or(0.0);
          double rate = (prev_h > 0.0 && prev_err > 0.0 && err > 0.0)
                            ? std::log(prev_err / err) / std::log(prev_h / h)
                            : 0.0;
          std::cout << " N=" << std::setw(3) << n << " | h=" << std::fixed
                    << std::setprecision(4) << h << " | DOFs=" << std::setw(6)
                    << res.mesh.numNodes() << " | Iters=" << std::setw(4)
                    << res.solver_stats.iterations << " | L2=" << std::scientific
                    << std::setprecision(3) << err << " | Rate=" << std::fixed
                    << std::setprecision(2) << rate << "\n";
          conv_csv << n << "," << h << "," << res.mesh.numNodes() << ","
                   << res.solver_stats.iterations << ","
                   << res.solver_stats.solve_time_ms << "," << err << ","
                   << max_e << "\n";
          prev_h = h;
          prev_err = err;
          last_res = std::move(res);
        }
        writeCSV3D(csv_path, last_res);
        writeVTK3D(vtk_path, last_res);
      } else {
        auto res = ThermalPoissonSolver3D::solve(config);
          if (!res.solver_stats.converged) all_converged = false;
        std::cout << " Mesh       : " << config.nx << "x" << config.ny << "x"
                  << config.nz << " (" << res.mesh.numElements() << " elements, "
                  << res.mesh.numNodes() << " DOFs, " << res.matrix_nnz << " nnz)\n";
        std::cout << " Assembly   : " << std::fixed << std::setprecision(2)
                  << res.assembly_time_ms << " ms\n";
        std::cout << " Solve      : " << res.solver_stats.solve_time_ms
                  << " ms (" << res.solver_stats.iterations << " iters)\n";
        if (res.relative_l2_error.has_value()) {
          std::cout << " Rel L2 Err : " << std::scientific << std::setprecision(4)
                    << *res.relative_l2_error << "\n";
          std::cout << " Max Error  : " << *res.max_abs_error << "\n";
        }
        writeCSV3D(csv_path, res);
        writeVTK3D(vtk_path, res);

        if (!json_summary_path.empty()) {
          writeSummaryJSON(json_summary_path, 3, config.geometry->name(),
                           to_string(config.element_type),
                           res.mesh.nodesX(), res.mesh.nodesY(), res.mesh.nodesZ(),
                           res.mesh.numElements(), res.mesh.numNodes(),
                           res.matrix_nnz, res.assembly_time_ms,
                           res.solver_stats, res.relative_l2_error,
                           res.max_abs_error, csv_path, vtk_path);
        }
      }
    }

    double peak_mb = getPeakMemoryMB();
    if (peak_mb > 0.0) {
      std::cout << " Peak RSS   : " << std::fixed << std::setprecision(2)
                << peak_mb << " MB\n";
    }
    std::cout << "============================================================\n";
    if (!all_converged) {
      std::cerr << "Warning: Linear solver did not converge to the requested tolerance.\n";
      return 2;
    }
    return 0;
  } catch (const std::exception& ex) {
    std::cerr << "Error: " << ex.what() << "\n";
    return 1;
  }
}
