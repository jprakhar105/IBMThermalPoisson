// =============================================================================
// File: tests/test_suite.cpp
// Description: Zero-dependency C++17 unit and scientific verification test
//              suite for IBMThermalPoisson. Covers SDF geometry, CSG, shape
//              functions, quadrature, CSR SpMV, PCG/SSOR/BiCGSTAB, and FEM
//              convergence across Q1, Q2, P1, and P2 elements.
// =============================================================================

#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "ibm_thermal/finite_element.hpp"
#include "ibm_thermal/finite_element3d.hpp"
#include "ibm_thermal/geometry.hpp"
#include "ibm_thermal/geometry3d.hpp"
#include "ibm_thermal/linear_solver.hpp"
#include "ibm_thermal/mesh.hpp"
#include "ibm_thermal/mesh3d.hpp"
#include "ibm_thermal/solver.hpp"
#include "ibm_thermal/solver3d.hpp"
#include "ibm_thermal/sparse_matrix.hpp"

using namespace ibm_thermal;

namespace {

int g_passed = 0;
int g_failed = 0;

void check(bool condition, const std::string& label) {
  if (condition) {
    ++g_passed;
  } else {
    ++g_failed;
    std::cerr << "[FAIL] " << label << "\n";
  }
}

void checkNear(double actual, double expected, double tol,
               const std::string& label) {
  if (std::abs(actual - expected) <= tol) {
    ++g_passed;
  } else {
    ++g_failed;
    std::cerr << "[FAIL] " << label << " (actual=" << actual
              << ", expected=" << expected << ", tol=" << tol << ")\n";
  }
}

void checkLess(double actual, double upper_bound, const std::string& label) {
  if (actual < upper_bound) {
    ++g_passed;
  } else {
    ++g_failed;
    std::cerr << "[FAIL] " << label << " (actual=" << actual
              << ", limit=" << upper_bound << ")\n";
  }
}

void testGeometriesAndCSG() {
  CircleGeometry c(0.0, 0.0, 0.5);
  checkNear(c.signedDistance(0.0, 0.0), -0.5, 1e-12, "Circle center SDF");
  checkNear(c.signedDistance(0.5, 0.0), 0.0, 1e-12, "Circle boundary SDF");
  checkNear(c.signedDistance(1.0, 0.0), 0.5, 1e-12, "Circle exterior SDF");

  EllipseGeometry e(0.0, 0.0, 0.8, 0.4, 0.0);
  checkNear(e.signedDistance(0.8, 0.0), 0.0, 1e-12, "Ellipse major vertex SDF");
  checkNear(e.signedDistance(0.0, 0.4), 0.0, 1e-12, "Ellipse minor vertex SDF");
  checkNear(e.signedDistance(0.0, 0.0), -0.4, 1e-12, "Ellipse center SDF");
  checkNear(e.signedDistance(1.3, 0.0), 0.5, 1e-12, "Ellipse exterior axis SDF");

  RectangleGeometry r(0.0, 0.0, 1.0, 0.6, 0.0);
  checkNear(r.signedDistance(0.0, 0.0), -0.3, 1e-12, "Rectangle center SDF");
  checkNear(r.signedDistance(0.5, 0.3), 0.0, 1e-12, "Rectangle corner SDF");
  checkNear(r.signedDistance(0.8, 0.7), 0.5, 1e-12, "Rectangle diagonal exterior SDF");

  AnnulusGeometry a(0.0, 0.0, 0.3, 0.6);
  check(a.signedDistance(0.45, 0.0) < 0.0, "Annulus wall interior");
  check(a.signedDistance(0.0, 0.0) > 0.0, "Annulus center hole exterior");
  check(a.signedDistance(0.8, 0.0) > 0.0, "Annulus outer exterior");

  auto hex = makeRegularPolygon(0.0, 0.0, 0.5, 6);
  check(hex->contains(0.0, 0.0), "Hexagon contains center");
  check(!hex->contains(0.6, 0.0), "Hexagon excludes exterior");

  auto star = makeStarGeometry(0.0, 0.0, 0.6, 0.25, 5);
  check(star->contains(0.0, 0.0), "Star contains center");
  check(!star->contains(0.7, 0.7), "Star excludes exterior");

  // CSG Difference: disk minus smaller inner disk == annulus.
  auto outer = std::make_shared<CircleGeometry>(0.0, 0.0, 0.6);
  auto inner = std::make_shared<CircleGeometry>(0.0, 0.0, 0.3);
  CSGDifference diff(outer, inner);
  checkNear(diff.signedDistance(0.45, 0.0), a.signedDistance(0.45, 0.0), 1e-12,
            "CSGDifference matches Annulus SDF");
}

void testShapeFunctionsAndQuadrature() {
  const std::vector<ElementType> types = {
      ElementType::Q1, ElementType::Q2, ElementType::P1, ElementType::P2};

  for (ElementType t : types) {
    auto quad = getQuadratureRule2D(t, 0);
    double weight_sum = 0.0;
    for (const auto& qp : quad) {
      weight_sum += qp.weight;
      auto sh = evaluateShape2D(t, qp.xi, qp.eta);

      double sum_N = 0.0, sum_dxi = 0.0, sum_deta = 0.0;
      for (std::size_t a = 0; a < sh.N.size(); ++a) {
        sum_N += sh.N[a];
        sum_dxi += sh.dN[a][0];
        sum_deta += sh.dN[a][1];
      }
      checkNear(sum_N, 1.0, 1e-13, "Partition of unity for " + to_string(t));
      checkNear(sum_dxi, 0.0, 1e-13, "Sum dN/dxi == 0 for " + to_string(t));
      checkNear(sum_deta, 0.0, 1e-13, "Sum dN/deta == 0 for " + to_string(t));
    }
    double expected_area =
        (t == ElementType::Q1 || t == ElementType::Q2) ? 4.0 : 0.5;
    checkNear(weight_sum, expected_area, 1e-12,
              "Quadrature weight sum for " + to_string(t));
  }
}

void testLinearSolvers() {
  // 1D Laplacian tridiagonal SPD test matrix of size 80 with non-symmetric RHS.
  const int n = 80;
  SparseRowMap Amap(n);
  std::vector<double> b(static_cast<std::size_t>(n), 0.0);
  for (int i = 0; i < n; ++i) {
    b[static_cast<std::size_t>(i)] = 1.0 + 0.5 * std::sin(0.3 * (i + 1));
    Amap.add(i, i, 2.0);
    if (i > 0) Amap.add(i, i - 1, -1.0);
    if (i + 1 < n) Amap.add(i, i + 1, -1.0);
  }
  CSRMatrix A = CSRMatrix::fromRowMap(Amap);
  check(A.isSymmetric(1e-14), "Tridiagonal CSR symmetry check");

  LinearSolverConfig cfg;
  cfg.tolerance = 1e-12;
  cfg.max_iterations = 500;

  std::vector<double> x_cg, x_jac, x_ssor, x_bicg;
  cfg.solver = LinearSolverType::CG;
  cfg.preconditioner = PreconditionerType::None;
  auto s_cg = solveLinearSystem(A, b, x_cg, cfg);
  check(s_cg.converged, "CG unpreconditioned converges");

  cfg.preconditioner = PreconditionerType::Jacobi;
  auto s_jac = solveLinearSystem(A, b, x_jac, cfg);
  check(s_jac.converged, "CG-Jacobi converges");

  cfg.preconditioner = PreconditionerType::SSOR;
  cfg.ssor_omega = 1.3;
  auto s_ssor = solveLinearSystem(A, b, x_ssor, cfg);
  check(s_ssor.converged, "CG-SSOR converges");
  check(s_ssor.iterations <= s_cg.iterations,
        "SSOR reduces or matches CG iteration count");

  cfg.solver = LinearSolverType::BiCGSTAB;
  auto s_bicg = solveLinearSystem(A, b, x_bicg, cfg);
  check(s_bicg.converged, "BiCGSTAB-Jacobi converges");

  for (int i = 0; i < n; ++i) {
    checkNear(x_ssor[static_cast<std::size_t>(i)],
              x_cg[static_cast<std::size_t>(i)], 1e-9,
              "SSOR and CG solutions agree");
    checkNear(x_bicg[static_cast<std::size_t>(i)],
              x_cg[static_cast<std::size_t>(i)], 1e-9,
              "BiCGSTAB and CG solutions agree");
  }
}

void testManufacturedPoissonAllElements() {
  // Verify exact manufactured solution T = sin(pi x) sin(pi y) on [0, 1]^2
  // across all 4 element types Q1, Q2, P1, P2.
  const std::vector<ElementType> types = {
      ElementType::Q1, ElementType::Q2, ElementType::P1, ElementType::P2};

  for (ElementType t : types) {
    SimulationConfig cfg;
    cfg.x_min = 0.0;
    cfg.x_max = 1.0;
    cfg.y_min = 0.0;
    cfg.y_max = 1.0;
    cfg.nx = 16;
    cfg.ny = 16;
    cfg.element_type = t;
    cfg.geometry = nullptr;  // Homogeneous conductivity k = k_outer = 2.0
    cfg.assembly.k_outer = 2.0;
    cfg.assembly.heat_source = makeManufacturedSinSource(2.0);
    cfg.exact_solution = makeManufacturedSinExactSolution();
    cfg.bcs.setAllDirichlet(cfg.exact_solution);

    auto res = ThermalPoissonSolver::solve(cfg);
    check(res.solver_stats.converged,
          "Manufactured Poisson converges for " + to_string(t));
    double err_limit = 2.5e-2;
    if (t == ElementType::Q1) err_limit = 1.0e-2;
    else if (t == ElementType::Q2) err_limit = 1.0e-4;
    else if (t == ElementType::P1) err_limit = 2.5e-2;
    else if (t == ElementType::P2) err_limit = 5.0e-4;
    checkLess(res.relative_l2_error.value(), err_limit,
              "Manufactured Poisson L2 accuracy for " + to_string(t));
  }
}

void testCircularIBMBenchmark() {
  // Verify circular IBM benchmark converges and improves under mesh refinement.
  SimulationConfig cfg;
  cfg.element_type = ElementType::Q2;
  cfg.geometry = std::make_shared<CircleGeometry>(0.0, 0.0, 0.5);
  cfg.assembly.k_inner = 1.0;
  cfg.assembly.k_outer = 10.0;
  cfg.assembly.interface_model = InterfaceModel::DiffuseCosine;
  cfg.exact_solution = makeCircularInclusionExactSolution(0.0, 0.0, 0.5, 1.0, 10.0);
  cfg.bcs.setAllDirichlet(cfg.exact_solution);

  cfg.nx = 16;
  cfg.ny = 16;
  auto coarse = ThermalPoissonSolver::solve(cfg);

  cfg.nx = 32;
  cfg.ny = 32;
  auto fine = ThermalPoissonSolver::solve(cfg);

  check(coarse.solver_stats.converged && fine.solver_stats.converged,
        "Circular IBM benchmark converges on coarse & fine meshes");
  check(fine.relative_l2_error.value() < coarse.relative_l2_error.value(),
        "Circular IBM L2 error strictly decreases with refinement");
}

void test3DGeometriesAndElements() {
  SphereGeometry3D s(0.0, 0.0, 0.0, 0.5);
  checkNear(s.signedDistance(0.0, 0.0, 0.0), -0.5, 1e-12, "3D Sphere center SDF");
  checkNear(s.signedDistance(0.5, 0.0, 0.0), 0.0, 1e-12, "3D Sphere surface SDF");

  BoxGeometry3D b(0.0, 0.0, 0.0, 1.0, 1.0, 1.0);
  checkNear(b.signedDistance(0.0, 0.0, 0.0), -0.5, 1e-12, "3D Box center SDF");
  checkNear(b.signedDistance(0.5, 0.5, 0.5), 0.0, 1e-12, "3D Box corner SDF");

  CylinderGeometry3D cyl(0.0, 0.0, 0.0, 0.4, 1.0);
  check(cyl.contains(0.0, 0.0, 0.0), "3D Cylinder contains center");
  check(!cyl.contains(0.5, 0.0, 0.0), "3D Cylinder excludes outside");

  TorusGeometry3D tor(0.0, 0.0, 0.0, 0.5, 0.15);
  check(tor.contains(0.5, 0.0, 0.0), "3D Torus contains ring center");
  check(!tor.contains(0.0, 0.0, 0.0), "3D Torus excludes central hole");

  // 3D shape function partition of unity & quadrature weights for H1, H2, T1.
  const std::vector<ElementType3D> types = {
      ElementType3D::H1, ElementType3D::H2, ElementType3D::T1};
  for (ElementType3D t : types) {
    auto quad = getQuadratureRule3D(t, 0);
    double w_sum = 0.0;
    for (const auto& qp : quad) {
      w_sum += qp.weight;
      auto sh = evaluateShape3D(t, qp.xi, qp.eta, qp.zeta);
      double sum_N = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
      for (std::size_t a = 0; a < sh.N.size(); ++a) {
        sum_N += sh.N[a];
        gx += sh.dN[a][0];
        gy += sh.dN[a][1];
        gz += sh.dN[a][2];
      }
      checkNear(sum_N, 1.0, 1e-12, "3D Partition of unity for " + to_string(t));
      checkNear(gx, 0.0, 1e-12, "3D Sum dN/dxi == 0 for " + to_string(t));
      checkNear(gy, 0.0, 1e-12, "3D Sum dN/deta == 0 for " + to_string(t));
      checkNear(gz, 0.0, 1e-12, "3D Sum dN/dzeta == 0 for " + to_string(t));
    }
    double expected_vol = (t == ElementType3D::T1) ? (1.0 / 6.0) : 8.0;
    checkNear(w_sum, expected_vol, 1e-12,
              "3D Quadrature weight sum for " + to_string(t));
  }
}

void test3DManufacturedAndSphereIBM() {
  const std::vector<ElementType3D> types = {
      ElementType3D::H1, ElementType3D::H2, ElementType3D::T1};
  for (ElementType3D t : types) {
    SimulationConfig3D cfg;
    cfg.x_min = 0.0; cfg.x_max = 1.0;
    cfg.y_min = 0.0; cfg.y_max = 1.0;
    cfg.z_min = 0.0; cfg.z_max = 1.0;
    cfg.nx = (t == ElementType3D::H2) ? 5 : 8;
    cfg.ny = cfg.nx;
    cfg.nz = cfg.nx;
    cfg.element_type = t;
    cfg.geometry = nullptr;
    cfg.assembly.k_outer = 2.0;
    cfg.assembly.heat_source = makeManufacturedSinSource3D(2.0);
    cfg.exact_solution = makeManufacturedSinExactSolution3D();
    cfg.bcs.setAllDirichlet(cfg.exact_solution);

    auto res = ThermalPoissonSolver3D::solve(cfg);
    check(res.solver_stats.converged,
          "3D Manufactured Poisson converges for " + to_string(t));
    double err_limit = 1.2e-1;
    if (t == ElementType3D::H1) err_limit = 6.0e-2;
    else if (t == ElementType3D::H2) err_limit = 5.0e-3;
    else if (t == ElementType3D::T1) err_limit = 1.2e-1;
    checkLess(res.relative_l2_error.value(), err_limit,
              "3D Manufactured Poisson accuracy for " + to_string(t));
  }

  // 3D Spherical inclusion IBM refinement test (H1).
  SimulationConfig3D scfg;
  scfg.element_type = ElementType3D::H1;
  scfg.geometry = std::make_shared<SphereGeometry3D>(0.0, 0.0, 0.0, 0.5);
  scfg.assembly.k_inner = 1.0;
  scfg.assembly.k_outer = 10.0;
  scfg.exact_solution =
      makeSphericalInclusionExactSolution(0.0, 0.0, 0.0, 0.5, 1.0, 10.0);
  scfg.bcs.setAllDirichlet(scfg.exact_solution);

  scfg.nx = scfg.ny = scfg.nz = 8;
  auto coarse = ThermalPoissonSolver3D::solve(scfg);
  scfg.nx = scfg.ny = scfg.nz = 16;
  auto fine = ThermalPoissonSolver3D::solve(scfg);
  check(coarse.solver_stats.converged && fine.solver_stats.converged,
        "3D Spherical IBM benchmark converges");
  check(fine.relative_l2_error.value() < coarse.relative_l2_error.value(),
        "3D Spherical IBM L2 error decreases with refinement");
}

}  // namespace

int main() {
  std::cout << "Running IBMThermalPoisson 2D & 3D test suite...\n";
  testGeometriesAndCSG();
  testShapeFunctionsAndQuadrature();
  testLinearSolvers();
  testManufacturedPoissonAllElements();
  testCircularIBMBenchmark();
  test3DGeometriesAndElements();
  test3DManufacturedAndSphereIBM();

  std::cout << "Tests completed: " << g_passed << " passed, " << g_failed
            << " failed.\n";
  return (g_failed == 0) ? 0 : 1;
}
