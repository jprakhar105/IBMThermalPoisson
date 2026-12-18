// =============================================================================
// File: tests/test_suite.cpp
// Description: Zero-dependency C++17 unit and scientific verification test
//              suite for IBMThermalPoisson. Covers SDF geometry, CSG, shape
//              functions, quadrature, CSR SpMV, PCG/SSOR/BiCGSTAB, and FEM
//              convergence across Q1, Q2, P1, and P2 elements.
// =============================================================================

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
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

void checkGreater(double actual, double lower_bound, const std::string& label) {
  if (actual > lower_bound) {
    ++g_passed;
  } else {
    ++g_failed;
    std::cerr << "[FAIL] " << label << " (actual=" << actual
              << ", min=" << lower_bound << ")\n";
  }
}

template <typename Fn>
void checkThrowsInvalidArg(Fn&& fn, const std::string& label) {
  try {
    fn();
    ++g_failed;
    std::cerr << "[FAIL] Expected std::invalid_argument: " << label << "\n";
  } catch (const std::invalid_argument&) {
    ++g_passed;
  } catch (const std::exception& ex) {
    ++g_failed;
    std::cerr << "[FAIL] Wrong exception for " << label << ": " << ex.what() << "\n";
  }
}

void testInputValidation() {
  const double nan_val = std::numeric_limits<double>::quiet_NaN();
  const double inf_val = std::numeric_limits<double>::infinity();

  checkThrowsInvalidArg([&]() { CircleGeometry(0.0, 0.0, 0.0); }, "Circle radius == 0");
  checkThrowsInvalidArg([&]() { CircleGeometry(0.0, 0.0, -0.5); }, "Circle radius < 0");
  checkThrowsInvalidArg([&]() { CircleGeometry(0.0, 0.0, nan_val); }, "Circle radius NaN");
  checkThrowsInvalidArg([&]() { CircleGeometry(inf_val, 0.0, 0.5); }, "Circle cx Inf");
  checkThrowsInvalidArg([&]() { SphereGeometry3D(0.0, 0.0, 0.0, -0.2); }, "Sphere radius < 0");
  checkThrowsInvalidArg([&]() { SphereGeometry3D(0.0, 0.0, 0.0, nan_val); }, "Sphere radius NaN");

  checkThrowsInvalidArg([&]() {
    SimulationConfig cfg;
    cfg.nx = 8; cfg.ny = 8;
    cfg.assembly.interface_width_factor = 0.0;
    ThermalPoissonSolver::solve(cfg);
  }, "2D eps_factor == 0");

  checkThrowsInvalidArg([&]() {
    SimulationConfig cfg;
    cfg.nx = 8; cfg.ny = 8;
    cfg.assembly.interface_width_factor = -1.0;
    ThermalPoissonSolver::solve(cfg);
  }, "2D eps_factor < 0");

  checkThrowsInvalidArg([&]() {
    SimulationConfig cfg;
    cfg.nx = 8; cfg.ny = 8;
    cfg.assembly.k_inner = nan_val;
    ThermalPoissonSolver::solve(cfg);
  }, "2D k_inner NaN");

  checkThrowsInvalidArg([&]() {
    SimulationConfig cfg;
    cfg.nx = 8; cfg.ny = 8;
    cfg.assembly.body_temperature = inf_val;
    ThermalPoissonSolver::solve(cfg);
  }, "2D body_temperature Inf");

  checkThrowsInvalidArg([&]() {
    SimulationConfig cfg;
    cfg.nx = 8; cfg.ny = 8;
    cfg.linear_solver.tolerance = nan_val;
    ThermalPoissonSolver::solve(cfg);
  }, "Linear solver tolerance NaN");

  checkThrowsInvalidArg([&]() {
    SimulationConfig3D cfg;
    cfg.nx = 4; cfg.ny = 4; cfg.nz = 4;
    cfg.assembly.interface_width_factor = 0.0;
    ThermalPoissonSolver3D::solve(cfg);
  }, "3D eps_factor == 0");

  checkThrowsInvalidArg([&]() {
    EdgeBoundaryCondition::robin(nan_val, [](double, double) { return 20.0; });
  }, "2D Robin h NaN");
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
  // across all 4 element types Q1, Q2, P1, P2, asserting true O(h^{p+1}) rates.
  const std::vector<ElementType> types = {
      ElementType::Q1, ElementType::Q2, ElementType::P1, ElementType::P2};

  for (ElementType t : types) {
    SimulationConfig cfg;
    cfg.x_min = 0.0;
    cfg.x_max = 1.0;
    cfg.y_min = 0.0;
    cfg.y_max = 1.0;
    cfg.element_type = t;
    cfg.geometry = nullptr;  // Homogeneous conductivity k = k_outer = 2.0
    cfg.assembly.k_outer = 2.0;
    cfg.assembly.heat_source = makeManufacturedSinSource(2.0);
    cfg.exact_solution = makeManufacturedSinExactSolution();
    cfg.bcs.setAllDirichlet(cfg.exact_solution);

    cfg.nx = 8; cfg.ny = 8;
    auto coarse = ThermalPoissonSolver::solve(cfg);
    cfg.nx = 16; cfg.ny = 16;
    auto fine = ThermalPoissonSolver::solve(cfg);

    check(coarse.solver_stats.converged && fine.solver_stats.converged,
          "Manufactured Poisson converges for " + to_string(t));
    double err_limit = 2.5e-2;
    double min_rate = 1.9;
    if (t == ElementType::Q1) { err_limit = 1.0e-2; min_rate = 1.9; }
    else if (t == ElementType::Q2) { err_limit = 1.0e-4; min_rate = 2.9; }
    else if (t == ElementType::P1) { err_limit = 2.5e-2; min_rate = 1.9; }
    else if (t == ElementType::P2) { err_limit = 5.0e-4; min_rate = 2.9; }

    checkLess(fine.relative_l2_error.value(), err_limit,
              "Manufactured Poisson L2 accuracy for " + to_string(t));
    double rate = std::log(coarse.relative_l2_error.value() /
                           fine.relative_l2_error.value()) /
                  std::log(2.0);
    checkGreater(rate, min_rate,
                 "Manufactured Poisson L2 convergence rate for " + to_string(t));
  }
}

void testCircularIBMBenchmark() {
  // Verify circular IBM benchmark converges at roughly first order under h-refinement
  // for both SharpGaussPoint and DiffuseCosine interfaces.
  const std::vector<InterfaceModel> models = {
      InterfaceModel::SharpGaussPoint, InterfaceModel::DiffuseCosine};

  for (InterfaceModel m : models) {
    SimulationConfig cfg;
    cfg.element_type = ElementType::Q1;
    cfg.geometry = std::make_shared<CircleGeometry>(0.0, 0.0, 0.5);
    cfg.assembly.k_inner = 1.0;
    cfg.assembly.k_outer = 10.0;
    cfg.assembly.interface_model = m;
    cfg.exact_solution = makeCircularInclusionExactSolution(0.0, 0.0, 0.5, 1.0, 10.0);
    cfg.bcs.setAllDirichlet(cfg.exact_solution);

    const int n_coarse = (m == InterfaceModel::DiffuseCosine) ? 40 : 20;
    const int n_fine = n_coarse * 2;
    cfg.nx = n_coarse; cfg.ny = n_coarse;
    auto coarse = ThermalPoissonSolver::solve(cfg);

    cfg.nx = n_fine; cfg.ny = n_fine;
    auto fine = ThermalPoissonSolver::solve(cfg);

    check(coarse.solver_stats.converged && fine.solver_stats.converged,
          "Circular IBM benchmark converges for " + to_string(m));
    double rate = std::log(coarse.relative_l2_error.value() /
                           fine.relative_l2_error.value()) /
                  std::log(2.0);
    checkGreater(rate, 0.78,
                 "Circular IBM L2 convergence rate >= 0.78 for " + to_string(m));
  }
}

void testNeumannAndRobinBCs() {
  // 2D exact Neumann test: [0, 1]^2, k = 5, West T = 100, East outward flux q = 25,
  // North/South adiabatic => exact T(x, y) = 100 - 5*x.
  for (ElementType t : {ElementType::Q1, ElementType::Q2, ElementType::P1, ElementType::P2}) {
    SimulationConfig ncfg;
    ncfg.x_min = 0.0; ncfg.x_max = 1.0;
    ncfg.y_min = 0.0; ncfg.y_max = 1.0;
    ncfg.nx = 10; ncfg.ny = 10;
    ncfg.element_type = t;
    ncfg.geometry = nullptr;
    ncfg.assembly.k_outer = 5.0;
    ncfg.bcs.set(BoundaryEdge::West, EdgeBoundaryCondition::dirichletConst(100.0));
    ncfg.bcs.set(BoundaryEdge::East, EdgeBoundaryCondition::neumann([](double, double) { return 25.0; }));
    ncfg.bcs.set(BoundaryEdge::South, EdgeBoundaryCondition::adiabatic());
    ncfg.bcs.set(BoundaryEdge::North, EdgeBoundaryCondition::adiabatic());
    ncfg.exact_solution = [](double x, double) { return 100.0 - 5.0 * x; };

    auto nres = ThermalPoissonSolver::solve(ncfg);
    check(nres.solver_stats.converged, "2D Neumann BC converges for " + to_string(t));
    checkLess(nres.max_abs_error.value(), 1e-9,
              "2D Neumann exact linear temperature for " + to_string(t));

    // 2D exact Robin test: k = 4, West T = 100, East Robin h = 8, T_inf = 20,
    // North/South adiabatic => T(x) = 100 - (h*(100 - 20)/(k + h*1)) * x = 100 - (160/3)*x.
    SimulationConfig rcfg;
    rcfg.x_min = 0.0; rcfg.x_max = 1.0;
    rcfg.y_min = 0.0; rcfg.y_max = 1.0;
    rcfg.nx = 10; rcfg.ny = 10;
    rcfg.element_type = t;
    rcfg.geometry = nullptr;
    rcfg.assembly.k_outer = 4.0;
    rcfg.bcs.set(BoundaryEdge::West, EdgeBoundaryCondition::dirichletConst(100.0));
    rcfg.bcs.set(BoundaryEdge::East, EdgeBoundaryCondition::robin(8.0, [](double, double) { return 20.0; }));
    rcfg.bcs.set(BoundaryEdge::South, EdgeBoundaryCondition::adiabatic());
    rcfg.bcs.set(BoundaryEdge::North, EdgeBoundaryCondition::adiabatic());
    rcfg.exact_solution = [](double x, double) { return 100.0 - (160.0 / 3.0) * x; };

    auto rres = ThermalPoissonSolver::solve(rcfg);
    check(rres.solver_stats.converged, "2D Robin BC converges for " + to_string(t));
    checkLess(rres.max_abs_error.value(), 1e-9,
              "2D Robin exact convective temperature for " + to_string(t));
  }

  // 3D exact Neumann and Robin tests on [0, 1]^3 across H1, H2, T1.
  for (ElementType3D t : {ElementType3D::H1, ElementType3D::T1, ElementType3D::H2}) {
    SimulationConfig3D ncfg;
    ncfg.x_min = 0.0; ncfg.x_max = 1.0;
    ncfg.y_min = 0.0; ncfg.y_max = 1.0;
    ncfg.z_min = 0.0; ncfg.z_max = 1.0;
    ncfg.nx = ncfg.ny = ncfg.nz = 4;
    ncfg.element_type = t;
    ncfg.geometry = nullptr;
    ncfg.assembly.k_outer = 5.0;
    ncfg.bcs.set(BoundaryFace3D::XMin, FaceBoundaryCondition3D::dirichletConst(100.0));
    ncfg.bcs.set(BoundaryFace3D::XMax, FaceBoundaryCondition3D::neumann([](double, double, double) { return 25.0; }));
    ncfg.bcs.set(BoundaryFace3D::YMin, FaceBoundaryCondition3D::adiabatic());
    ncfg.bcs.set(BoundaryFace3D::YMax, FaceBoundaryCondition3D::adiabatic());
    ncfg.bcs.set(BoundaryFace3D::ZMin, FaceBoundaryCondition3D::adiabatic());
    ncfg.bcs.set(BoundaryFace3D::ZMax, FaceBoundaryCondition3D::adiabatic());
    ncfg.exact_solution = [](double x, double, double) { return 100.0 - 5.0 * x; };

    auto nres = ThermalPoissonSolver3D::solve(ncfg);
    check(nres.solver_stats.converged, "3D Neumann BC converges for " + to_string(t));
    checkLess(nres.max_abs_error.value(), 1e-9,
              "3D Neumann exact linear temperature for " + to_string(t));

    SimulationConfig3D rcfg;
    rcfg.x_min = 0.0; rcfg.x_max = 1.0;
    rcfg.y_min = 0.0; rcfg.y_max = 1.0;
    rcfg.z_min = 0.0; rcfg.z_max = 1.0;
    rcfg.nx = rcfg.ny = rcfg.nz = 4;
    rcfg.element_type = t;
    rcfg.geometry = nullptr;
    rcfg.assembly.k_outer = 4.0;
    rcfg.bcs.set(BoundaryFace3D::XMin, FaceBoundaryCondition3D::dirichletConst(100.0));
    rcfg.bcs.set(BoundaryFace3D::XMax, FaceBoundaryCondition3D::robin(8.0, [](double, double, double) { return 20.0; }));
    rcfg.bcs.set(BoundaryFace3D::YMin, FaceBoundaryCondition3D::adiabatic());
    rcfg.bcs.set(BoundaryFace3D::YMax, FaceBoundaryCondition3D::adiabatic());
    rcfg.bcs.set(BoundaryFace3D::ZMin, FaceBoundaryCondition3D::adiabatic());
    rcfg.bcs.set(BoundaryFace3D::ZMax, FaceBoundaryCondition3D::adiabatic());
    rcfg.exact_solution = [](double x, double, double) { return 100.0 - (160.0 / 3.0) * x; };

    auto rres = ThermalPoissonSolver3D::solve(rcfg);
    check(rres.solver_stats.converged, "3D Robin BC converges for " + to_string(t));
    checkLess(rres.max_abs_error.value(), 1e-9,
              "3D Robin exact convective temperature for " + to_string(t));
  }
}

void testHeatedBodyBounds() {
  // With row-sum lumped penalty on linear elements (Q1, P1 in 2D; H1, T1 in 3D),
  // nodal temperature must stay bounded between T_fluid and T_body with no overshoot.
  const std::vector<std::pair<double, double>> cases = {{100.0, 20.0}, {10.0, 80.0}};

  for (const auto& [t_body, t_fluid] : cases) {
    const double t_lo = std::min(t_body, t_fluid);
    const double t_hi = std::max(t_body, t_fluid);

    for (ElementType t : {ElementType::Q1, ElementType::P1}) {
      for (InterfaceModel m : {InterfaceModel::SharpGaussPoint, InterfaceModel::DiffuseCosine}) {
        SimulationConfig cfg;
        cfg.nx = 30; cfg.ny = 30;
        cfg.element_type = t;
        cfg.geometry = std::make_shared<CircleGeometry>(0.0, 0.0, 0.45);
        cfg.assembly.k_inner = 1.0;
        cfg.assembly.k_outer = 10.0;
        cfg.assembly.interface_model = m;
        cfg.assembly.enforce_body_temperature = true;
        cfg.assembly.body_temperature = t_body;
        cfg.bcs.setAllDirichlet([t_fluid](double, double) { return t_fluid; });

        auto res = ThermalPoissonSolver::solve(cfg);
        check(res.solver_stats.converged,
              "2D heated_body converges for " + to_string(t) + " (" + to_string(m) + ")");
        auto [it_min, it_max] = std::minmax_element(res.temperature.begin(), res.temperature.end());
        check(*it_min >= t_lo - 1e-8 && *it_max <= t_hi + 1e-8,
              "2D heated_body stays within [T_min, T_max] without overshoot for " +
                  to_string(t) + " (" + to_string(m) + ")");
      }
    }

    for (ElementType3D t : {ElementType3D::H1, ElementType3D::T1}) {
      SimulationConfig3D cfg;
      cfg.nx = cfg.ny = cfg.nz = 10;
      cfg.element_type = t;
      cfg.geometry = std::make_shared<SphereGeometry3D>(0.0, 0.0, 0.0, 0.45);
      cfg.assembly.k_inner = 1.0;
      cfg.assembly.k_outer = 10.0;
      cfg.assembly.interface_model = InterfaceModel::SharpGaussPoint;
      cfg.assembly.enforce_body_temperature = true;
      cfg.assembly.body_temperature = t_body;
      cfg.bcs.setAllDirichlet([t_fluid](double, double, double) { return t_fluid; });

      auto res = ThermalPoissonSolver3D::solve(cfg);
      check(res.solver_stats.converged,
            "3D heated_body converges for " + to_string(t));
      auto [it_min, it_max] = std::minmax_element(res.temperature.begin(), res.temperature.end());
      check(*it_min >= t_lo - 1e-8 && *it_max <= t_hi + 1e-8,
            "3D heated_body stays within [T_min, T_max] without overshoot for " + to_string(t));
    }
  }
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
    cfg.element_type = t;
    cfg.geometry = nullptr;
    cfg.assembly.k_outer = 2.0;
    cfg.assembly.heat_source = makeManufacturedSinSource3D(2.0);
    cfg.exact_solution = makeManufacturedSinExactSolution3D();
    cfg.bcs.setAllDirichlet(cfg.exact_solution);

    const int n_coarse = (t == ElementType3D::H2) ? 3 : 4;
    const int n_fine = (t == ElementType3D::H2) ? 6 : 8;
    cfg.nx = cfg.ny = cfg.nz = n_coarse;
    auto coarse = ThermalPoissonSolver3D::solve(cfg);
    cfg.nx = cfg.ny = cfg.nz = n_fine;
    auto fine = ThermalPoissonSolver3D::solve(cfg);

    check(coarse.solver_stats.converged && fine.solver_stats.converged,
          "3D Manufactured Poisson converges for " + to_string(t));
    double err_limit = 1.2e-1;
    double min_rate = 1.85;
    if (t == ElementType3D::H1) { err_limit = 6.0e-2; min_rate = 1.85; }
    else if (t == ElementType3D::H2) { err_limit = 5.0e-3; min_rate = 2.85; }
    else if (t == ElementType3D::T1) { err_limit = 1.2e-1; min_rate = 1.80; }
    checkLess(fine.relative_l2_error.value(), err_limit,
              "3D Manufactured Poisson accuracy for " + to_string(t));
    double rate = std::log(coarse.relative_l2_error.value() /
                           fine.relative_l2_error.value()) /
                  std::log(2.0);
    checkGreater(rate, min_rate,
                 "3D Manufactured Poisson convergence rate for " + to_string(t));
  }

  // 3D Spherical inclusion IBM refinement rate test (H1, SharpGaussPoint).
  SimulationConfig3D scfg;
  scfg.element_type = ElementType3D::H1;
  scfg.geometry = std::make_shared<SphereGeometry3D>(0.0, 0.0, 0.0, 0.5);
  scfg.assembly.k_inner = 1.0;
  scfg.assembly.k_outer = 10.0;
  scfg.assembly.interface_model = InterfaceModel::SharpGaussPoint;
  scfg.exact_solution =
      makeSphericalInclusionExactSolution(0.0, 0.0, 0.0, 0.5, 1.0, 10.0);
  scfg.bcs.setAllDirichlet(scfg.exact_solution);

  scfg.nx = scfg.ny = scfg.nz = 8;
  auto coarse = ThermalPoissonSolver3D::solve(scfg);
  scfg.nx = scfg.ny = scfg.nz = 16;
  auto fine = ThermalPoissonSolver3D::solve(scfg);
  check(coarse.solver_stats.converged && fine.solver_stats.converged,
        "3D Spherical IBM benchmark converges");
  double s_rate = std::log(coarse.relative_l2_error.value() /
                           fine.relative_l2_error.value()) /
                  std::log(2.0);
  checkGreater(s_rate, 0.60,
               "3D Spherical IBM L2 convergence rate >= 0.60");
}

}  // namespace

int main() {
  std::cout << "Running IBMThermalPoisson 2D & 3D test suite...\n";
  testInputValidation();
  testGeometriesAndCSG();
  testShapeFunctionsAndQuadrature();
  testLinearSolvers();
  testManufacturedPoissonAllElements();
  testCircularIBMBenchmark();
  testNeumannAndRobinBCs();
  testHeatedBodyBounds();
  test3DGeometriesAndElements();
  test3DManufacturedAndSphereIBM();

  std::cout << "Tests completed: " << g_passed << " passed, " << g_failed
            << " failed.\n";
  return (g_failed == 0) ? 0 : 1;
}
