// =============================================================================
// File: examples/custom_csg_example.cpp
// Description: Standalone C++17 example showing how to use libibm_thermal as a
//              reusable library to solve a multi-inclusion CSG heat conduction
//              problem with mixed Dirichlet, Neumann, and Robin BCs.
// =============================================================================

#include <cmath>
#include <iostream>
#include <memory>
#include <vector>

#include "ibm_thermal/boundary_conditions.hpp"
#include "ibm_thermal/geometry.hpp"
#include "ibm_thermal/io.hpp"
#include "ibm_thermal/solver.hpp"

int main() {
  using namespace ibm_thermal;

  // 1. Construct a composite heat-sink geometry via CSG:
  //    A rounded rectangular core with two circular cooling channels removed.
  auto core = std::make_shared<RoundedRectangleGeometry>(0.0, 0.0, 1.2, 0.8, 0.12);
  auto hole_left = std::make_shared<CircleGeometry>(-0.32, 0.0, 0.16);
  auto hole_right = std::make_shared<CircleGeometry>(0.32, 0.0, 0.16);
  auto holes = std::make_shared<CSGUnion>(
      std::vector<GeometryPtr>{hole_left, hole_right});
  auto heatsink = std::make_shared<CSGDifference>(core, holes);

  // 2. Configure the 2D thermal Poisson simulation.
  SimulationConfig cfg;
  cfg.nx = 50;
  cfg.ny = 50;
  cfg.element_type = ElementType::Q2;
  cfg.geometry = heatsink;

  // High-conductivity metal core (k1 = 20) inside an insulating matrix (k2 = 1).
  cfg.assembly.k_inner = 20.0;
  cfg.assembly.k_outer = 1.0;
  cfg.assembly.interface_model = InterfaceModel::DiffuseTanh;
  cfg.assembly.blending = ConductivityBlending::Harmonic;
  cfg.assembly.interface_width_factor = 1.5;
  cfg.assembly.heat_source = [](double x, double y) {
    // Localized Gaussian heat source near the center.
    return 15.0 * std::exp(-8.0 * (x * x + y * y));
  };

  // Mixed boundary conditions:
  //   West  : fixed hot wall T = 100
  //   East  : convective cooling h = 10, T_inf = 20
  //   South : insulated (adiabatic)
  //   North : insulated (adiabatic)
  cfg.bcs.set(BoundaryEdge::West, EdgeBoundaryCondition::dirichletConst(100.0));
  cfg.bcs.set(BoundaryEdge::East,
              EdgeBoundaryCondition::robin(10.0, [](double, double) { return 20.0; }));
  cfg.bcs.set(BoundaryEdge::South, EdgeBoundaryCondition::adiabatic());
  cfg.bcs.set(BoundaryEdge::North, EdgeBoundaryCondition::adiabatic());

  // SSOR-preconditioned Conjugate Gradient.
  cfg.linear_solver.solver = LinearSolverType::CG;
  cfg.linear_solver.preconditioner = PreconditionerType::SSOR;
  cfg.linear_solver.ssor_omega = 1.25;
  cfg.linear_solver.verbose = true;

  // 3. Solve and export to CSV + ParaView VTK.
  auto result = ThermalPoissonSolver::solve(cfg);
  writeCSV("csg_heatsink.csv", result);
  writeVTK("csg_heatsink.vtk", result);

  std::cout << "CSG heatsink simulation completed (" << result.mesh.numNodes()
            << " DOFs, converged=" << (result.solver_stats.converged ? "yes" : "no")
            << ").\n";
  return 0;
}
