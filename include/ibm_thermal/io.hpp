// =============================================================================
// File: include/ibm_thermal/io.hpp
// Description: CSV and legacy ASCII VTK (Unstructured Grid) exporters for
//              Q1, Q2, P1, and P2 meshes, plus cross-platform memory profiling.
// =============================================================================

#ifndef IBM_THERMAL_IO_HPP
#define IBM_THERMAL_IO_HPP

#include <string>

#include "ibm_thermal/solver.hpp"
#include "ibm_thermal/solver3d.hpp"

namespace ibm_thermal {

/**
 * @brief Writes nodal simulation results to a CSV file for Python/spreadsheet analysis.
 *
 * Output columns:
 *   X,Y,T_FEM,SDF,Phase,Conductivity[,T_Exact,AbsError]
 *
 * Args:
 *   filepath: Destination CSV file path.
 *   result: Completed SimulationResult from ThermalPoissonSolver::solve().
 *
 * Throws:
 *   std::runtime_error: If the file cannot be opened for writing.
 */
void writeCSV(const std::string& filepath, const SimulationResult& result);

/**
 * @brief Exports the 2D mesh and scalar fields to a ParaView-compatible ASCII VTK file.
 *
 * Automatically writes the correct VTK Unstructured Grid cell type:
 *   - Q1 -> VTK_QUAD (9)
 *   - Q2 -> VTK_BIQUADRATIC_QUAD (28)
 *   - P1 -> VTK_TRIANGLE (5)
 *   - P2 -> VTK_QUADRATIC_TRIANGLE (22)
 * Includes Temperature, SignedDistance, PhaseFraction, Conductivity, and
 * (when available) ExactTemperature and AbsoluteError point data arrays.
 *
 * Args:
 *   filepath: Destination .vtk file path.
 *   result: Completed SimulationResult from ThermalPoissonSolver::solve().
 *
 * Throws:
 *   std::runtime_error: If the file cannot be opened for writing.
 */
void writeVTK(const std::string& filepath, const SimulationResult& result);

/**
 * @brief Writes 3D nodal simulation results to a CSV file.
 *
 * Output columns:
 *   X,Y,Z,T_FEM,SDF,Phase,Conductivity[,T_Exact,AbsError]
 *
 * Args:
 *   filepath: Destination CSV file path.
 *   result: Completed SimulationResult3D from ThermalPoissonSolver3D::solve().
 *
 * Throws:
 *   std::runtime_error: If the file cannot be opened for writing.
 */
void writeCSV3D(const std::string& filepath, const SimulationResult3D& result);

/**
 * @brief Exports the 3D mesh and scalar fields to a ParaView-compatible ASCII VTK file.
 *
 * Automatically writes the correct VTK 3D Unstructured Grid cell type:
 *   - H1 -> VTK_HEXAHEDRON (12)
 *   - H2 -> VTK_TRIQUADRATIC_HEXAHEDRON (29)
 *   - T1 -> VTK_TETRA (10)
 *
 * Args:
 *   filepath: Destination .vtk file path.
 *   result: Completed SimulationResult3D from ThermalPoissonSolver3D::solve().
 *
 * Throws:
 *   std::runtime_error: If the file cannot be opened for writing.
 */
void writeVTK3D(const std::string& filepath, const SimulationResult3D& result);

/**
 * @brief Queries peak resident memory usage of the current process in megabytes.
 *
 * Cross-platform implementation supporting Windows (PSAPI), Linux (/proc or
 * getrusage), and macOS (getrusage).
 *
 * Returns:
 *   Peak resident set size in MiB, or -1.0 if unavailable on the platform.
 */
double getPeakMemoryMB();

}  // namespace ibm_thermal

#endif  // IBM_THERMAL_IO_HPP
