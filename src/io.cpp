// =============================================================================
// File: src/io.cpp
// Description: CSV and ParaView VTK exporters and cross-platform memory profiler.
// =============================================================================

#include "ibm_thermal/io.hpp"

#include <fstream>
#include <iomanip>
#include <stdexcept>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#elif defined(__linux__) || defined(__APPLE__)
#include <sys/resource.h>
#endif

namespace ibm_thermal {

namespace {

int vtkCellType(ElementType type) {
  switch (type) {
    case ElementType::Q1: return 9;   // VTK_QUAD
    case ElementType::Q2: return 28;  // VTK_BIQUADRATIC_QUAD
    case ElementType::P1: return 5;   // VTK_TRIANGLE
    case ElementType::P2: return 22;  // VTK_QUADRATIC_TRIANGLE
  }
  return 9;
}

int vtkCellType3D(ElementType3D type) {
  switch (type) {
    case ElementType3D::H1: return 12;  // VTK_HEXAHEDRON
    case ElementType3D::H2: return 29;  // VTK_TRIQUADRATIC_HEXAHEDRON
    case ElementType3D::T1: return 10;  // VTK_TETRA
  }
  return 12;
}

}  // namespace

void writeCSV(const std::string& filepath, const SimulationResult& result) {
  std::ofstream ofs(filepath);
  if (!ofs.is_open()) {
    throw std::runtime_error("writeCSV: failed to open file '" + filepath + "'.");
  }

  const bool has_exact = !result.exact_temperature.empty();
  ofs << "X,Y,T_FEM,SDF,Phase,Conductivity";
  if (has_exact) {
    ofs << ",T_Exact,AbsError";
  }
  ofs << "\n";

  ofs << std::setprecision(10);
  const int n = result.mesh.numNodes();
  for (int i = 0; i < n; ++i) {
    const auto& pt = result.mesh.node(i);
    const std::size_t idx = static_cast<std::size_t>(i);
    ofs << pt[0] << "," << pt[1] << "," << result.temperature[idx] << ","
        << result.node_sdf[idx] << "," << result.node_phi[idx] << ","
        << result.node_k[idx];
    if (has_exact) {
      ofs << "," << result.exact_temperature[idx] << ","
          << result.absolute_error[idx];
    }
    ofs << "\n";
  }
}

void writeVTK(const std::string& filepath, const SimulationResult& result) {
  std::ofstream ofs(filepath);
  if (!ofs.is_open()) {
    throw std::runtime_error("writeVTK: failed to open file '" + filepath + "'.");
  }

  const auto& mesh = result.mesh;
  const int n_nodes = mesh.numNodes();
  const int n_elems = mesh.numElements();
  const int n_en = mesh.nodesPerElement();
  const int cell_type = vtkCellType(mesh.elementType());

  ofs << "# vtk DataFile Version 2.0\n";
  ofs << "IBMThermalPoisson 2D Temperature Field\n";
  ofs << "ASCII\n";
  ofs << "DATASET UNSTRUCTURED_GRID\n";

  ofs << "POINTS " << n_nodes << " double\n";
  ofs << std::scientific << std::setprecision(8);
  for (int i = 0; i < n_nodes; ++i) {
    const auto& pt = mesh.node(i);
    ofs << pt[0] << " " << pt[1] << " 0.0\n";
  }

  ofs << "\nCELLS " << n_elems << " " << n_elems * (n_en + 1) << "\n";
  for (int e = 0; e < n_elems; ++e) {
    const auto& conn = mesh.element(e);
    ofs << n_en;
    for (int id : conn) {
      ofs << " " << id;
    }
    ofs << "\n";
  }

  ofs << "\nCELL_TYPES " << n_elems << "\n";
  for (int e = 0; e < n_elems; ++e) {
    ofs << cell_type << "\n";
  }

  auto writeScalarField = [&](const std::string& field_name,
                              const std::vector<double>& data) {
    ofs << "SCALARS " << field_name << " double 1\n";
    ofs << "LOOKUP_TABLE default\n";
    for (int i = 0; i < n_nodes; ++i) {
      ofs << data[static_cast<std::size_t>(i)] << "\n";
    }
  };

  ofs << "\nPOINT_DATA " << n_nodes << "\n";
  writeScalarField("Temperature", result.temperature);
  writeScalarField("SignedDistance", result.node_sdf);
  writeScalarField("PhaseFraction", result.node_phi);
  writeScalarField("Conductivity", result.node_k);

  if (!result.exact_temperature.empty()) {
    writeScalarField("ExactTemperature", result.exact_temperature);
    writeScalarField("AbsoluteError", result.absolute_error);
  }
}

void writeCSV3D(const std::string& filepath, const SimulationResult3D& result) {
  std::ofstream ofs(filepath);
  if (!ofs.is_open()) {
    throw std::runtime_error("writeCSV3D: failed to open file '" + filepath + "'.");
  }

  const bool has_exact = !result.exact_temperature.empty();
  ofs << "X,Y,Z,T_FEM,SDF,Phase,Conductivity";
  if (has_exact) {
    ofs << ",T_Exact,AbsError";
  }
  ofs << "\n";

  ofs << std::setprecision(10);
  const int n = result.mesh.numNodes();
  for (int i = 0; i < n; ++i) {
    const auto& pt = result.mesh.node(i);
    const std::size_t idx = static_cast<std::size_t>(i);
    ofs << pt[0] << "," << pt[1] << "," << pt[2] << ","
        << result.temperature[idx] << "," << result.node_sdf[idx] << ","
        << result.node_phi[idx] << "," << result.node_k[idx];
    if (has_exact) {
      ofs << "," << result.exact_temperature[idx] << ","
          << result.absolute_error[idx];
    }
    ofs << "\n";
  }
}

void writeVTK3D(const std::string& filepath, const SimulationResult3D& result) {
  std::ofstream ofs(filepath);
  if (!ofs.is_open()) {
    throw std::runtime_error("writeVTK3D: failed to open file '" + filepath + "'.");
  }

  const auto& mesh = result.mesh;
  const int n_nodes = mesh.numNodes();
  const int n_elems = mesh.numElements();
  const int n_en = mesh.nodesPerElement();
  const int cell_type = vtkCellType3D(mesh.elementType());

  ofs << "# vtk DataFile Version 2.0\n";
  ofs << "IBMThermalPoisson 3D Temperature Field\n";
  ofs << "ASCII\n";
  ofs << "DATASET UNSTRUCTURED_GRID\n";

  ofs << "POINTS " << n_nodes << " double\n";
  ofs << std::scientific << std::setprecision(8);
  for (int i = 0; i < n_nodes; ++i) {
    const auto& pt = mesh.node(i);
    ofs << pt[0] << " " << pt[1] << " " << pt[2] << "\n";
  }

  ofs << "\nCELLS " << n_elems << " " << n_elems * (n_en + 1) << "\n";
  for (int e = 0; e < n_elems; ++e) {
    const auto& conn = mesh.element(e);
    ofs << n_en;
    for (int id : conn) {
      ofs << " " << id;
    }
    ofs << "\n";
  }

  ofs << "\nCELL_TYPES " << n_elems << "\n";
  for (int e = 0; e < n_elems; ++e) {
    ofs << cell_type << "\n";
  }

  auto writeScalarField = [&](const std::string& field_name,
                              const std::vector<double>& data) {
    ofs << "SCALARS " << field_name << " double 1\n";
    ofs << "LOOKUP_TABLE default\n";
    for (int i = 0; i < n_nodes; ++i) {
      ofs << data[static_cast<std::size_t>(i)] << "\n";
    }
  };

  ofs << "\nPOINT_DATA " << n_nodes << "\n";
  writeScalarField("Temperature", result.temperature);
  writeScalarField("SignedDistance", result.node_sdf);
  writeScalarField("PhaseFraction", result.node_phi);
  writeScalarField("Conductivity", result.node_k);

  if (!result.exact_temperature.empty()) {
    writeScalarField("ExactTemperature", result.exact_temperature);
    writeScalarField("AbsoluteError", result.absolute_error);
  }
}

double getPeakMemoryMB() {
#ifdef _WIN32
  PROCESS_MEMORY_COUNTERS pmc;
  if (GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof(pmc))) {
    return static_cast<double>(pmc.PeakWorkingSetSize) / (1024.0 * 1024.0);
  }
  return -1.0;
#elif defined(__APPLE__)
  struct rusage usage;
  if (getrusage(RUSAGE_SELF, &usage) == 0) {
    // macOS reports ru_maxrss in bytes.
    return static_cast<double>(usage.ru_maxrss) / (1024.0 * 1024.0);
  }
  return -1.0;
#elif defined(__linux__)
  struct rusage usage;
  if (getrusage(RUSAGE_SELF, &usage) == 0) {
    // Linux reports ru_maxrss in kilobytes.
    return static_cast<double>(usage.ru_maxrss) / 1024.0;
  }
  return -1.0;
#else
  return -1.0;
#endif
}

}  // namespace ibm_thermal
