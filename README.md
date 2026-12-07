# Poisson Solver (`IBMThermalPoisson`)

This project is a C++17 library, command-line tool, and interactive web workbench for simulating steady-state heat transfer in 2D and 3D. It solves the Thermal Poisson Equation across regions made of different materials, such as a solid object sitting inside a surrounding fluid or matrix:

$$-\nabla \cdot \bigl(k(\mathbf{x})\,\nabla T(\mathbf{x})\bigr) = f(\mathbf{x}) \quad \text{in } \Omega \subset \mathbb{R}^d \quad (d \in \{2, 3\})$$

Instead of generating a complicated mesh that wraps around every curve of an object, the solver uses the Immersed Boundary Method (IBM). A simple regular grid covers the whole box, while the shape inside is described mathematically using a Signed Distance Field. That design makes it easy to move objects around, swap shapes, or combine multiple shapes without ever remeshing.

### Quick Access (No Setup Required)

- **Live 2D & 3D Web Solver:** [jprakhar105.github.io/IBMThermalPoisson](https://jprakhar105.github.io/IBMThermalPoisson/)
- **Technical Report (PDF):** [Download or read technical_report.pdf](https://jprakhar105.github.io/IBMThermalPoisson/technical_report.pdf)
- **Ready-to-Run Binaries (Windows, Linux, macOS):** [Latest GitHub Release](https://github.com/jprakhar105/IBMThermalPoisson/releases/latest)

---

## What It Can Do

**Flexible 2D and 3D Shapes.**
The library ships with built-in 2D shapes (circles, ellipses, rectangles, rounded rectangles, hollow rings, polygons, and stars) and 3D shapes (spheres, blocks, cylinders, ellipsoids, tori, and hollow shells). You can also combine shapes with union, subtraction, and intersection rules to model cooling channels, perforated plates, or multi-body assemblies, either from C++, the command line, or the interactive shape builder in the web UI.

**Choice of Finite Elements.**
Depending on whether you want speed or higher accuracy on curved temperature fields, you can pick linear or quadratic elements in both dimensions:
- **2D:** `Q1` (4-node quad), `Q2` (9-node quad), `P1` (3-node triangle), and `P2` (6-node triangle)
- **3D:** `H1` (8-node cube), `H2` (27-node curved cube), and `T1` (4-node tetrahedron using a 6-tet subdivision)

**Heat Conditions and Material Transitions.**
Every outer wall can hold a fixed temperature, pass a prescribed heat flux (including insulated walls), or cool convectively into an ambient fluid. You can also fix the temperature of the immersed solid body itself to simulate a heated object resting inside a cooler fluid. Across the boundary between materials, you can switch between smooth transitions (cosine or hyperbolic tangent) and sharp sampling, paired with either linear (arithmetic) or inverse (harmonic) conductivity blending.

**Fast Sparse Linear Algebra.**
Stiffness matrices are stored in sorted Compressed Sparse Row (CSR) format and solved with Preconditioned Conjugate Gradient (PCG) or BiCGSTAB. Adding the matrix-free SSOR smoother cuts iteration counts significantly without requiring extra matrix memory.

**Interactive Web Workbench and ParaView Export.**
The web interface lets you place shapes visually, adjust object and fluid temperatures, view heat-flow streamlines and cutaway slices, and download `.csv` or ParaView-ready `.vtk` files. On GitHub Pages it runs directly in your browser using a matching client-side solver; when launched locally, it automatically connects to the compiled C++17 binary.

---

## Repository Layout

```text
IBMThermalPoisson/
├── .github/workflows/pages.yml        # Automated C++ tests, PDF build, Pages & Releases
├── CMakeLists.txt                     # Cross-platform CMake build and CTest setup
├── Makefile                           # GNU Make fallback
├── build.ps1                          # Windows PowerShell build helper
├── docs/
│   ├── technical_report.tex           # Source for the compiled technical_report.pdf
│   └── MATHEMATICAL_FORMULATION.md    # Concise equation summary
├── include/ibm_thermal/               # Documented C++17 headers (2D & 3D)
├── src/                               # Library implementation and unified CLI
├── gui/
│   ├── server.py                      # Zero-dependency local Python web server
│   └── static/                        # Browser workbench (index.html + fem_engine.js)
├── examples/
│   └── custom_csg_example.cpp         # C++ API example with composite geometry
└── tests/
    └── test_suite.cpp                 # 475-check 2D & 3D verification suite
```

---

## Building Locally

### Windows (PowerShell)

```powershell
powershell -ExecutionPolicy Bypass -File .\build.ps1
```

This script locates `g++`, `clang++`, or `cmake`, compiles `build\ibm_thermal_cli.exe`, and runs the 2D and 3D test suite.

### CMake (Linux, macOS, Windows)

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

### GNU Make

```bash
make          # Builds ibm_thermal_cli
make test     # Builds and runs the test suite
make example  # Builds and runs the C++ CSG example
```

---

## Launching the Local Web Workbench

After building the solver, start the local server with Python 3.8 or newer (no third-party packages required):

```bash
python gui/server.py
```

Your browser opens at `http://127.0.0.1:8050`. It starts with a centered 2D circle in steady heat flow so you can immediately compare the simulated field against the exact analytical answer, and from there you can switch to 3D, build composite shapes, or adjust temperatures and solvers.

---

## Command-Line Examples

Run the 2D circular validation case with 9-node quads and SSOR smoothing:
```bash
./build/ibm_thermal_cli --dim 2 --geometry circle --element Q2 --nx 60 --precond ssor --output circle_q2
```

Run a 2D mesh-refinement convergence study with quadratic triangles:
```bash
./build/ibm_thermal_cli --dim 2 --geometry circle --element P2 --blending harmonic --convergence --output conv_p2
```

Simulate a hot solid star (`T = 100`) inside a cooler fluid (`T = 20`):
```bash
./build/ibm_thermal_cli --dim 2 --geometry star --element Q2 --nx 50 --bc heated_body --t-body 100 --t-fluid 20 --output hot_star
```

Run the 3D spherical validation case with hexahedral elements:
```bash
./build/ibm_thermal_cli --dim 3 --geometry sphere --element H1 --nx 16 --precond ssor --output sphere_h1
```

Run a custom 3D composite shape (a block with a vertical cylindrical cooling hole):
```bash
./build/ibm_thermal_cli --dim 3 --geometry csg_demo --element T1 --nx 14 --k1 20 --k2 1 --bc convective --output csg_3d
```

Exported `.vtk` files open directly in **ParaView** with temperature, signed distance, material mask, conductivity, and error fields included.

---

## Technical Report and Math Notes

The full mathematical derivations, numerical methods, verification benchmarks, and usage guide are available in the compiled **[Technical Report (PDF)](https://jprakhar105.github.io/IBMThermalPoisson/technical_report.pdf)**, which GitHub Actions builds automatically from [docs/technical_report.tex](docs/technical_report.tex) and also attaches to the [Latest Release](https://github.com/jprakhar105/IBMThermalPoisson/releases/latest). A shorter summary lives in [docs/MATHEMATICAL_FORMULATION.md](docs/MATHEMATICAL_FORMULATION.md).

## License

Released under the [MIT License](LICENSE).
