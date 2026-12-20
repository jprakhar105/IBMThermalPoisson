# Poisson Solver (`IBMThermalPoisson`)

This project is a C++17 library, command-line tool, and interactive web workbench for simulating steady-state heat transfer in 2D and 3D. It solves the Thermal Poisson Equation across regions made of different materials, such as a solid object sitting inside a surrounding fluid or matrix:

$$-\nabla \cdot \bigl(k(\mathbf{x})\,\nabla T(\mathbf{x})\bigr) = f(\mathbf{x}) \quad \text{in } \Omega \subset \mathbb{R}^d \quad (d \in \{2, 3\})$$

Instead of generating a complicated mesh that wraps around every curve of an object, the solver uses the Immersed Boundary Method (IBM). A simple regular grid covers the whole box, while the shape inside is described mathematically using a Signed Distance Field. That design makes it easy to move objects around, swap shapes, or combine multiple shapes without ever remeshing.

### Quick Access (No Setup Required)

- **Live 2D & 3D Web Solver:** [jprakhar105.github.io/IBMThermalPoisson](https://jprakhar105.github.io/IBMThermalPoisson/)
- **Technical Report (PDF):** [Download or read technical_report.pdf](https://jprakhar105.github.io/IBMThermalPoisson/technical_report.pdf)
- **Ready-to-Run Binaries (Windows & Linux):** [Latest GitHub Release](https://github.com/jprakhar105/IBMThermalPoisson/releases/latest)

---

## What It Can Do

**Flexible 2D and 3D Shapes.**
The library ships with built-in 2D shapes (circles, ellipses, rectangles, rounded rectangles, hollow rings, polygons, and stars) and 3D shapes (spheres, blocks, cylinders, ellipsoids, tori, and hollow shells). You can also combine shapes with union, subtraction, and intersection rules to model cooling channels, perforated plates, or multi-body assemblies, either from C++, the command line, or the interactive shape builder in the web UI.

**Choice of Finite Elements.**
All elements have straight sides, with both linear and quadratic polynomial bases available in 2D and 3D:
- **2D:** `Q1` (4-node linear quad), `Q2` (9-node quadratic quad), `P1` (3-node linear triangle), and `P2` (6-node quadratic triangle)
- **3D:** `H1` (8-node linear hex), `H2` (27-node quadratic hex), and `T1` (4-node linear tetrahedron using a 6-tet subdivision)

With an immersed material boundary cutting across a regular grid, every element family converges at roughly first order (`O(h)`). Because quadratic elements do not beat linear elements per degree of freedom across an immersed jump, **`Q1` (2D) and `H1` (3D) paired with sharp Gauss-point sampling** are the defaults and deliver the best accuracy per DOF. Quadratic elements (`Q2`, `P2`, `H2`) still reach full `O(h^3)` convergence on smooth single-material fields.

**Heat Conditions and Material Transitions.**
Every outer wall can hold a fixed temperature (Dirichlet), pass a prescribed heat flux or stay insulated (Neumann), or cool convectively into an ambient fluid (Robin). You can choose from built-in presets or open Custom Wall Conditions in the web workbench (or `--bc custom --wall-bcs` on the CLI) to configure every wall independently, with an option to pin the immersed solid body itself to a target temperature. Across the boundary between materials, you can switch between sharp Gauss-point sampling, smooth transitions (cosine or hyperbolic tangent), and cell-by-cell classification, paired with either linear (arithmetic) or inverse (harmonic) conductivity blending.

**Fast Sparse Linear Algebra.**
Stiffness matrices are stored in sorted Compressed Sparse Row (CSR) format and solved with Preconditioned Conjugate Gradient (PCG) or BiCGSTAB. Adding the matrix-free SSOR smoother cuts iteration counts significantly without requiring extra matrix memory.

**Interactive Web Workbench and ParaView Export.**
The web interface lets you place shapes visually, adjust object and fluid temperatures, view heat-flow streamlines and cutaway slices, and download `.csv` or ParaView-ready `.vtk` files. On GitHub Pages it runs directly in your browser using a matching client-side solver; when launched locally, it automatically connects to the compiled C++17 binary. Automated CI checks verify numerical agreement between the C++ binary and the browser engine across 2D and 3D test cases.

---

## Immersed Boundary Convergence Benchmarks

Measured continuous relative $L^2(\Omega)$ errors on the 2D circular inclusion benchmark ($R = 0.5$, $k_1 = 1$, $k_2 = 10$, arithmetic blending, SSOR-PCG at $10^{-12}$ tolerance):

| Element | Interface | `N = 10` $L^2$ | `N = 20` $L^2$ | `N = 40` $L^2$ | `N = 80` $L^2$ | Final Rate | DOFs (`N=40 / 80`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`Q1`** | `sharp_gauss` | `2.33e-2` | `1.28e-2` | `6.87e-3` | `3.26e-3` | `1.08` | `1,681 / 6,561` |
| `Q2` | `sharp_gauss` | `1.46e-2` | `5.20e-3` | `2.81e-3` | `1.50e-3` | `0.91` | `6,561 / 25,921` |
| `P1` | `sharp_gauss` | `1.81e-2` | `1.24e-2` | `6.68e-3` | `3.79e-3` | `0.82` | `1,681 / 6,561` |
| `P2` | `sharp_gauss` | `1.87e-2` | `5.75e-3` | `3.02e-3` | `1.58e-3` | `0.93` | `6,561 / 25,921` |
| `Q1` | `diffuse_cosine` | `3.39e-2` | `2.87e-2` | `1.91e-2` | `1.09e-2` | `0.82` | `1,681 / 6,561` |
| `Q2` | `diffuse_cosine` | `3.19e-2` | `2.65e-2` | `1.66e-2` | `9.20e-3` | `0.85` | `6,561 / 25,921` |

Comparing equal DOF counts (`6,561` DOFs: `Q1` at `N = 80` vs. `Q2` at `N = 40`), linear `Q1` with `sharp_gauss` achieves nearly identical accuracy (`3.26e-3` vs. `2.81e-3`) with fewer solver iterations (`84` vs. `101`) and a much sparser stiffness matrix. The same behavior holds on the 3D spherical inclusion benchmark ($R = 0.5$, $k_1 = 1$, $k_2 = 10$, `sharp_gauss`), where at `4,913` DOFs `H1` (`N = 16`, `6.93e-3`, 20 iters) outperforms both `T1` (`N = 16`, `7.25e-3`, 28 iters) and `H2` (`N = 8`, `7.29e-3`, 26 iters).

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
    ├── test_suite.cpp                 # 820-check 2D & 3D C++ verification suite
    ├── test_cli_and_server.py         # End-to-end CLI and hardened server tests
    └── test_js_cpp_parity.js          # C++ vs. browser JS numerical parity test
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

Run the 2D circular validation case with linear quads, sharp interface sampling, and SSOR smoothing:
```bash
./build/ibm_thermal_cli --dim 2 --geometry circle --element Q1 --interface sharp_gauss --nx 60 --precond ssor --output circle_q1
```

Run a 2D mesh-refinement convergence study with quadratic triangles:
```bash
./build/ibm_thermal_cli --dim 2 --geometry circle --element P2 --blending harmonic --convergence --output conv_p2
```

Simulate a hot solid star (`T = 100`) inside a cooler fluid (`T = 20`):
```bash
./build/ibm_thermal_cli --dim 2 --geometry star --element Q1 --nx 50 --bc heated_body --t-body 100 --t-fluid 20 --output hot_star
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
