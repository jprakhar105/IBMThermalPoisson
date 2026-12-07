# Poisson Solver (`IBMThermalPoisson`)

A modular, header-documented **C++17 2D & 3D Finite Element Library, CLI, and Interactive CFD Web Workbench** for solving the steady-state heterogeneous **Thermal Poisson Equation** using the **Immersed Boundary Method (IBM)**, complete with Signed Distance Field (SDF) geometries, Constructive Solid Geometry (CSG), unified 2D/3D elements, SSOR-preconditioned Conjugate Gradient smoothing, and ParaView VTK export.

**Quick Access (No Build Required):**
- **Live Interactive 2D & 3D Web Solver (GitHub Pages):** [https://jprakhar105.github.io/IBMThermalPoisson/](https://jprakhar105.github.io/IBMThermalPoisson/)
- **Compiled Technical Report (PDF):** [https://jprakhar105.github.io/IBMThermalPoisson/technical_report.pdf](https://jprakhar105.github.io/IBMThermalPoisson/technical_report.pdf)
- **Pre-Built Binaries (Windows / Linux / macOS):** [Latest GitHub Release](https://github.com/jprakhar105/IBMThermalPoisson/releases/latest)

$$-\nabla \cdot \bigl(k(\mathbf{x})\,\nabla T(\mathbf{x})\bigr) = f(\mathbf{x}) \quad \text{in } \Omega \subset \mathbb{R}^d \quad (d \in \{2, 3\})$$

---

## Key Features

- **Unified 2D & 3D Finite Element Discretizations**:
  - **2D**: `Q1` (4-node quad), `Q2` (9-node quad), `P1` (3-node tri), `P2` (6-node tri)
  - **3D**: `H1` (8-node hex), `H2` (27-node triquadratic hex), `T1` (4-node conforming 6-tet Kuhn tetrahedron)
  - High-order Gauss–Legendre (quad/hex), positive-weight Dunavant (tri), and Keast (tet) quadrature rules
- **Exact SDF Geometry & CSG Engine (2D & 3D)**:
  - **2D Primitives**: `Circle`, `Ellipse` (exact Newton closest-point SDF), `Rectangle`, `RoundedRectangle`, `Annulus`, `RegularPolygon`, `Star`, `Polygon`
  - **3D Primitives**: `Sphere`, `Box`, `Cylinder`, `Ellipsoid`, `Torus`, `HollowSphere`
  - **CSG Combinators**: `CSGUnion` (exact or $C^1$-smooth fillet), `CSGIntersection`, `CSGDifference`, rigid transforms, and custom user SDF hooks
- **Selectable IBM Interface & Conductivity Models**:
  - Interface models: `DiffuseCosine` ($C^1$ Heaviside), `DiffuseTanh` ($C^\infty$), `SharpGaussPoint`, `SharpElementWise`
  - Conductivity blending: `Arithmetic` (Voigt) and `Harmonic` (Reuss) averaging
- **Boundary Conditions & Sources**:
  - Edge-wise (2D) and face-wise (3D) **Dirichlet**, **Neumann** (heat flux / adiabatic), and **Robin** (convective cooling) BCs, plus arbitrary volumetric heat sources $f(\mathbf{x})$
- **Fast CSR Sparse Linear Algebra & Smoothers**:
  - $O(\text{nnz})$ symmetric Dirichlet elimination + sorted **Compressed Sparse Row (CSR)** storage
  - **Preconditioned Conjugate Gradient (PCG)** (`None`, `Jacobi`, matrix-free **SSOR** smoother) and **Jacobi-BiCGSTAB**
- **Minimalistic Local Web GUI (Zero Python Pip Dependencies)**:
  - Pure Python stdlib HTTP server (`gui/server.py`) + single-page Plotly frontend (`gui/static/index.html`)
  - Interactive 2D contour/error viewer and rotatable 3D isosurface + X/Y/Z cross-section slice slider
  - One-click `.vtk` (ParaView) and `.csv` export

---

## Repository Structure

```text
IBMThermalPoisson/
├── CMakeLists.txt                     # CMake build (static lib + CLI + example + CTest)
├── Makefile                           # Cross-platform GNU Make fallback
├── docs/
│   └── MATHEMATICAL_FORMULATION.md    # 2D & 3D PDE, weak form, SDF, IBM & PCG theory
├── include/ibm_thermal/
│   ├── types.hpp                      # 2D/3D enums, constants, and solver configs
│   ├── geometry.hpp / geometry3d.hpp  # Exact 2D & 3D SDF primitives + CSG combinators
│   ├── mesh.hpp / mesh3d.hpp          # Structured 2D (Q1/Q2/P1/P2) & 3D (H1/H2/T1) meshes
│   ├── finite_element.hpp / *3d.hpp   # 1D/2D/3D shape functions & quadrature rules
│   ├── sparse_matrix.hpp              # SparseRowMap assembly + sorted CSR matrix
│   ├── linear_solver.hpp              # PCG (None/Jacobi/SSOR) & Jacobi-BiCGSTAB
│   ├── boundary_conditions.hpp        # 2D Dirichlet, Neumann, and Robin BC specs
│   ├── assembler.hpp                  # 2D weak-form IBM stiffness & load assembler
│   ├── solver.hpp / solver3d.hpp      # High-level 2D & 3D facades + exact benchmarks
│   └── io.hpp                         # 2D/3D CSV & VTK exporters + RSS memory profiler
├── src/                               # Library implementations + unified 2D/3D CLI
├── gui/
│   ├── server.py                      # Zero-dependency local HTTP server (Python stdlib)
│   └── static/index.html              # Minimalistic 2D/3D Plotly Studio frontend
├── examples/
│   └── custom_csg_example.cpp         # C++ API demo: CSG heatsink + Robin BCs
└── tests/
    └── test_suite.cpp                 # 2D & 3D unit + FEM convergence test suite
```

---

## Building

### Option 1: Windows PowerShell (No CMake Required)

```powershell
.\build.ps1
```

Auto-detects `g++` (MinGW/MSYS2/WinLibs), `clang++`, or `cmake`, builds `build\ibm_thermal_cli.exe`, and runs the 2D & 3D test suite.

### Option 2: CMake (Linux, macOS, Windows)

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

### Option 3: GNU Make / Direct `g++`

```bash
make          # Builds ibm_thermal_cli
make test     # Builds and runs the 2D & 3D unit & convergence test suite
make example  # Builds and runs examples/custom_csg_example.cpp
```

---

## Launching the Minimalistic Web GUI

Once `ibm_thermal_cli` is compiled, launch the local Web GUI (requires only Python 3.8+ — no `pip install` needed):

```bash
python gui/server.py
```

This starts a local server at `http://127.0.0.1:8050` and opens it in your browser, where you can switch between **2D Plane** and **3D Volume**, choose any geometry/element/IBM/preconditioner combination, inspect live temperature/conductivity/phase/error fields, drag the 3D cross-section slice slider, rotate the 3D isosurface view, and download `.vtk` or `.csv` files.

---

## CLI Usage Examples

**2D Circular Inclusion Analytical Benchmark (`Q2`, diffuse cosine IBM, SSOR-PCG):**
```bash
./build/ibm_thermal_cli --dim 2 --geometry circle --element Q2 --nx 60 --precond ssor --output circle_q2
```

**2D $h$-Refinement Convergence Study (`P2` triangles, harmonic blending):**
```bash
./build/ibm_thermal_cli --dim 2 --geometry circle --element P2 --blending harmonic --convergence --output conv_p2
```

**3D Spherical Inclusion Analytical Benchmark (`H1` hexahedra, SSOR-PCG):**
```bash
./build/ibm_thermal_cli --dim 3 --geometry sphere --element H1 --nx 16 --precond ssor --output sphere_h1
```

**3D Composite CSG Block with Cylindrical Cooling Channel (`T1` tetrahedra, convective Robin BC):**
```bash
./build/ibm_thermal_cli --dim 3 --geometry csg_demo --element T1 --nx 14 --k1 20 --k2 1 \
  --interface diffuse_tanh --blending harmonic --bc convective --source 5.0 --output csg_3d
```

**3D High-Order Triquadratic Hexahedra (`H2` 27-node hex, Torus inclusion):**
```bash
./build/ibm_thermal_cli --dim 3 --geometry torus --element H2 --nx 10 --bc heated_plate --output torus_h2
```

Any exported `.vtk` file can also be opened directly in **ParaView**.

---

## GitHub Pages Deployment

The repository includes an automated GitHub Actions workflow ([.github/workflows/pages.yml](.github/workflows/pages.yml)) that compiles the C++17 library, runs the full 2D & 3D verification test suite on Ubuntu, and deploys the interactive Web Workbench (`gui/static/index.html` + `gui/static/fem_engine.js`) to **GitHub Pages**.

On GitHub Pages (with no backend server), the workbench runs the exact same 2D & 3D IBM-FEM + SSOR-PCG formulation natively inside the browser—including the Custom Composite CSG builder, 2D Object Cutaway, 3D Filled Volume, and client-side `.vtk` / `.csv` downloads.

To enable it once on your repository:
1. Open **Settings → Pages** on GitHub.
2. Under **Build and deployment → Source**, select **GitHub Actions**.
3. Push to `main` (or re-run the workflow in the **Actions** tab) to publish at `https://jprakhar105.github.io/IBMThermalPoisson/`.

## Documentation & Technical Report

- **Compiled Technical Report (PDF)**: [View / Download `technical_report.pdf`](https://jprakhar105.github.io/IBMThermalPoisson/technical_report.pdf) — Automatically compiled from [docs/technical_report.tex](docs/technical_report.tex) by GitHub Actions on every push (and attached to the [Latest Release](https://github.com/jprakhar105/IBMThermalPoisson/releases/latest)). Covers full derivations of the governing PDE, weak form, Lax–Milgram well-posedness, exact 2D/3D SDFs and CSG, isoparametric `Q1/Q2/P1/P2/H1/H2/T1` elements, 6-tet Kuhn triangulation, matrix-free SSOR-PCG symmetry proof, exact 2D circular & 3D spherical analytical solutions, CLI/API reference, and TikZ pipeline architecture.
- **Quick Markdown Reference**: [docs/MATHEMATICAL_FORMULATION.md](docs/MATHEMATICAL_FORMULATION.md).

## License

Released under the [MIT License](LICENSE).
