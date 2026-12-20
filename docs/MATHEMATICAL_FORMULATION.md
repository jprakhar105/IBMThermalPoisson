# Mathematical Formulation Summary

This note gives a quick summary of the equations and numerical methods used in **Poisson Solver** (`IBMThermalPoisson`). For the complete derivations, proofs, and software guide, read the compiled **[Technical Report (PDF)](https://jprakhar105.github.io/IBMThermalPoisson/technical_report.pdf)**.

---

## 1. Governing Equation

Steady-state heat conduction through a 2D or 3D composite domain $\Omega \subset \mathbb{R}^d$ ($d \in \{2, 3\}$) containing an immersed solid $\Omega_1$ (conductivity $k_1 > 0$) inside a surrounding fluid or matrix $\Omega_2$ (conductivity $k_2 > 0$) follows Fourier's law $\mathbf{q} = -k(\mathbf{x})\nabla T$ and energy conservation:

$$-\nabla \cdot \bigl(k(\mathbf{x})\,\nabla T(\mathbf{x})\bigr) + \gamma\,\phi(\mathbf{x})\bigl(T(\mathbf{x}) - T_{\text{body}}\bigr) = f(\mathbf{x}) \qquad \text{in } \Omega$$

Here $f(\mathbf{x})$ is internal volumetric heat generation, $\phi(\mathbf{x}) \in [0, 1]$ is the phase mask ($1$ inside $\Omega_1$, $0$ outside), and $\gamma > 0$ is an optional Immersed Boundary penalty enabled only when holding the solid at a fixed temperature $T_{\text{body}}$.

Outer walls ($\partial\Omega = \Gamma_D \cup \Gamma_N \cup \Gamma_R$) support:
- **Dirichlet ($\Gamma_D$):** fixed wall temperature $T = g_D$
- **Neumann ($\Gamma_N$):** fixed outward heat flux $-k\,\partial T/\partial n = q_n$ ($q_n = 0$ for insulated walls)
- **Robin ($\Gamma_R$):** convective cooling $-k\,\partial T/\partial n = h(T - T_\infty)$ with $h > 0$

---

## 2. Weak Form

Multiplying by a test function $v \in H^1(\Omega)$ with $v|_{\Gamma_D} = 0$ and integrating by parts gives $a(v, T) = \ell(v)$, where:

$$a(v, T) = \int_\Omega k(\mathbf{x})\,\nabla v \cdot \nabla T \, d\Omega + \int_\Omega \gamma\phi\,v T \, d\Omega + \int_{\Gamma_R} h\,v T \, d\Gamma$$

$$\ell(v) = \int_\Omega v\bigl(f + \gamma\phi\,T_{\text{body}}\bigr) \, d\Omega - \int_{\Gamma_N} v\,q_n \, d\Gamma + \int_{\Gamma_R} h\,v T_\infty \, d\Gamma.$$

Because $k > 0$, $\gamma \ge 0$, and $h > 0$, the assembled stiffness matrix $\mathbf{K}$ is Symmetric Positive Definite (SPD). For linear elements (`Q1`, `P1`, `H1`, `T1`), the penalty mass integral is row-sum lumped onto the matrix diagonal to preserve the discrete maximum principle and eliminate temperature overshoot above $T_{\text{body}}$; quadratic elements (`Q2`, `P2`, `H2`) retain the consistent mass form.

---

## 3. Immersed Boundary Method, SDFs, and Material Mixing

Instead of generating a custom mesh that conforms to every curve of the solid object, the Immersed Boundary Method (IBM) keeps a fixed Cartesian grid over the full domain and locates the solid implicitly through its Signed Distance Function $d(\mathbf{x})$ ($d < 0$ inside, $d = 0$ on the surface, $d > 0$ outside). Complex shapes are composed via CSG rules without remeshing:
- **Union:** $\min(d_A, d_B)$ (or $C^1$-smooth polynomial minimum)
- **Intersection:** $\max(d_A, d_B)$
- **Difference:** $\max(d_A, -d_B)$

Cut cells intersected by the interface are handled by one of four IBM models: Sharp Quadrature Sampling (`sharp_gauss`, default sub-cell integration), Smooth Cosine ($C^1$ Peskin-style band of half-width $\varepsilon = \alpha h$), Smooth Tanh ($C^\infty$), or Sharp Cell-by-Cell (`sharp_element`), paired with either Arithmetic ($k = \phi k_1 + (1-\phi)k_2$) or Harmonic ($k = (\phi/k_1 + (1-\phi)/k_2)^{-1}$) conductivity mixing. Temperature continuity across the interface is built into the continuous finite element basis, while normal flux continuity emerges directly from the weak form.

---

## 4. Elements, CSR Storage, and Solvers

| Dimension | Elements | Quadrature | VTK Cell IDs |
| :--- | :--- | :--- | :--- |
| **2D** | `Q1` (4-node), `Q2` (9-node), `P1` (3-node), `P2` (6-node) | Gauss-Legendre / Dunavant | 9, 28, 5, 22 |
| **3D** | `H1` (8-node), `H2` (27-node), `T1` (4-node Kuhn tet) | Gauss-Legendre / Keast | 12, 29, 10 |

Dirichlet conditions are applied in a single $O(\text{nnz})$ symmetric pass before converting to sorted Compressed Sparse Row (CSR) format. The linear system is solved using Preconditioned Conjugate Gradient (unpreconditioned, Jacobi, or matrix-free SSOR smoother) or Jacobi-BiCGSTAB.

---

## 5. Analytical Verification Benchmarks

- **2D Circular Inclusion ($r = \|\mathbf{x}-\mathbf{c}\|_2$):**
  $$T_{\text{exact}}^{(2\text{D})} = \begin{cases} \Delta x, & r < R \\ a\Delta x + b\Delta x / r^2, & r \ge R \end{cases}, \qquad a = \frac{k_1 + k_2}{2k_2}, \quad b = \frac{R^2(k_2 - k_1)}{2k_2}.$$
- **3D Spherical Inclusion ($r = \|\mathbf{x}-\mathbf{c}\|_2$):**
  $$T_{\text{exact}}^{(3\text{D})} = \begin{cases} \Delta x, & r < R \\ a\Delta x + b\Delta x / r^3, & r \ge R \end{cases}, \qquad a = \frac{k_1 + 2k_2}{3k_2}, \quad b = \frac{R^3(k_2 - k_1)}{3k_2}.$$
