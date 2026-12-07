# Mathematical & Scientific Formulation

This document details the mathematical physics, finite element discretization, immersed boundary modeling, and preconditioned Krylov linear algebra implemented in **IBMThermalPoisson**.

---

## 1. Governing PDE: Heterogeneous Thermal Poisson Equation

Steady-state conductive heat transfer in a 2D heterogeneous composite domain $\Omega \subset \mathbb{R}^2$ containing an immersed solid body $\Omega_1 \subset \Omega$ (thermal conductivity $k_1 > 0$) embedded in a surrounding background matrix $\Omega_2 = \Omega \setminus \overline{\Omega}_1$ (thermal conductivity $k_2 > 0$) is governed by Fourier's law $\mathbf{q} = -k(\mathbf{x})\nabla T$ and energy conservation:

$$-\nabla \cdot \bigl(k(\mathbf{x})\,\nabla T(\mathbf{x})\bigr) = f(\mathbf{x}) \qquad \text{in } \Omega$$

where $T(\mathbf{x})$ is the temperature field and $f(\mathbf{x})$ is the volumetric heat generation rate.

The outer boundary $\partial \Omega$ is partitioned into three mutually disjoint subsets $\partial\Omega = \Gamma_D \cup \Gamma_N \cup \Gamma_R$:

| Boundary Type | Physical Meaning | Mathematical Condition |
| :--- | :--- | :--- |
| **Dirichlet** ($\Gamma_D$) | Prescribed wall temperature | $T(\mathbf{x}) = g_D(\mathbf{x})$ |
| **Neumann** ($\Gamma_N$) | Prescribed outward heat flux (adiabatic if $q_n = 0$) | $-k(\mathbf{x})\,\dfrac{\partial T}{\partial n} = q_n(\mathbf{x})$ |
| **Robin** ($\Gamma_R$) | Convective cooling / Newton's law ($h > 0$) | $-k(\mathbf{x})\,\dfrac{\partial T}{\partial n} = h\bigl(T(\mathbf{x}) - T_\infty(\mathbf{x})\bigr)$ |

Across the internal immersed interface $\Gamma_I = \partial \Omega_1$, physical continuity of temperature and normal heat flux requires:

$$[\![T]\!]_{\Gamma_I} = 0, \qquad \left[\!\left[k \frac{\partial T}{\partial n}\right]\!\right]_{\Gamma_I} = 0.$$

---

## 2. Weak (Variational) Formulation

Multiplying the strong form by a test function $v \in H^1_0(\Omega) = \{v \in H^1(\Omega) : v|_{\Gamma_D} = 0\}$ and integrating by parts via Green's first identity yields:

$$\int_\Omega k(\mathbf{x})\,\nabla v \cdot \nabla T \, d\Omega - \int_{\partial\Omega} v\,k(\mathbf{x})\,\frac{\partial T}{\partial n} \, d\Gamma = \int_\Omega v\,f(\mathbf{x}) \, d\Omega.$$

Substituting the Neumann and Robin conditions produces the bilinear form $a(v, T)$ and linear functional $\ell(v)$:

$$a(v, T) = \int_\Omega k(\mathbf{x})\,\nabla v \cdot \nabla T \, d\Omega + \int_{\Gamma_R} h\,v\,T \, d\Gamma$$

$$\ell(v) = \int_\Omega v\,f(\mathbf{x}) \, d\Omega - \int_{\Gamma_N} v\,q_n(\mathbf{x}) \, d\Gamma + \int_{\Gamma_R} h\,v\,T_\infty(\mathbf{x}) \, d\Gamma.$$

Because $k(\mathbf{x}) > 0$ and $h > 0$, $a(\cdot, \cdot)$ is **symmetric, continuous, and coercive** on $H^1(\Omega)$ (provided $|\Gamma_D| + |\Gamma_R| > 0$). By the Lax–Milgram theorem, the variational problem admits a unique solution, and the discretized stiffness matrix $\mathbf{K}$ is **Symmetric Positive Definite (SPD)**.

---

## 3. Immersed Boundary Representation via Signed Distance Fields (SDF)

Instead of generating a body-fitted mesh conforming to $\Gamma_I$, the solver discretizes the bounding rectangle $\Omega = [x_{\min}, x_{\max}] \times [y_{\min}, y_{\max}]$ with a structured background mesh and represents $\Omega_1$ implicitly via its **Signed Distance Function (SDF)**:

$$d(\mathbf{x}) = \begin{cases} -\operatorname{dist}(\mathbf{x}, \Gamma_I), & \mathbf{x} \in \Omega_1 \\ 0, & \mathbf{x} \in \Gamma_I \\ +\operatorname{dist}(\mathbf{x}, \Gamma_I), & \mathbf{x} \in \Omega_2 \end{cases}$$

Exact Euclidean SDFs satisfy the Eikonal property $|\nabla d(\mathbf{x})| = 1$ almost everywhere, ensuring uniform diffuse-interface thickness around curved or anisotropic boundaries (such as ellipses, computed via exact Newton–Raphson closest-point projection, and arbitrary polygons via segment projection + Jordan ray-casting).

### Constructive Solid Geometry (CSG)
Complex multi-inclusion and perforated geometries are composed algebraically:
- **Union**: $d_{A \cup B}(\mathbf{x}) = \min(d_A(\mathbf{x}), d_B(\mathbf{x}))$ (or $C^1$-smooth polynomial minimum with fillet radius $k_s > 0$)
- **Intersection**: $d_{A \cap B}(\mathbf{x}) = \max(d_A(\mathbf{x}), d_B(\mathbf{x}))$
- **Difference**: $d_{A \setminus B}(\mathbf{x}) = \max(d_A(\mathbf{x}), -d_B(\mathbf{x}))$

---

## 4. Phase Indicator & Effective Thermal Conductivity

The signed distance $d(\mathbf{x})$ is mapped to a phase fraction $\phi(\mathbf{x}) \in [0, 1]$ ($\phi = 1$ inside $\Omega_1$, $\phi = 0$ in $\Omega_2$):

1. **Diffuse Cosine Heaviside (`DiffuseCosine`)** — $C^1$-smooth transition of half-width $\varepsilon = \alpha h$:
   $$\phi(d) = \begin{cases} 1, & d \le -\varepsilon \\ \dfrac{1}{2}\left(1 - \dfrac{d}{\varepsilon} - \dfrac{1}{\pi}\sin\dfrac{\pi d}{\varepsilon}\right), & |d| < \varepsilon \\ 0, & d \ge \varepsilon \end{cases}$$
2. **Diffuse Hyperbolic Tangent (`DiffuseTanh`)** — $C^\infty$-smooth transition:
   $$\phi(d) = \frac{1}{2}\left(1 - \tanh\frac{2d}{\varepsilon}\right).$$
3. **Sharp Gauss-Point (`SharpGaussPoint`)** — $\phi(\mathbf{x}_{gp}) = \mathbf{1}_{d(\mathbf{x}_{gp}) < 0}$ evaluated directly at each mapped physical quadrature point.
4. **Sharp Element-Wise (`SharpElementWise`)** — Piecewise-constant phase assigned per element centroid.

### Conductivity Blending Rules
Given $\phi \in [0, 1]$, two physically motivated effective-medium mixtures are supported:
- **Arithmetic (Voigt / parallel bound)**:
  $$k_{\mathrm{eff}}(\phi) = \phi k_1 + (1 - \phi) k_2$$
- **Harmonic (Reuss / series bound)**:
  $$k_{\mathrm{eff}}(\phi) = \left(\frac{\phi}{k_1} + \frac{1 - \phi}{k_2}\right)^{-1}$$

For high conductivity contrasts ($k_2 / k_1 \gg 1$), harmonic blending more accurately preserves normal heat-flux resistance across cut elements.

---

## 5. Finite Element Discretization & Quadrature

All four 2D Lagrange element families are unified via isoparametric mapping $\mathbf{x}(\xi, \eta) = \sum_{a=1}^{n_e} N_a(\xi, \eta)\mathbf{x}_a$:

| Element | Nodes ($n_e$) | Polynomial Order | Default 2D Quadrature | VTK Cell Type |
| :--- | :---: | :---: | :--- | :---: |
| **Q1** | 4 | Bilinear ($p=1$) | $3 \times 3$ Gauss–Legendre | 9 (`VTK_QUAD`) |
| **Q2** | 9 | Biquadratic ($p=2$) | $4 \times 4$ Gauss–Legendre | 28 (`VTK_BIQUADRATIC_QUAD`) |
| **P1** | 3 | Linear ($p=1$) | 3-pt Dunavant (deg 2) | 5 (`VTK_TRIANGLE`) |
| **P2** | 6 | Quadratic ($p=2$) | 6-pt Dunavant (deg 4) | 22 (`VTK_QUADRATIC_TRIANGLE`) |

Physical shape gradients are transformed via the inverse Jacobian $\mathbf{J} = \partial(x, y)/\partial(\xi, \eta)$:

$$\nabla_{\mathbf{x}} N_a = \mathbf{J}^{-1} \nabla_{\boldsymbol{\xi}} N_a, \qquad K^e_{ij} = \sum_{q=1}^{n_q} k_{\mathrm{eff}}(\mathbf{x}_q)\,(\nabla_{\mathbf{x}} N_i \cdot \nabla_{\mathbf{x}} N_j)\,|\det\mathbf{J}_q|\,w_q.$$

Dirichlet conditions are applied via $O(\text{nnz})$ symmetric column elimination so that $\mathbf{K}$ remains strictly SPD.

---

## 6. Preconditioned Krylov Linear Solvers

Assembled sparse matrices are converted to sorted **Compressed Sparse Row (CSR)** format for cache-friendly sparse matrix-vector products.

1. **Preconditioned Conjugate Gradient (PCG)** — Optimal for SPD systems:
   - **None**: Unpreconditioned CG.
   - **Jacobi**: Diagonal scaling $\mathbf{M} = \mathbf{D}$.
   - **SSOR (Symmetric Successive Over-Relaxation smoother)**:
     $$\mathbf{M}^{-1} = (\mathbf{D} + \omega \mathbf{U})^{-1} \mathbf{D} (\mathbf{D} + \omega \mathbf{L})^{-1}, \qquad \omega \in (0, 2)$$
     Because $\mathbf{K} = \mathbf{D} + \mathbf{L} + \mathbf{U}$ with $\mathbf{U} = \mathbf{L}^T$, $\mathbf{M}^{-1}$ is strictly SPD and requires zero extra matrix storage beyond the CSR arrays (two triangular sweeps per iteration).
2. **Jacobi-Preconditioned BiCGSTAB** — General non-symmetric Krylov fallback with deterministic breakdown recovery.

---

## 7. Extension to 3D Finite Elements & Immersed Geometries

The variational formulation generalizes directly to $\Omega \subset \mathbb{R}^3$:

$$\int_\Omega k(\mathbf{x})\,\nabla v \cdot \nabla T \, d\Omega + \int_{\Gamma_R} h\,v\,T \, d\Gamma = \int_\Omega v\,f \, d\Omega - \int_{\Gamma_N} v\,q_n \, d\Gamma + \int_{\Gamma_R} h\,v\,T_\infty \, d\Gamma.$$

| 3D Element | Nodes ($n_e$) | Reference Domain | Default 3D Quadrature | VTK Cell Type |
| :--- | :---: | :--- | :--- | :---: |
| **H1** | 8 | $[-1,1]^3$ trilinear hex | $2 \times 2 \times 2$ Gauss–Legendre | 12 (`VTK_HEXAHEDRON`) |
| **H2** | 27 | $[-1,1]^3$ triquadratic hex | $3 \times 3 \times 3$ Gauss–Legendre | 29 (`VTK_TRIQUADRATIC_HEXAHEDRON`) |
| **T1** | 4 | Unit simplex (6-tet Kuhn split) | 4-pt Keast positive-weight (deg 2) | 10 (`VTK_TETRA`) |

On boundary faces $\Gamma_N, \Gamma_R$, surface area elements $dS = \|\partial_{\xi}\mathbf{x} \times \partial_{\eta}\mathbf{x}\|_2 \, d\xi\,d\eta$ are integrated over trace-conforming 2D patches (`Q1` for `H1`, `Q2` for `H2`, `P1` for `T1`).

---

## 8. Analytical Verification Benchmarks (2D & 3D)

### 2D Circular Inclusion
For a circular inclusion of radius $R$ centered at $(0, 0)$ with conductivities $k_1$ (inside) and $k_2$ (outside) under a uniform far-field $x$-gradient ($f = 0$), the exact solution is:

$$T_{\text{exact}}(x, y) = \begin{cases} x, & r < R \\ a\,x + \dfrac{b\,x}{r^2}, & r \ge R \end{cases}, \qquad a = \frac{k_1 + k_2}{2k_2}, \qquad b = \frac{R^2(k_2 - k_1)}{2k_2}.$$

### 3D Spherical Inclusion
For a spherical inclusion of radius $R$ centered at $(0, 0, 0)$ in $\mathbb{R}^3$ under a uniform far-field $x$-gradient ($f = 0$), the exact 3D solution is:

$$T_{\text{exact}}(x, y, z) = \begin{cases} x, & r < R \\ a\,x + \dfrac{b\,x}{r^3}, & r \ge R \end{cases}, \qquad a = \frac{k_1 + 2k_2}{3k_2}, \qquad b = \frac{R^3(k_2 - k_1)}{3k_2},$$

satisfying continuity of both temperature $T$ and normal heat flux $k\,\partial T / \partial r$ across the spherical surface $r = R$.
