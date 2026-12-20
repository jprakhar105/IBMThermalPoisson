/**
 * @fileoverview Client-side 2D & 3D Immersed Boundary Finite Element Method
 * (IBM-FEM) solver engine for Poisson Solver GitHub Pages deployment and
 * browser-native fallback execution.
 *
 * Implements the same mathematical formulation as the C++17 library:
 *   - Strong PDE: -div(k(x) grad T) + gamma*phi*(T - T_body) = f(x)
 *   - Exact 2D & 3D Signed Distance Fields (SDF) + CSG combinators
 *   - Unified Lagrange elements: 2D (Q1, Q2, P1, P2) and 3D (H1, H2, T1)
 *   - Diffuse (Cosine, Tanh) & Sharp IBM with Arithmetic / Harmonic blending
 *   - Typed-array Compressed Sparse Row (CSR) matrix with SSOR-PCG & BiCGSTAB
 *   - Continuous Gauss-integrated L2 error norms and client-side VTK/CSV export
 */

(function (global) {
  "use strict";

  const PI = Math.PI;

  /* ==========================================================================
     1. Exact 2D & 3D Signed Distance Fields (SDF) and CSG Combinators
     ========================================================================== */

  /**
   * Computes a C^1-smooth polynomial minimum for blended CSG unions.
   *
   * Scientific Role:
   *   Replaces the sharp crease of min(a, b) with a quadratic fillet of width k
   *   so smooth-union immersed geometries preserve well-behaved SDF gradients.
   *
   * Args:
   *   a: First signed distance value.
   *   b: Second signed distance value.
   *   k: Smoothing bandwidth (k <= 0 falls back to exact min(a, b)).
   *
   * Returns:
   *   Blended signed distance value.
   */
  function smoothMin(a, b, k) {
    if (k <= 0) return Math.min(a, b);
    const h = Math.max(k - Math.abs(a - b), 0) / k;
    return Math.min(a, b) - 0.25 * h * h * k;
  }

  /**
   * Evaluates the exact Euclidean signed distance to a 2D axis-aligned ellipse.
   *
   * Mathematical Background:
   *   Folds (px, py) into the first quadrant and solves the closest-point
   *   orthogonality condition (a^2 - b^2) cos(t) sin(t) - a*px*sin(t) + b*py*cos(t) = 0
   *   by Newton-Raphson iteration, with a closed-form branch along the major axis
   *   inside the evolute so the distance remains exact down to the origin.
   *
   * Args:
   *   px: Local x-coordinate in the ellipse frame.
   *   py: Local y-coordinate in the ellipse frame.
   *   a: Semi-axis length along local x (> 0).
   *   b: Semi-axis length along local y (> 0).
   *
   * Returns:
   *   Signed Euclidean distance (negative inside, positive outside).
   */
  function exactEllipseSDF(px, py, a, b) {
    px = Math.abs(px);
    py = Math.abs(py);
    if (Math.abs(a - b) < 1e-14 * Math.max(a, b)) return Math.hypot(px, py) - a;
    if (a < b) {
      const tmp = a; a = b; b = tmp;
      const tp = px; px = py; py = tp;
    }
    const e2 = a * a - b * b;
    if (py < 1e-14 && px * a < e2) {
      const cosT = (a * px) / e2;
      const sinT = Math.sqrt(Math.max(0, 1 - cosT * cosT));
      return -Math.hypot(px - a * cosT, py - b * sinT);
    }
    let t = Math.atan2(a * py, b * px);
    if (t < 1e-6 && py > 0) t = 1e-6;
    for (let it = 0; it < 16; it++) {
      const ct = Math.cos(t), st = Math.sin(t);
      const f = e2 * ct * st - a * px * st + b * py * ct;
      const df = e2 * (ct * ct - st * st) - a * px * ct - b * py * st;
      if (Math.abs(df) < 1e-15) break;
      const dt = f / df;
      t = Math.max(0, Math.min(0.5 * PI, t - dt));
      if (Math.abs(dt) < 1e-14) break;
    }
    const dist = Math.hypot(px - a * Math.cos(t), py - b * Math.sin(t));
    const normR2 = (px / a) * (px / a) + (py / b) * (py / b);
    return normR2 < 1.0 ? -dist : dist;
  }

  function polygonSDF(verts, x, y) {
    const n = verts.length;
    let minD2 = Infinity;
    let inside = false;
    for (let i = 0, j = n - 1; i < n; j = i++) {
      const ax = verts[j][0], ay = verts[j][1];
      const bx = verts[i][0], by = verts[i][1];
      const ex = bx - ax, ey = by - ay;
      const wx = x - ax, wy = y - ay;
      const l2 = ex * ex + ey * ey;
      const t = l2 > 1e-30 ? Math.max(0, Math.min(1, (wx * ex + wy * ey) / l2)) : 0;
      const px = wx - t * ex, py = wy - t * ey;
      const d2 = px * px + py * py;
      if (d2 < minD2) minD2 = d2;
      if ((ay > y) !== (by > y)) {
        const xi = ax + ((y - ay) * (bx - ax)) / (by - ay);
        if (x < xi) inside = !inside;
      }
    }
    const d = Math.sqrt(minD2);
    return inside ? -d : d;
  }

  function requireFinite(name, val) {
    const n = Number(val);
    if (!Number.isFinite(n)) {
      throw new Error(`${name} must be a finite number (got: ${val}).`);
    }
    return n;
  }

  function requirePositive(name, val) {
    const n = requireFinite(name, val);
    if (n <= 0) {
      throw new Error(`${name} must be strictly positive (got: ${val}).`);
    }
    return n;
  }

  function makePrimitive2D(name, cx, cy, radius, angleDeg) {
    cx = requireFinite("cx", cx);
    cy = requireFinite("cy", cy);
    const r = requirePositive("radius", radius);
    const rad = requireFinite("angle", angleDeg || 0) * PI / 180;
    const ca = Math.cos(rad), sa = Math.sin(rad);

    if (name === "circle") {
      return (x, y) => Math.hypot(x - cx, y - cy) - r;
    }
    if (name === "ellipse") {
      const a = r * 1.25, b = r * 0.70;
      return (x, y) => {
        const dx = x - cx, dy = y - cy;
        return exactEllipseSDF(ca * dx + sa * dy, -sa * dx + ca * dy, a, b);
      };
    }
    if (name === "rectangle") {
      const hx = r * 0.9, hy = r * 0.5;
      return (x, y) => {
        const dx = x - cx, dy = y - cy;
        const lx = ca * dx + sa * dy, ly = -sa * dx + ca * dy;
        const qx = Math.abs(lx) - hx, qy = Math.abs(ly) - hy;
        return Math.hypot(Math.max(qx, 0), Math.max(qy, 0)) + Math.min(Math.max(qx, qy), 0);
      };
    }
    if (name === "rounded_rect") {
      const hx = r * 0.9, hy = r * 0.55, cr = r * 0.24;
      return (x, y) => {
        const dx = x - cx, dy = y - cy;
        const lx = ca * dx + sa * dy, ly = -sa * dx + ca * dy;
        const qx = Math.abs(lx) - (hx - cr), qy = Math.abs(ly) - (hy - cr);
        return Math.hypot(Math.max(qx, 0), Math.max(qy, 0)) + Math.min(Math.max(qx, qy), 0) - cr;
      };
    }
    if (name === "annulus") {
      const rIn = r * 0.52, rOut = r * 1.1;
      return (x, y) => {
        const d = Math.hypot(x - cx, y - cy);
        return Math.max(d - rOut, rIn - d);
      };
    }
    if (name === "hexagon") {
      const verts = [];
      for (let i = 0; i < 6; i++) {
        const th = rad + (2 * PI * i) / 6;
        verts.push([cx + r * 1.05 * Math.cos(th), cy + r * 1.05 * Math.sin(th)]);
      }
      return (x, y) => polygonSDF(verts, x, y);
    }
    if (name === "star") {
      const verts = [];
      for (let i = 0; i < 10; i++) {
        const rr = i % 2 === 0 ? r * 1.18 : r * 0.52;
        const th = rad + 0.5 * PI + (PI * i) / 5;
        verts.push([cx + rr * Math.cos(th), cy + rr * Math.sin(th)]);
      }
      return (x, y) => polygonSDF(verts, x, y);
    }
    // csg_demo: smooth union of two disks minus central slot
    const d1 = makePrimitive2D("circle", -r * 0.55, 0, r * 0.82, 0);
    const d2 = makePrimitive2D("circle", r * 0.55, 0, r * 0.82, 0);
    const slot = (lx, ly) => {
      const qx = Math.abs(lx) - r * 0.225, qy = Math.abs(ly) - r * 0.45;
      return Math.hypot(Math.max(qx, 0), Math.max(qy, 0)) + Math.min(Math.max(qx, qy), 0);
    };
    return (x, y) => {
      const dx = x - cx, dy = y - cy;
      const lx = ca * dx + sa * dy, ly = -sa * dx + ca * dy;
      return Math.max(smoothMin(d1(lx, ly), d2(lx, ly), r * 0.16), -slot(lx, ly));
    };
  }

  function makePrimitive3D(name, cx, cy, cz, radius) {
    cx = requireFinite("cx", cx);
    cy = requireFinite("cy", cy);
    cz = requireFinite("cz", cz);
    const r = requirePositive("radius", radius);
    if (name === "sphere") {
      return (x, y, z) => Math.hypot(x - cx, y - cy, z - cz) - r;
    }
    if (name === "box") {
      const hx = r * 0.95, hy = r * 0.70, hz = r * 0.60;
      return (x, y, z) => {
        const qx = Math.abs(x - cx) - hx, qy = Math.abs(y - cy) - hy, qz = Math.abs(z - cz) - hz;
        return Math.hypot(Math.max(qx, 0), Math.max(qy, 0), Math.max(qz, 0))
             + Math.min(Math.max(qx, qy, qz), 0);
      };
    }
    if (name === "cylinder") {
      const rc = r * 0.85, hh = r * 1.1;
      return (x, y, z) => {
        const dr = Math.hypot(x - cx, y - cy) - rc;
        const dz = Math.abs(z - cz) - hh;
        return Math.hypot(Math.max(dr, 0), Math.max(dz, 0)) + Math.min(Math.max(dr, dz), 0);
      };
    }
    if (name === "ellipsoid") {
      const rx = r * 1.25, ry = r * 0.88, rz = r * 0.70;
      return (x, y, z) => {
        const px = x - cx, py = y - cy, pz = z - cz;
        const k0 = Math.hypot(px / rx, py / ry, pz / rz);
        if (k0 < 1e-14) return -Math.min(rx, ry, rz);
        const k1 = Math.hypot(px / (rx * rx), py / (ry * ry), pz / (rz * rz));
        return (k0 * (k0 - 1)) / k1;
      };
    }
    if (name === "torus") {
      const maj = r * 0.95, minR = r * 0.36;
      return (x, y, z) => Math.hypot(Math.hypot(x - cx, y - cy) - maj, z - cz) - minR;
    }
    if (name === "hollow_sphere") {
      const rIn = r * 0.55, rOut = r * 1.1;
      return (x, y, z) => {
        const d = Math.hypot(x - cx, y - cy, z - cz);
        return Math.max(d - rOut, rIn - d);
      };
    }
    // csg_demo: box(2r, 1.7r, 1.7r) minus vertical cylinder(r*0.52, 2.6r) - matches C++ main.cpp
    const hx = r, hy = r * 0.85, hz = r * 0.85;
    const rc = r * 0.52, hh = r * 1.3;
    return (x, y, z) => {
      const qx = Math.abs(x - cx) - hx, qy = Math.abs(y - cy) - hy, qz = Math.abs(z - cz) - hz;
      const dBox = Math.hypot(Math.max(qx, 0), Math.max(qy, 0), Math.max(qz, 0))
                 + Math.min(Math.max(qx, qy, qz), 0);
      const dr = Math.hypot(x - cx, y - cy) - rc, dz = Math.abs(z - cz) - hh;
      const dCyl = Math.hypot(Math.max(dr, 0), Math.max(dz, 0)) + Math.min(Math.max(dr, dz), 0);
      return Math.max(dBox, -dCyl);
    };
  }

  function buildGeometry(dim, params) {
    if (params.geometry === "custom_csg" && Array.isArray(params.csg_parts) && params.csg_parts.length > 0) {
      const parts = params.csg_parts.map((p, idx) => ({
        op: idx === 0 ? "base" : (p.op || "union"),
        fn: dim === 2
          ? makePrimitive2D(p.shape || "circle", +p.cx || 0, +p.cy || 0, +p.radius || 0.3, +p.angle || 0)
          : makePrimitive3D(p.shape || "sphere", +p.cx || 0, +p.cy || 0, +p.cz || 0, +p.radius || 0.3)
      }));
      const sdf = (x, y, z) => {
        let d = parts[0].fn(x, y, z);
        for (let i = 1; i < parts.length; i++) {
          const dp = parts[i].fn(x, y, z);
          const op = parts[i].op;
          if (op === "union") d = Math.min(d, dp);
          else if (op === "smooth_union") d = smoothMin(d, dp, 0.08);
          else if (op === "diff") d = Math.max(d, -dp);
          else if (op === "intersect") d = Math.max(d, dp);
        }
        return d;
      };
      return { sdf, label: `CustomComposite(${parts.length} parts)` };
    }
    const fn = dim === 2
      ? makePrimitive2D(params.geometry, params.cx, params.cy, params.radius, params.angle)
      : makePrimitive3D(params.geometry, params.cx, params.cy, params.cz, params.radius);
    return { sdf: fn, label: `${params.geometry} (R=${params.radius.toFixed(2)})` };
  }

  /**
   * Maps signed distance d(x) to an Immersed Boundary phase indicator phi in [0, 1].
   *
   * Mathematical Background:
   *   phi = 1 inside the solid (d < 0) and phi = 0 in the surrounding medium (d > 0).
   *   Supports C^1-smooth Peskin cosine regularization over [-eps, +eps],
   *   C^inf hyperbolic tangent regularization, and sharp Heaviside sampling.
   *
   * Args:
   *   d: Signed distance to the immersed boundary.
   *   model: Interface model ("sharp_gauss", "sharp_element", "diffuse_cosine", "diffuse_tanh").
   *   eps: Diffuse transition half-width (alpha * h).
   *
   * Returns:
   *   Phase fraction phi in [0, 1].
   */
  function evalPhase(d, model, eps) {
    if (model === "diffuse_cosine") {
      if (eps <= 0) return d < 0 ? 1 : 0;
      if (d <= -eps) return 1;
      if (d >= eps) return 0;
      const s = d / eps;
      return 0.5 * (1 - s - Math.sin(PI * s) / PI);
    }
    if (model === "diffuse_tanh") {
      if (eps <= 0) return d < 0 ? 1 : 0;
      return 0.5 * (1 - Math.tanh((2 * d) / eps));
    }
    return d < 0 ? 1 : 0;
  }

  /**
   * Evaluates effective thermal conductivity k(phi) from phase fraction phi.
   *
   * Mathematical Background:
   *   Arithmetic blending (Voigt bound: phi*k1 + (1-phi)*k2) models parallel heat
   *   paths, whereas harmonic blending (Reuss bound: (phi/k1 + (1-phi)/k2)^(-1))
   *   models series thermal resistance normal to a high-contrast interface.
   *
   * Args:
   *   phi: Phase indicator in [0, 1].
   *   k1: Solid interior thermal conductivity (> 0).
   *   k2: Surrounding medium thermal conductivity (> 0).
   *   blending: Blending rule ("arithmetic" or "harmonic").
   *
   * Returns:
   *   Effective thermal conductivity k_eff > 0.
   */
  function evalConductivity(phi, k1, k2, blending) {
    const p = Math.max(0, Math.min(1, phi));
    if (blending === "harmonic") return 1.0 / (p / k1 + (1 - p) / k2);
    return p * k1 + (1 - p) * k2;
  }

  /* ==========================================================================
     2. Quadrature Rules & Shape Functions (1D, 2D, 3D)
     ========================================================================== */

  function gauss1D(n) {
    if (n === 1) return [[0, 2]];
    if (n === 2) { const p = 1 / Math.sqrt(3); return [[-p, 1], [p, 1]]; }
    if (n === 3) { const p = Math.sqrt(3 / 5); return [[-p, 5 / 9], [0, 8 / 9], [p, 5 / 9]]; }
    const p1 = Math.sqrt((3 + 2 * Math.sqrt(6 / 5)) / 7);
    const p2 = Math.sqrt((3 - 2 * Math.sqrt(6 / 5)) / 7);
    const w1 = (18 - Math.sqrt(30)) / 36;
    const w2 = (18 + Math.sqrt(30)) / 36;
    return [[-p1, w1], [-p2, w2], [p2, w2], [p1, w1]];
  }

  function shape1D(order, xi) {
    if (order === 1) return { N: [0.5 * (1 - xi), 0.5 * (1 + xi)], dN: [-0.5, 0.5] };
    return {
      N: [0.5 * xi * (xi - 1), 1 - xi * xi, 0.5 * xi * (xi + 1)],
      dN: [xi - 0.5, -2 * xi, xi + 0.5]
    };
  }

  function shape2D(type, xi, eta) {
    if (type === "Q1") {
      return {
        N: [0.25 * (1 - xi) * (1 - eta), 0.25 * (1 + xi) * (1 - eta),
            0.25 * (1 + xi) * (1 + eta), 0.25 * (1 - xi) * (1 + eta)],
        dN: [[-0.25 * (1 - eta), -0.25 * (1 - xi)], [0.25 * (1 - eta), -0.25 * (1 + xi)],
             [0.25 * (1 + eta), 0.25 * (1 + xi)], [-0.25 * (1 + eta), 0.25 * (1 - xi)]]
      };
    }
    if (type === "Q2") {
      const xi2 = xi * xi, eta2 = eta * eta;
      return {
        N: [
          0.25 * (xi2 - xi) * (eta2 - eta), 0.25 * (xi2 + xi) * (eta2 - eta),
          0.25 * (xi2 + xi) * (eta2 + eta), 0.25 * (xi2 - xi) * (eta2 + eta),
          0.5 * (1 - xi2) * (eta2 - eta), 0.5 * (xi2 + xi) * (1 - eta2),
          0.5 * (1 - xi2) * (eta2 + eta), 0.5 * (xi2 - xi) * (1 - eta2),
          (1 - xi2) * (1 - eta2)
        ],
        dN: [
          [0.25 * (2 * xi - 1) * (eta2 - eta), 0.25 * (xi2 - xi) * (2 * eta - 1)],
          [0.25 * (2 * xi + 1) * (eta2 - eta), 0.25 * (xi2 + xi) * (2 * eta - 1)],
          [0.25 * (2 * xi + 1) * (eta2 + eta), 0.25 * (xi2 + xi) * (2 * eta + 1)],
          [0.25 * (2 * xi - 1) * (eta2 + eta), 0.25 * (xi2 - xi) * (2 * eta + 1)],
          [-xi * (eta2 - eta), 0.5 * (1 - xi2) * (2 * eta - 1)],
          [0.5 * (2 * xi + 1) * (1 - eta2), -eta * (xi2 + xi)],
          [-xi * (eta2 + eta), 0.5 * (1 - xi2) * (2 * eta + 1)],
          [0.5 * (2 * xi - 1) * (1 - eta2), -eta * (xi2 - xi)],
          [-2 * xi * (1 - eta2), -2 * eta * (1 - xi2)]
        ]
      };
    }
    if (type === "P1") {
      return {
        N: [1 - xi - eta, xi, eta],
        dN: [[-1, -1], [1, 0], [0, 1]]
      };
    }
    const l0 = 1 - xi - eta, l1 = xi, l2 = eta;
    return {
      N: [l0 * (2 * l0 - 1), l1 * (2 * l1 - 1), l2 * (2 * l2 - 1),
          4 * l0 * l1, 4 * l1 * l2, 4 * l2 * l0],
      dN: [[1 - 4 * l0, 1 - 4 * l0], [4 * l1 - 1, 0], [0, 4 * l2 - 1],
           [4 * (l0 - l1), -4 * l1], [4 * l2, 4 * l1], [-4 * l2, 4 * (l0 - l2)]]
    };
  }

  function quad2D(type) {
    if (type === "Q1" || type === "Q2") {
      const q1 = gauss1D(type === "Q2" ? 4 : 3);
      const out = [];
      for (const qy of q1) for (const qx of q1) out.push([qx[0], qy[0], qx[1] * qy[1]]);
      return out;
    }
    if (type === "P1") {
      return [[1 / 6, 1 / 6, 1 / 6], [2 / 3, 1 / 6, 1 / 6], [1 / 6, 2 / 3, 1 / 6]];
    }
    const a1 = 0.445948490915965, b1 = 0.108103018168070, w1 = 0.111690794839005;
    const a2 = 0.091576213509771, b2 = 0.816847572980459, w2 = 0.054975871827661;
    return [[a1, a1, w1], [b1, a1, w1], [a1, b1, w1], [a2, a2, w2], [b2, a2, w2], [a2, b2, w2]];
  }

  const HEX27_OFF = [
    [-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
    [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1],
    [0, -1, -1], [1, 0, -1], [0, 1, -1], [-1, 0, -1],
    [0, -1, 1], [1, 0, 1], [0, 1, 1], [-1, 0, 1],
    [-1, -1, 0], [1, -1, 0], [1, 1, 0], [-1, 1, 0],
    [-1, 0, 0], [1, 0, 0], [0, -1, 0], [0, 1, 0], [0, 0, -1], [0, 0, 1],
    [0, 0, 0]
  ];

  function lagQ1D(s, t) {
    if (s === -1) return [0.5 * t * (t - 1), t - 0.5];
    if (s === 0) return [1 - t * t, -2 * t];
    return [0.5 * t * (t + 1), t + 0.5];
  }

  function shape3D(type, xi, eta, zeta) {
    if (type === "T1") {
      return {
        N: [1 - xi - eta - zeta, xi, eta, zeta],
        dN: [[-1, -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
      };
    }
    if (type === "H1") {
      const N = new Array(8), dN = new Array(8);
      for (let a = 0; a < 8; a++) {
        const [sx, sy, sz] = HEX27_OFF[a];
        const lx = 1 + sx * xi, ly = 1 + sy * eta, lz = 1 + sz * zeta;
        N[a] = 0.125 * lx * ly * lz;
        dN[a] = [0.125 * sx * ly * lz, 0.125 * lx * sy * lz, 0.125 * lx * ly * sz];
      }
      return { N, dN };
    }
    const N = new Array(27), dN = new Array(27);
    for (let a = 0; a < 27; a++) {
      const [sx, sy, sz] = HEX27_OFF[a];
      const [lx, dlx] = lagQ1D(sx, xi);
      const [ly, dly] = lagQ1D(sy, eta);
      const [lz, dlz] = lagQ1D(sz, zeta);
      N[a] = lx * ly * lz;
      dN[a] = [dlx * ly * lz, lx * dly * lz, lx * ly * dlz];
    }
    return { N, dN };
  }

  function quad3D(type) {
    if (type === "T1") {
      const a = (5 + 3 * Math.sqrt(5)) / 20, b = (5 - Math.sqrt(5)) / 20, w = 1 / 24;
      return [[b, b, b, w], [a, b, b, w], [b, a, b, w], [b, b, a, w]];
    }
    const q1 = gauss1D(type === "H2" ? 3 : 2);
    const out = [];
    for (const qz of q1)
      for (const qy of q1)
        for (const qx of q1)
          out.push([qx[0], qy[0], qz[0], qx[1] * qy[1] * qz[1]]);
    return out;
  }

  /* ==========================================================================
     3. Sparse CSR Matrix + SSOR-PCG / Jacobi-BiCGSTAB Linear Solvers
     ========================================================================== */

  function buildCSRFromMaps(n, rowMaps, dropTol) {
    let nnz = 0;
    for (let i = 0; i < n; i++) nnz += rowMaps[i].size;
    const rowPtr = new Int32Array(n + 1);
    const colIdx = new Int32Array(nnz);
    const values = new Float64Array(nnz);
    const invDiag = new Float64Array(n);
    let pos = 0;
    for (let i = 0; i < n; i++) {
      rowPtr[i] = pos;
      const entries = [];
      for (const [col, val] of rowMaps[i]) {
        if (col === i || Math.abs(val) > dropTol) entries.push([col, val]);
      }
      entries.sort((a, b) => a[0] - b[0]);
      for (let k = 0; k < entries.length; k++) {
        colIdx[pos] = entries[k][0];
        values[pos] = entries[k][1];
        if (entries[k][0] === i) {
          invDiag[i] = Math.abs(entries[k][1]) > 1e-30 ? 1.0 / entries[k][1] : 1.0;
        }
        pos++;
      }
    }
    rowPtr[n] = pos;
    return { n, nnz: pos, rowPtr, colIdx: colIdx.subarray(0, pos), values: values.subarray(0, pos), invDiag };
  }

  function spmv(A, x, y) {
    const { n, rowPtr, colIdx, values } = A;
    for (let i = 0; i < n; i++) {
      let s = 0;
      const a = rowPtr[i], b = rowPtr[i + 1];
      for (let k = a; k < b; k++) s += values[k] * x[colIdx[k]];
      y[i] = s;
    }
  }

  function dot(a, b) {
    let s = 0;
    for (let i = 0; i < a.length; i++) s += a[i] * b[i];
    return s;
  }

  /**
   * Applies z = M^(-1) r using None, Jacobi diagonal scaling, or matrix-free SSOR.
   *
   * Mathematical Background:
   *   For an SPD matrix A = D + L + U (U = L^T), the SSOR preconditioner
   *   M^(-1) = (D + omega*U)^(-1) D (D + omega*L)^(-1) is SPD for 0 < omega < 2
   *   and runs in one forward lower sweep followed by one backward upper sweep
   *   directly over sorted CSR rows with zero extra matrix storage.
   *
   * Args:
   *   A: Sorted CSR sparse matrix object.
   *   type: Preconditioner type ("none", "jacobi", or "ssor").
   *   omega: SSOR relaxation parameter in (0, 2).
   *   r: Residual vector Float64Array.
   *   z: Output preconditioned vector Float64Array.
   *   work: Scratch Float64Array for the SSOR forward sweep.
   */
  function applyPrecond(A, type, omega, r, z, work) {
    const { n, rowPtr, colIdx, values, invDiag } = A;
    if (type === "none") { z.set(r); return; }
    if (type === "jacobi") {
      for (let i = 0; i < n; i++) z[i] = invDiag[i] * r[i];
      return;
    }
    // Matrix-free SSOR smoother: forward sweep then backward sweep
    for (let i = 0; i < n; i++) {
      let s = r[i];
      const a = rowPtr[i], b = rowPtr[i + 1];
      for (let k = a; k < b; k++) {
        const j = colIdx[k];
        if (j >= i) break;
        s -= omega * values[k] * work[j];
      }
      work[i] = s * invDiag[i];
    }
    for (let i = n - 1; i >= 0; i--) {
      let s = 0;
      const a = rowPtr[i], b = rowPtr[i + 1];
      for (let k = b - 1; k >= a; k--) {
        const j = colIdx[k];
        if (j <= i) break;
        s += values[k] * z[j];
      }
      z[i] = work[i] - omega * s * invDiag[i];
    }
  }

  /**
   * Solves the sparse linear system A * x = b via PCG or Jacobi-BiCGSTAB.
   *
   * Args:
   *   A: Sorted CSR sparse stiffness matrix.
   *   b: Right-hand-side load vector Float64Array.
   *   x: Initial guess (in) and converged temperature vector (out).
   *   solverType: Krylov method ("cg" or "bicgstab").
   *   precondType: Preconditioner for PCG ("none", "jacobi", or "ssor").
   *   tol: Relative L2 residual stopping tolerance ||b - A x|| / ||b||.
   *   maxIter: Maximum number of Krylov iterations.
   *
   * Returns:
   *   Convergence statistics object {converged, iterations, relative_residual, solve_time_ms}.
   */
  function solveLinear(A, b, x, solverType, precondType, tol, maxIter) {
    const t0 = performance.now();
    const n = A.n;
    const normB = Math.max(Math.sqrt(dot(b, b)), 1e-16);
    const omega = 1.2;

    if (solverType === "bicgstab") {
      const r = new Float64Array(n), r0 = new Float64Array(n), p = new Float64Array(n);
      const v = new Float64Array(n), s = new Float64Array(n), t = new Float64Array(n);
      const y = new Float64Array(n), z = new Float64Array(n);
      spmv(A, x, v);
      for (let i = 0; i < n; i++) r[i] = b[i] - v[i];
      r0.set(r); v.fill(0);
      let rel = Math.sqrt(dot(r, r)) / normB;
      let rhoOld = 1, alpha = 1, w = 1, it = 0, conv = rel < tol;
      for (it = 1; !conv && it <= maxIter; it++) {
        const rho = dot(r0, r);
        if (Math.abs(rho) < 1e-30) break;
        const beta = (rho / rhoOld) * (alpha / w);
        for (let i = 0; i < n; i++) p[i] = r[i] + beta * (p[i] - w * v[i]);
        for (let i = 0; i < n; i++) y[i] = A.invDiag[i] * p[i];
        spmv(A, y, v);
        const r0v = dot(r0, v);
        if (Math.abs(r0v) < 1e-30) break;
        alpha = rho / r0v;
        for (let i = 0; i < n; i++) s[i] = r[i] - alpha * v[i];
        if (Math.sqrt(dot(s, s)) / normB < tol) {
          for (let i = 0; i < n; i++) x[i] += alpha * y[i];
          rel = Math.sqrt(dot(s, s)) / normB; conv = true; break;
        }
        for (let i = 0; i < n; i++) z[i] = A.invDiag[i] * s[i];
        spmv(A, z, t);
        const tt = dot(t, t);
        if (tt < 1e-30) break;
        w = dot(t, s) / tt;
        for (let i = 0; i < n; i++) {
          x[i] += alpha * y[i] + w * z[i];
          r[i] = s[i] - w * t[i];
        }
        rel = Math.sqrt(dot(r, r)) / normB;
        if (rel < tol) { conv = true; break; }
        rhoOld = rho;
      }
      return { converged: conv, iterations: it, relative_residual: rel, solve_time_ms: performance.now() - t0 };
    }

    // Preconditioned Conjugate Gradient (PCG)
    const r = new Float64Array(n), z = new Float64Array(n), p = new Float64Array(n);
    const Ap = new Float64Array(n), work = new Float64Array(n);
    spmv(A, x, Ap);
    for (let i = 0; i < n; i++) r[i] = b[i] - Ap[i];
    let rel = Math.sqrt(dot(r, r)) / normB;
    if (rel < tol) {
      return { converged: true, iterations: 0, relative_residual: rel, solve_time_ms: performance.now() - t0 };
    }
    applyPrecond(A, precondType, omega, r, z, work);
    p.set(z);
    let rzOld = dot(r, z);
    let conv = false, iter = 0;

    for (iter = 1; iter <= maxIter; iter++) {
      spmv(A, p, Ap);
      const pAp = dot(p, Ap);
      if (Math.abs(pAp) < 1e-30) break;
      const alpha = rzOld / pAp;
      for (let i = 0; i < n; i++) {
        x[i] += alpha * p[i];
        r[i] -= alpha * Ap[i];
      }
      rel = Math.sqrt(dot(r, r)) / normB;
      if (rel < tol) { conv = true; break; }
      applyPrecond(A, precondType, omega, r, z, work);
      const rzNew = dot(r, z);
      const beta = rzNew / rzOld;
      for (let i = 0; i < n; i++) p[i] = z[i] + beta * p[i];
      rzOld = rzNew;
    }
    return { converged: conv, iterations: iter, relative_residual: rel, solve_time_ms: performance.now() - t0 };
  }

  /* ==========================================================================
     4. Complete 2D & 3D IBM-FEM Solvers + VTK/CSV Exporters
     ========================================================================== */

  /**
   * Assembles and solves a 2D Immersed Boundary Thermal Poisson problem.
   *
   * Mathematical Background:
   *   Discretizes -div(k(x) grad T) + gamma*phi*(T - T_body) = f(x) on [-1, 1]^2
   *   using straight-sided Lagrange elements (Q1, Q2, P1, P2), row-sum lumped
   *   penalty on linear elements (consistent on quadratic), natural Neumann and
   *   Robin edge integrals, and O(nnz) symmetric Dirichlet elimination.
   *
   * Args:
   *   params: Simulation parameter dictionary matching the local REST API schema.
   *
   * Returns:
   *   Object containing summary metrics, nodal fields, and mesh export data.
   */
  function solve2D(params) {
    const tAsm0 = performance.now();
    const elemType = params.element || "Q1";
    const order = (elemType === "Q2" || elemType === "P2") ? 2 : 1;
    const lumpPenalty = (order === 1);
    const rawNx = params.nx !== undefined ? requirePositive("nx", params.nx) : 40;
    const reqNx = Math.round(rawNx);
    const minNx = 4, maxNx = 160;
    const nx = Math.max(minNx, Math.min(reqNx, maxNx));
    const warnings = [];
    const gridCapped = (nx !== reqNx);
    if (gridCapped) {
      warnings.push(
        `Grid resolution adjusted from ${reqNx} to ${nx} (2D allowed range: ${minNx} to ${maxNx}).`
      );
    }
    const ny = nx;
    const nnx = order * nx + 1, nny = order * ny + 1;
    const nNodes = nnx * nny;
    const h = 2.0 / nx;
    const epsFactor = params.eps_factor !== undefined
      ? requirePositive("eps_factor", params.eps_factor)
      : 2.0;
    const eps = epsFactor * h;
    const k1 = requirePositive("k1", params.k1 !== undefined ? params.k1 : 1.0);
    const k2 = requirePositive("k2", params.k2 !== undefined ? params.k2 : 10.0);
    const tBody = requireFinite("t_body", params.t_body !== undefined ? params.t_body : 100.0);
    const tFluid = requireFinite("t_fluid", params.t_fluid !== undefined ? params.t_fluid : 20.0);
    const srcVal = requireFinite("source", params.source !== undefined ? params.source : 0.0);
    const tol = params.tol !== undefined ? requirePositive("tol", params.tol) : 1e-12;
    const maxIter = params.max_iters !== undefined
      ? Math.round(requirePositive("max_iters", params.max_iters))
      : 20000;

    const xs = new Array(nnx), ys = new Array(nny);
    for (let i = 0; i < nnx; i++) xs[i] = -1 + (2 * i) / (nnx - 1);
    for (let j = 0; j < nny; j++) ys[j] = -1 + (2 * j) / (nny - 1);

    const coordsX = new Float64Array(nNodes), coordsY = new Float64Array(nNodes);
    for (let j = 0; j < nny; j++)
      for (let i = 0; i < nnx; i++) {
        const id = j * nnx + i;
        coordsX[id] = xs[i]; coordsY[id] = ys[j];
      }

    // Build element connectivity
    const elements = [];
    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        if (elemType === "Q1") {
          elements.push([j * nnx + i, j * nnx + i + 1, (j + 1) * nnx + i + 1, (j + 1) * nnx + i]);
        } else if (elemType === "Q2") {
          const n0 = (2 * j) * nnx + 2 * i, n1 = n0 + 2, n2 = (2 * j + 2) * nnx + 2 * i + 2, n3 = n2 - 2;
          const n4 = n0 + 1, n5 = (2 * j + 1) * nnx + 2 * i + 2, n6 = n3 + 1, n7 = n5 - 2, n8 = n7 + 1;
          elements.push([n0, n1, n2, n3, n4, n5, n6, n7, n8]);
        } else if (elemType === "P1") {
          const n0 = j * nnx + i, n1 = n0 + 1, n2 = (j + 1) * nnx + i + 1, n3 = n2 - 1;
          elements.push([n0, n1, n2], [n0, n2, n3]);
        } else {
          const n0 = (2 * j) * nnx + 2 * i, n1 = n0 + 2, n2 = (2 * j + 2) * nnx + 2 * i + 2, n3 = n2 - 2;
          const n4 = n0 + 1, n5 = (2 * j + 1) * nnx + 2 * i + 2, n6 = n3 + 1, n7 = n5 - 2, n8 = n7 + 1;
          elements.push([n0, n1, n2, n4, n5, n8], [n0, n2, n3, n8, n6, n7]);
        }
      }
    }

    const { sdf, label } = buildGeometry(2, params);
    const iface = params.interface || "sharp_gauss", blend = params.blending || "arithmetic";
    const nodeSdf = new Float64Array(nNodes), nodePhi = new Float64Array(nNodes), nodeK = new Float64Array(nNodes);
    for (let i = 0; i < nNodes; i++) {
      const d = sdf(coordsX[i], coordsY[i]);
      const phi = evalPhase(d, iface, eps);
      nodeSdf[i] = d; nodePhi[i] = phi; nodeK[i] = evalConductivity(phi, k1, k2, blend);
    }

    const quad = quad2D(elemType);
    const qShapes = quad.map(q => shape2D(elemType, q[0], q[1]));
    const rowMaps = Array.from({ length: nNodes }, () => new Map());
    const F = new Float64Array(nNodes);
    const nEn = elements[0].length;
    const dNdx = new Float64Array(nEn), dNdy = new Float64Array(nEn);
    const Ke = new Float64Array(nEn * nEn);
    const Fe = new Float64Array(nEn);
    const enforceBody = (params.bc === "heated_body") ||
                        (params.bc === "custom" && Boolean(params.pin_body));

    for (let e = 0; e < elements.length; e++) {
      const conn = elements[e];
      Ke.fill(0);
      Fe.fill(0);
      let kElem = k2, phiElem = 0;
      if (iface === "sharp_element") {
        let cx = 0, cy = 0;
        for (let a = 0; a < nEn; a++) { cx += coordsX[conn[a]]; cy += coordsY[conn[a]]; }
        phiElem = sdf(cx / nEn, cy / nEn) < 0 ? 1 : 0;
        kElem = evalConductivity(phiElem, k1, k2, blend);
      }

      for (let q = 0; q < quad.length; q++) {
        const sh = qShapes[q];
        let J00 = 0, J01 = 0, J10 = 0, J11 = 0, xgp = 0, ygp = 0, phiGp = 0;
        for (let a = 0; a < nEn; a++) {
          const nid = conn[a], Na = sh.N[a];
          J00 += sh.dN[a][0] * coordsX[nid]; J01 += sh.dN[a][0] * coordsY[nid];
          J10 += sh.dN[a][1] * coordsX[nid]; J11 += sh.dN[a][1] * coordsY[nid];
          xgp += Na * coordsX[nid]; ygp += Na * coordsY[nid];
          phiGp += Na * nodePhi[nid];
        }
        const detJ = J00 * J11 - J01 * J10, invD = 1 / detJ;
        const iJ00 = J11 * invD, iJ01 = -J01 * invD, iJ10 = -J10 * invD, iJ11 = J00 * invD;
        for (let a = 0; a < nEn; a++) {
          dNdx[a] = iJ00 * sh.dN[a][0] + iJ01 * sh.dN[a][1];
          dNdy[a] = iJ10 * sh.dN[a][0] + iJ11 * sh.dN[a][1];
        }

        let kGp = k2;
        if (iface === "sharp_element") { kGp = kElem; phiGp = phiElem; }
        else if (iface === "sharp_gauss") { phiGp = sdf(xgp, ygp) < 0 ? 1 : 0; kGp = evalConductivity(phiGp, k1, k2, blend); }
        else { phiGp = Math.max(0, Math.min(1, phiGp)); kGp = evalConductivity(phiGp, k1, k2, blend); }

        const wDetJ = quad[q][2] * detJ;
        const pen = (enforceBody && phiGp > 1e-6) ? (1e4 * Math.max(k1, k2) / (h * h)) * phiGp : 0;
        const kw = kGp * wDetJ;
        const pw = pen * wDetJ;
        const fw = (srcVal + pen * tBody) * wDetJ;

        for (let i = 0; i < nEn; i++) {
          const Ni = sh.N[i], gxi = dNdx[i], gyi = dNdy[i], rowOff = i * nEn;
          Fe[i] += Ni * fw;
          if (lumpPenalty && pw > 0) {
            Ke[rowOff + i] += pw * Ni;
          }
          for (let j = i; j < nEn; j++) {
            let val = kw * (gxi * dNdx[j] + gyi * dNdy[j]);
            if (!lumpPenalty) {
              val += pw * Ni * sh.N[j];
            }
            Ke[rowOff + j] += val;
            if (j !== i) Ke[j * nEn + i] += val;
          }
        }
      }

      for (let i = 0; i < nEn; i++) {
        const gi = conn[i], row = rowMaps[gi], rowOff = i * nEn;
        F[gi] += Fe[i];
        for (let j = 0; j < nEn; j++) {
          const gj = conn[j];
          row.set(gj, (row.get(gj) || 0) + Ke[rowOff + j]);
        }
      }
    }

    // Normalize per-wall custom BCs if requested (validated for coercivity)
    let customWalls2D = null;
    if (params.bc === "custom") {
      const raw = params.wall_bcs || {};
      customWalls2D = {};
      let wellPosed = enforceBody;
      for (const w of ["south", "east", "north", "west"]) {
        const entry = raw[w] || { type: "insulated", value: 0, h: 5 };
        const type = String(entry.type || "insulated");
        if (!["dirichlet", "neumann", "insulated", "robin"].includes(type)) {
          throw new Error(`Unsupported 2D wall BC type for ${w}: ${type}`);
        }
        const value = type === "insulated" ? 0 : requireFinite(`${w} value`, entry.value !== undefined ? entry.value : 0);
        const hVal = type === "robin" ? requirePositive(`${w} h`, entry.h !== undefined ? entry.h : 5) : 5;
        if (type === "dirichlet" || type === "robin") wellPosed = true;
        customWalls2D[w] = { type, value, h: hVal };
      }
      if (!wellPosed) {
        throw new Error(
          "Custom wall BCs require at least one Dirichlet or Robin wall (or pinned object temperature) for a unique solution."
        );
      }
    }

    // Natural boundary conditions (Neumann flux & Robin convective) along 2D edges
    const integrateEdge2D = (edgeName, bcCfg) => {
      if (bcCfg.type === "dirichlet" || bcCfg.type === "insulated") return;
      const q1 = gauss1D(order === 2 ? 3 : 2);
      const count = (edgeName === "south" || edgeName === "north") ? nx : ny;
      for (let k = 0; k < count; k++) {
        let seg;
        if (edgeName === "south") {
          seg = order === 1 ? [k, k + 1] : [2 * k, 2 * k + 1, 2 * k + 2];
        } else if (edgeName === "east") {
          const col = nnx - 1;
          seg = order === 1
            ? [k * nnx + col, (k + 1) * nnx + col]
            : [(2 * k) * nnx + col, (2 * k + 1) * nnx + col, (2 * k + 2) * nnx + col];
        } else if (edgeName === "north") {
          const base = (nny - 1) * nnx;
          seg = order === 1
            ? [base + (nx - k), base + (nx - k - 1)]
            : [base + (2 * nx - 2 * k), base + (2 * nx - 2 * k - 1), base + (2 * nx - 2 * k - 2)];
        } else {
          seg = order === 1
            ? [(ny - k) * nnx, (ny - k - 1) * nnx]
            : [(2 * ny - 2 * k) * nnx, (2 * ny - 2 * k - 1) * nnx, (2 * ny - 2 * k - 2) * nnx];
        }
        for (const [xi, w] of q1) {
          const s1 = shape1D(order, xi);
          let dxdxi = 0, dydxi = 0;
          for (let a = 0; a < seg.length; a++) {
            dxdxi += s1.dN[a] * coordsX[seg[a]];
            dydxi += s1.dN[a] * coordsY[seg[a]];
          }
          const ds = Math.hypot(dxdxi, dydxi) * w;
          if (bcCfg.type === "neumann") {
            for (let a = 0; a < seg.length; a++) {
              F[seg[a]] -= s1.N[a] * bcCfg.value * ds;
            }
          } else if (bcCfg.type === "robin") {
            for (let a = 0; a < seg.length; a++) {
              F[seg[a]] += bcCfg.h * s1.N[a] * bcCfg.value * ds;
              const row = rowMaps[seg[a]];
              for (let b = 0; b < seg.length; b++) {
                row.set(seg[b], (row.get(seg[b]) || 0) + bcCfg.h * s1.N[a] * s1.N[b] * ds);
              }
            }
          }
        }
      }
    };

    if (params.bc === "convective") {
      integrateEdge2D("east", { type: "robin", value: tFluid, h: 5.0 });
    } else if (customWalls2D) {
      for (const w of ["south", "east", "north", "west"]) {
        integrateEdge2D(w, customWalls2D[w]);
      }
    }

    // Exact circular analytical solution for benchmark
    const aEx = (k1 + k2) / (2 * k2), bEx = (params.radius * params.radius * (k2 - k1)) / (2 * k2);
    const exactFn = (x, y) => {
      const dx = x - params.cx, dy = y - params.cy, rr = Math.hypot(dx, dy);
      return rr < params.radius ? dx : aEx * dx + (bEx * dx) / (rr * rr);
    };
    const hasExact = (params.bc === "benchmark" && params.geometry === "circle" && Math.abs(srcVal) < 1e-15);

    // Dirichlet symmetric elimination (order matches C++: South, East, North, West)
    const isDir = new Uint8Array(nNodes), dirVal = new Float64Array(nNodes);
    if (customWalls2D) {
      const setEdgeDir = (edgeName, val) => {
        if (edgeName === "south") {
          for (let i = 0; i < nnx; i++) { isDir[i] = 1; dirVal[i] = val; }
        } else if (edgeName === "east") {
          for (let j = 0; j < nny; j++) { const id = j * nnx + (nnx - 1); isDir[id] = 1; dirVal[id] = val; }
        } else if (edgeName === "north") {
          const base = (nny - 1) * nnx;
          for (let i = 0; i < nnx; i++) { isDir[base + i] = 1; dirVal[base + i] = val; }
        } else {
          for (let j = 0; j < nny; j++) { const id = j * nnx; isDir[id] = 1; dirVal[id] = val; }
        }
      };
      for (const w of ["south", "east", "north", "west"]) {
        if (customWalls2D[w].type === "dirichlet") setEdgeDir(w, customWalls2D[w].value);
      }
    } else {
      for (let j = 0; j < nny; j++) {
        for (let i = 0; i < nnx; i++) {
          const id = j * nnx + i;
          const onW = i === 0, onE = i === nnx - 1, onS = j === 0, onN = j === nny - 1;
          if (!(onW || onE || onS || onN)) continue;
          if (params.bc === "benchmark") {
            isDir[id] = 1; dirVal[id] = exactFn(coordsX[id], coordsY[id]);
          } else if (params.bc === "heated_body") {
            isDir[id] = 1; dirVal[id] = tFluid;
          } else if (params.bc === "heated_plate") {
            if (onW) { isDir[id] = 1; dirVal[id] = tBody; }
            else if (onE) { isDir[id] = 1; dirVal[id] = tFluid; }
          } else if (params.bc === "convective") {
            if (onW) { isDir[id] = 1; dirVal[id] = tBody; }
          }
        }
      }
    }

    for (let i = 0; i < nNodes; i++) {
      if (isDir[i]) continue;
      for (const [col, val] of rowMaps[i]) {
        if (isDir[col]) {
          F[i] -= val * dirVal[col];
          rowMaps[i].delete(col);
        }
      }
    }
    const T = new Float64Array(nNodes);
    for (let i = 0; i < nNodes; i++) {
      if (!isDir[i]) continue;
      rowMaps[i].clear();
      rowMaps[i].set(i, 1.0);
      F[i] = dirVal[i];
      T[i] = dirVal[i];
    }

    const K = buildCSRFromMaps(nNodes, rowMaps, 1e-16);
    const asmMs = performance.now() - tAsm0;
    const stats = solveLinear(K, F, T, params.solver || "cg", params.precond || "ssor", tol, maxIter);
    if (!stats.converged) {
      warnings.push(
        `Linear solver did not converge in ${stats.iterations} iterations (relative residual = ${stats.relative_residual.toExponential(2)}).`
      );
    }

    let exactArr = null, absErrArr = null, relL2 = null, maxErr = null;
    if (hasExact) {
      exactArr = new Float64Array(nNodes);
      absErrArr = new Float64Array(nNodes);
      maxErr = 0;
      for (let i = 0; i < nNodes; i++) {
        exactArr[i] = exactFn(coordsX[i], coordsY[i]);
        absErrArr[i] = Math.abs(T[i] - exactArr[i]);
        if (absErrArr[i] > maxErr) maxErr = absErrArr[i];
      }
      let l2N = 0, l2D = 0;
      for (let e = 0; e < elements.length; e++) {
        const conn = elements[e];
        for (let q = 0; q < quad.length; q++) {
          const sh = qShapes[q];
          let J00 = 0, J01 = 0, J10 = 0, J11 = 0, xgp = 0, ygp = 0, tgp = 0;
          for (let a = 0; a < nEn; a++) {
            const nid = conn[a], Na = sh.N[a];
            J00 += sh.dN[a][0] * coordsX[nid]; J01 += sh.dN[a][0] * coordsY[nid];
            J10 += sh.dN[a][1] * coordsX[nid]; J11 += sh.dN[a][1] * coordsY[nid];
            xgp += Na * coordsX[nid]; ygp += Na * coordsY[nid]; tgp += Na * T[nid];
          }
          const wDetJ = quad[q][2] * (J00 * J11 - J01 * J10);
          const tex = exactFn(xgp, ygp), diff = tgp - tex;
          l2N += diff * diff * wDetJ; l2D += tex * tex * wDetJ;
        }
      }
      relL2 = l2D > 1e-30 ? Math.sqrt(l2N / l2D) : Math.sqrt(l2N);
    }

    const fields = {
      x: xs, y: ys,
      T_FEM: Array.from(T), SDF: Array.from(nodeSdf),
      Phase: Array.from(nodePhi), Conductivity: Array.from(nodeK),
      has_exact: hasExact
    };
    if (hasExact) {
      fields.T_Exact = Array.from(exactArr);
      fields.AbsError = Array.from(absErrArr);
    }

    return {
      summary: {
        dim: 2, geometry: label, element: elemType,
        nodes_x: nnx, nodes_y: nny, nodes_z: 1,
        num_elements: elements.length, num_dofs: nNodes, matrix_nnz: K.nnz,
        assembly_time_ms: asmMs, solve_time_ms: stats.solve_time_ms,
        iterations: stats.iterations, converged: stats.converged,
        relative_residual: stats.relative_residual,
        relative_l2_error: relL2, max_abs_error: maxErr,
        requested_nx: reqNx, used_nx: nx, grid_capped: gridCapped,
        warnings
      },
      fields,
      meshExport: { dim: 2, elemType, coordsX, coordsY, elements }
    };
  }

  /**
   * Assembles and solves a 3D Immersed Boundary Thermal Poisson problem.
   *
   * Mathematical Background:
   *   Discretizes -div(k(x) grad T) + gamma*phi*(T - T_body) = f(x) on [-1, 1]^3
   *   using trilinear H1, triquadratic H2, or 6-tet Kuhn T1 elements, matching
   *   2D boundary face patches (Q1, Q2, P1) for Neumann/Robin conditions, and
   *   symmetric Dirichlet elimination.
   *
   * Args:
   *   params: Simulation parameter dictionary matching the local REST API schema.
   *
   * Returns:
   *   Object containing summary metrics, nodal fields, and mesh export data.
   */
  function solve3D(params) {
    const tAsm0 = performance.now();
    const elemType = params.element || "H1";
    const order = elemType === "H2" ? 2 : 1;
    const lumpPenalty = (order === 1);
    const rawNx = params.nx !== undefined ? requirePositive("nx", params.nx) : 12;
    const reqNx = Math.round(rawNx);
    const minNx = 4;
    const maxNx = elemType === "H2" ? 16 : 36;
    const nx = Math.max(minNx, Math.min(reqNx, maxNx));
    const warnings = [];
    const gridCapped = (nx !== reqNx);
    if (gridCapped) {
      warnings.push(
        `Grid resolution adjusted from ${reqNx} to ${nx} (3D ${elemType} allowed range: ${minNx} to ${maxNx}).`
      );
    }
    const ny = nx, nz = nx;
    const nnx = order * nx + 1, nny = order * ny + 1, nnz = order * nz + 1;
    const nNodes = nnx * nny * nnz;
    const h = 2.0 / nx;
    const epsFactor = params.eps_factor !== undefined
      ? requirePositive("eps_factor", params.eps_factor)
      : 1.5;
    const eps = epsFactor * h;
    const k1 = requirePositive("k1", params.k1 !== undefined ? params.k1 : 1.0);
    const k2 = requirePositive("k2", params.k2 !== undefined ? params.k2 : 10.0);
    const tBody = requireFinite("t_body", params.t_body !== undefined ? params.t_body : 100.0);
    const tFluid = requireFinite("t_fluid", params.t_fluid !== undefined ? params.t_fluid : 20.0);
    const srcVal = requireFinite("source", params.source !== undefined ? params.source : 0.0);
    const tol = params.tol !== undefined ? requirePositive("tol", params.tol) : 1e-12;
    const maxIter = params.max_iters !== undefined
      ? Math.round(requirePositive("max_iters", params.max_iters))
      : 20000;

    const xs = new Array(nnx), ys = new Array(nny), zs = new Array(nnz);
    for (let i = 0; i < nnx; i++) xs[i] = -1 + (2 * i) / (nnx - 1);
    for (let j = 0; j < nny; j++) ys[j] = -1 + (2 * j) / (nny - 1);
    for (let k = 0; k < nnz; k++) zs[k] = -1 + (2 * k) / (nnz - 1);

    const nodeId = (i, j, k) => (k * nny + j) * nnx + i;
    const coordsX = new Float64Array(nNodes), coordsY = new Float64Array(nNodes), coordsZ = new Float64Array(nNodes);
    for (let k = 0; k < nnz; k++)
      for (let j = 0; j < nny; j++)
        for (let i = 0; i < nnx; i++) {
          const id = nodeId(i, j, k);
          coordsX[id] = xs[i]; coordsY[id] = ys[j]; coordsZ[id] = zs[k];
        }

    const elements = [];
    for (let k = 0; k < nz; k++) {
      for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
          if (elemType === "H1") {
            elements.push([
              nodeId(i, j, k), nodeId(i + 1, j, k), nodeId(i + 1, j + 1, k), nodeId(i, j + 1, k),
              nodeId(i, j, k + 1), nodeId(i + 1, j, k + 1), nodeId(i + 1, j + 1, k + 1), nodeId(i, j + 1, k + 1)
            ]);
          } else if (elemType === "H2") {
            const conn = new Array(27);
            const cx = 2 * i + 1, cy = 2 * j + 1, cz = 2 * k + 1;
            for (let a = 0; a < 27; a++) {
              conn[a] = nodeId(cx + HEX27_OFF[a][0], cy + HEX27_OFF[a][1], cz + HEX27_OFF[a][2]);
            }
            elements.push(conn);
          } else {
            const c000 = nodeId(i, j, k), c100 = nodeId(i + 1, j, k), c110 = nodeId(i + 1, j + 1, k), c010 = nodeId(i, j + 1, k);
            const c001 = nodeId(i, j, k + 1), c101 = nodeId(i + 1, j, k + 1), c111 = nodeId(i + 1, j + 1, k + 1), c011 = nodeId(i, j + 1, k + 1);
            elements.push(
              [c000, c100, c110, c111], [c000, c100, c111, c101],
              [c000, c010, c111, c110], [c000, c010, c011, c111],
              [c000, c001, c101, c111], [c000, c001, c111, c011]
            );
          }
        }
      }
    }

    const { sdf, label } = buildGeometry(3, params);
    const iface = params.interface || "sharp_gauss", blend = params.blending || "arithmetic";
    const nodeSdf = new Float64Array(nNodes), nodePhi = new Float64Array(nNodes), nodeK = new Float64Array(nNodes);
    for (let i = 0; i < nNodes; i++) {
      const d = sdf(coordsX[i], coordsY[i], coordsZ[i]);
      const phi = evalPhase(d, iface, eps);
      nodeSdf[i] = d; nodePhi[i] = phi; nodeK[i] = evalConductivity(phi, k1, k2, blend);
    }

    const quad = quad3D(elemType);
    const qShapes = quad.map(q => shape3D(elemType, q[0], q[1], q[2]));
    const rowMaps = Array.from({ length: nNodes }, () => new Map());
    const F = new Float64Array(nNodes);
    const nEn = elements[0].length;
    const dNdx = new Float64Array(nEn), dNdy = new Float64Array(nEn), dNdz = new Float64Array(nEn);
    const Ke = new Float64Array(nEn * nEn);
    const Fe = new Float64Array(nEn);
    const enforceBody = (params.bc === "heated_body") ||
                        (params.bc === "custom" && Boolean(params.pin_body));

    for (let e = 0; e < elements.length; e++) {
      const conn = elements[e];
      Ke.fill(0);
      Fe.fill(0);
      let kElem = k2, phiElem = 0;
      if (iface === "sharp_element") {
        let cx = 0, cy = 0, cz = 0;
        for (let a = 0; a < nEn; a++) { cx += coordsX[conn[a]]; cy += coordsY[conn[a]]; cz += coordsZ[conn[a]]; }
        phiElem = sdf(cx / nEn, cy / nEn, cz / nEn) < 0 ? 1 : 0;
        kElem = evalConductivity(phiElem, k1, k2, blend);
      }

      for (let q = 0; q < quad.length; q++) {
        const sh = qShapes[q];
        let j00 = 0, j01 = 0, j02 = 0, j10 = 0, j11 = 0, j12 = 0, j20 = 0, j21 = 0, j22 = 0;
        let xgp = 0, ygp = 0, zgp = 0, phiGp = 0;
        for (let a = 0; a < nEn; a++) {
          const nid = conn[a], Na = sh.N[a], g = sh.dN[a];
          const px = coordsX[nid], py = coordsY[nid], pz = coordsZ[nid];
          j00 += g[0] * px; j01 += g[0] * py; j02 += g[0] * pz;
          j10 += g[1] * px; j11 += g[1] * py; j12 += g[1] * pz;
          j20 += g[2] * px; j21 += g[2] * py; j22 += g[2] * pz;
          xgp += Na * px; ygp += Na * py; zgp += Na * pz;
          phiGp += Na * nodePhi[nid];
        }
        const c00 = j11 * j22 - j12 * j21, c01 = -(j10 * j22 - j12 * j20), c02 = j10 * j21 - j11 * j20;
        const c10 = -(j01 * j22 - j02 * j21), c11 = j00 * j22 - j02 * j20, c12 = -(j00 * j21 - j01 * j20);
        const c20 = j01 * j12 - j02 * j11, c21 = -(j00 * j12 - j02 * j10), c22 = j00 * j11 - j01 * j10;
        const detJ = j00 * c00 + j01 * c01 + j02 * c02;
        const invD = 1 / detJ;

        for (let a = 0; a < nEn; a++) {
          const g = sh.dN[a];
          dNdx[a] = (c00 * g[0] + c10 * g[1] + c20 * g[2]) * invD;
          dNdy[a] = (c01 * g[0] + c11 * g[1] + c21 * g[2]) * invD;
          dNdz[a] = (c02 * g[0] + c12 * g[1] + c22 * g[2]) * invD;
        }

        let kGp = k2;
        if (iface === "sharp_element") { kGp = kElem; phiGp = phiElem; }
        else if (iface === "sharp_gauss") { phiGp = sdf(xgp, ygp, zgp) < 0 ? 1 : 0; kGp = evalConductivity(phiGp, k1, k2, blend); }
        else { phiGp = Math.max(0, Math.min(1, phiGp)); kGp = evalConductivity(phiGp, k1, k2, blend); }

        const wDetJ = quad[q][3] * detJ;
        const pen = (enforceBody && phiGp > 1e-6) ? (1e4 * Math.max(k1, k2) / (h * h)) * phiGp : 0;
        const kw = kGp * wDetJ;
        const pw = pen * wDetJ;
        const fw = (srcVal + pen * tBody) * wDetJ;

        for (let i = 0; i < nEn; i++) {
          const Ni = sh.N[i], gxi = dNdx[i], gyi = dNdy[i], gzi = dNdz[i], rowOff = i * nEn;
          Fe[i] += Ni * fw;
          if (lumpPenalty && pw > 0) {
            Ke[rowOff + i] += pw * Ni;
          }
          for (let j = i; j < nEn; j++) {
            let val = kw * (gxi * dNdx[j] + gyi * dNdy[j] + gzi * dNdz[j]);
            if (!lumpPenalty) {
              val += pw * Ni * sh.N[j];
            }
            Ke[rowOff + j] += val;
            if (j !== i) Ke[j * nEn + i] += val;
          }
        }
      }

      for (let i = 0; i < nEn; i++) {
        const gi = conn[i], row = rowMaps[gi], rowOff = i * nEn;
        F[gi] += Fe[i];
        for (let j = 0; j < nEn; j++) {
          const gj = conn[j];
          row.set(gj, (row.get(gj) || 0) + Ke[rowOff + j]);
        }
      }
    }

    // Normalize per-face custom 3D BCs if requested (validated for coercivity)
    let customFaces3D = null;
    if (params.bc === "custom") {
      const raw = params.wall_bcs || {};
      customFaces3D = {};
      let wellPosed = enforceBody;
      for (const f of ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"]) {
        const entry = raw[f] || { type: "insulated", value: 0, h: 5 };
        const type = String(entry.type || "insulated");
        if (!["dirichlet", "neumann", "insulated", "robin"].includes(type)) {
          throw new Error(`Unsupported 3D face BC type for ${f}: ${type}`);
        }
        const value = type === "insulated" ? 0 : requireFinite(`${f} value`, entry.value !== undefined ? entry.value : 0);
        const hVal = type === "robin" ? requirePositive(`${f} h`, entry.h !== undefined ? entry.h : 5) : 5;
        if (type === "dirichlet" || type === "robin") wellPosed = true;
        customFaces3D[f] = { type, value, h: hVal };
      }
      if (!wellPosed) {
        throw new Error(
          "Custom 3D wall BCs require at least one Dirichlet or Robin face (or pinned object temperature) for a unique solution."
        );
      }
    }

    // Natural boundary conditions (Neumann flux & Robin convective) on 3D faces
    const integrateFace3D = (faceName, bcCfg) => {
      if (bcCfg.type === "dirichlet" || bcCfg.type === "insulated") return;
      const patchType = elemType === "H2" ? "Q2" : (elemType === "T1" ? "P1" : "Q1");
      const q2 = quad2D(patchType);
      const q2s = q2.map(q => shape2D(patchType, q[0], q[1]));
      const dSbase = patchType === "P1" ? (h * h) : ((h * h) / 4);
      const mapUV = (u, v) => {
        if (faceName === "xmin") return nodeId(0, u, v);
        if (faceName === "xmax") return nodeId(nnx - 1, u, v);
        if (faceName === "ymin") return nodeId(u, 0, v);
        if (faceName === "ymax") return nodeId(u, nny - 1, v);
        if (faceName === "zmin") return nodeId(u, v, 0);
        return nodeId(u, v, nnz - 1);
      };
      const nu = (faceName === "xmin" || faceName === "xmax") ? ny : nx;
      const nv = (faceName === "zmin" || faceName === "zmax") ? ny : nz;
      const integratePatch = (patch) => {
        for (let q = 0; q < q2.length; q++) {
          const sh = q2s[q], dS = dSbase * q2[q][2];
          if (bcCfg.type === "neumann") {
            for (let a = 0; a < patch.length; a++) {
              F[patch[a]] -= sh.N[a] * bcCfg.value * dS;
            }
          } else if (bcCfg.type === "robin") {
            for (let a = 0; a < patch.length; a++) {
              F[patch[a]] += bcCfg.h * sh.N[a] * bcCfg.value * dS;
              const row = rowMaps[patch[a]];
              for (let b = 0; b < patch.length; b++) {
                row.set(patch[b], (row.get(patch[b]) || 0) + bcCfg.h * sh.N[a] * sh.N[b] * dS);
              }
            }
          }
        }
      };
      for (let v = 0; v < nv; v++) {
        for (let u = 0; u < nu; u++) {
          if (patchType === "P1") {
            const p00 = mapUV(u, v), p10 = mapUV(u + 1, v);
            const p11 = mapUV(u + 1, v + 1), p01 = mapUV(u, v + 1);
            integratePatch([p00, p10, p11]);
            integratePatch([p00, p11, p01]);
          } else if (patchType === "Q1") {
            integratePatch([mapUV(u, v), mapUV(u + 1, v), mapUV(u + 1, v + 1), mapUV(u, v + 1)]);
          } else {
            const u0 = 2 * u, u1 = 2 * u + 1, u2 = 2 * u + 2;
            const v0 = 2 * v, v1 = 2 * v + 1, v2 = 2 * v + 2;
            integratePatch([
              mapUV(u0, v0), mapUV(u2, v0), mapUV(u2, v2), mapUV(u0, v2),
              mapUV(u1, v0), mapUV(u2, v1), mapUV(u1, v2), mapUV(u0, v1), mapUV(u1, v1)
            ]);
          }
        }
      }
    };

    if (params.bc === "convective") {
      integrateFace3D("xmax", { type: "robin", value: tFluid, h: 5.0 });
    } else if (customFaces3D) {
      for (const f of ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"]) {
        integrateFace3D(f, customFaces3D[f]);
      }
    }

    const aEx = (k1 + 2 * k2) / (3 * k2);
    const bEx = (params.radius * params.radius * params.radius * (k2 - k1)) / (3 * k2);
    const exactFn = (x, y, z) => {
      const dx = x - params.cx, dy = y - params.cy, dz = z - params.cz;
      const rr = Math.hypot(dx, dy, dz);
      return rr < params.radius ? dx : aEx * dx + (bEx * dx) / (rr * rr * rr);
    };
    const hasExact = (params.bc === "benchmark" && params.geometry === "sphere" && Math.abs(srcVal) < 1e-15);

    // Dirichlet symmetric elimination (face order matches C++: XMin..ZMax)
    const isDir = new Uint8Array(nNodes), dirVal = new Float64Array(nNodes);
    if (customFaces3D) {
      const setFaceDir = (faceName, val) => {
        if (faceName === "xmin" || faceName === "xmax") {
          const iFix = faceName === "xmin" ? 0 : nnx - 1;
          for (let k = 0; k < nnz; k++) for (let j = 0; j < nny; j++) {
            const id = nodeId(iFix, j, k); isDir[id] = 1; dirVal[id] = val;
          }
        } else if (faceName === "ymin" || faceName === "ymax") {
          const jFix = faceName === "ymin" ? 0 : nny - 1;
          for (let k = 0; k < nnz; k++) for (let i = 0; i < nnx; i++) {
            const id = nodeId(i, jFix, k); isDir[id] = 1; dirVal[id] = val;
          }
        } else {
          const kFix = faceName === "zmin" ? 0 : nnz - 1;
          for (let j = 0; j < nny; j++) for (let i = 0; i < nnx; i++) {
            const id = nodeId(i, j, kFix); isDir[id] = 1; dirVal[id] = val;
          }
        }
      };
      for (const f of ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"]) {
        if (customFaces3D[f].type === "dirichlet") setFaceDir(f, customFaces3D[f].value);
      }
    } else {
      for (let k = 0; k < nnz; k++) {
        for (let j = 0; j < nny; j++) {
          for (let i = 0; i < nnx; i++) {
            const onX0 = i === 0, onX1 = i === nnx - 1;
            const onBnd = onX0 || onX1 || j === 0 || j === nny - 1 || k === 0 || k === nnz - 1;
            if (!onBnd) continue;
            const id = nodeId(i, j, k);
            if (params.bc === "benchmark") {
              isDir[id] = 1; dirVal[id] = exactFn(coordsX[id], coordsY[id], coordsZ[id]);
            } else if (params.bc === "heated_body") {
              isDir[id] = 1; dirVal[id] = tFluid;
            } else if (params.bc === "heated_plate") {
              if (onX0) { isDir[id] = 1; dirVal[id] = tBody; }
              else if (onX1) { isDir[id] = 1; dirVal[id] = tFluid; }
            } else if (params.bc === "convective") {
              if (onX0) { isDir[id] = 1; dirVal[id] = tBody; }
            }
          }
        }
      }
    }

    for (let i = 0; i < nNodes; i++) {
      if (isDir[i]) continue;
      for (const [col, val] of rowMaps[i]) {
        if (isDir[col]) {
          F[i] -= val * dirVal[col];
          rowMaps[i].delete(col);
        }
      }
    }
    const T = new Float64Array(nNodes);
    for (let i = 0; i < nNodes; i++) {
      if (!isDir[i]) continue;
      rowMaps[i].clear();
      rowMaps[i].set(i, 1.0);
      F[i] = dirVal[i];
      T[i] = dirVal[i];
    }

    const K = buildCSRFromMaps(nNodes, rowMaps, 1e-16);
    const asmMs = performance.now() - tAsm0;
    const stats = solveLinear(K, F, T, params.solver || "cg", params.precond || "ssor", tol, maxIter);
    if (!stats.converged) {
      warnings.push(
        `Linear solver did not converge in ${stats.iterations} iterations (relative residual = ${stats.relative_residual.toExponential(2)}).`
      );
    }

    let exactArr = null, absErrArr = null, relL2 = null, maxErr = null;
    if (hasExact) {
      exactArr = new Float64Array(nNodes);
      absErrArr = new Float64Array(nNodes);
      maxErr = 0;
      for (let i = 0; i < nNodes; i++) {
        exactArr[i] = exactFn(coordsX[i], coordsY[i], coordsZ[i]);
        absErrArr[i] = Math.abs(T[i] - exactArr[i]);
        if (absErrArr[i] > maxErr) maxErr = absErrArr[i];
      }
      let l2N = 0, l2D = 0;
      for (let e = 0; e < elements.length; e++) {
        const conn = elements[e];
        for (let q = 0; q < quad.length; q++) {
          const sh = qShapes[q];
          let j00 = 0, j01 = 0, j02 = 0, j10 = 0, j11 = 0, j12 = 0, j20 = 0, j21 = 0, j22 = 0;
          let xgp = 0, ygp = 0, zgp = 0, tgp = 0;
          for (let a = 0; a < nEn; a++) {
            const nid = conn[a], Na = sh.N[a], g = sh.dN[a];
            const px = coordsX[nid], py = coordsY[nid], pz = coordsZ[nid];
            j00 += g[0] * px; j01 += g[0] * py; j02 += g[0] * pz;
            j10 += g[1] * px; j11 += g[1] * py; j12 += g[1] * pz;
            j20 += g[2] * px; j21 += g[2] * py; j22 += g[2] * pz;
            xgp += Na * px; ygp += Na * py; zgp += Na * pz; tgp += Na * T[nid];
          }
          const detJ = j00 * (j11 * j22 - j12 * j21)
                     - j01 * (j10 * j22 - j12 * j20)
                     + j02 * (j10 * j21 - j11 * j20);
          const wDetJ = quad[q][3] * detJ;
          const tex = exactFn(xgp, ygp, zgp), diff = tgp - tex;
          l2N += diff * diff * wDetJ; l2D += tex * tex * wDetJ;
        }
      }
      relL2 = l2D > 1e-30 ? Math.sqrt(l2N / l2D) : Math.sqrt(l2N);
    }

    const fields = {
      x: xs, y: ys, z: zs,
      T_FEM: Array.from(T), SDF: Array.from(nodeSdf),
      Phase: Array.from(nodePhi), Conductivity: Array.from(nodeK),
      has_exact: hasExact
    };
    if (hasExact) {
      fields.T_Exact = Array.from(exactArr);
      fields.AbsError = Array.from(absErrArr);
    }

    return {
      summary: {
        dim: 3, geometry: label, element: elemType,
        nodes_x: nnx, nodes_y: nny, nodes_z: nnz,
        num_elements: elements.length, num_dofs: nNodes, matrix_nnz: K.nnz,
        assembly_time_ms: asmMs, solve_time_ms: stats.solve_time_ms,
        iterations: stats.iterations, converged: stats.converged,
        relative_residual: stats.relative_residual,
        relative_l2_error: relL2, max_abs_error: maxErr,
        requested_nx: reqNx, used_nx: nx, grid_capped: gridCapped,
        warnings
      },
      fields,
      meshExport: { dim: 3, elemType, coordsX, coordsY, coordsZ, elements }
    };
  }

  /**
   * Generates a downloadable CSV string from a browser-computed result.
   */
  function generateCSVText(result) {
    const { summary, fields } = result;
    const is3D = summary.dim === 3;
    const lines = [is3D
      ? `X,Y,Z,T_FEM,SDF,Phase,Conductivity${fields.has_exact ? ",T_Exact,AbsError" : ""}`
      : `X,Y,T_FEM,SDF,Phase,Conductivity${fields.has_exact ? ",T_Exact,AbsError" : ""}`
    ];
    const nx = fields.x.length, ny = fields.y.length, nz = is3D ? fields.z.length : 1;
    let id = 0;
    for (let k = 0; k < nz; k++) {
      for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++, id++) {
          let row = is3D
            ? `${fields.x[i]},${fields.y[j]},${fields.z[k]},${fields.T_FEM[id]},${fields.SDF[id]},${fields.Phase[id]},${fields.Conductivity[id]}`
            : `${fields.x[i]},${fields.y[j]},${fields.T_FEM[id]},${fields.SDF[id]},${fields.Phase[id]},${fields.Conductivity[id]}`;
          if (fields.has_exact) row += `,${fields.T_Exact[id]},${fields.AbsError[id]}`;
          lines.push(row);
        }
      }
    }
    return lines.join("\n") + "\n";
  }

  /**
   * Generates a ParaView-compatible legacy ASCII VTK Unstructured Grid string.
   */
  function generateVTKText(result) {
    const { summary, fields, meshExport } = result;
    if (!meshExport) return "";
    const cellMap = { Q1: 9, Q2: 28, P1: 5, P2: 22, H1: 12, H2: 29, T1: 10 };
    const nNodes = summary.num_dofs;
    const elems = meshExport.elements;
    const nEn = elems[0].length;
    const cellType = cellMap[meshExport.elemType] || 9;
    const lines = [
      "# vtk DataFile Version 2.0",
      "Poisson Solver Thermal Field",
      "ASCII",
      "DATASET UNSTRUCTURED_GRID",
      `POINTS ${nNodes} double`
    ];
    for (let i = 0; i < nNodes; i++) {
      const z = meshExport.dim === 3 ? meshExport.coordsZ[i] : 0.0;
      lines.push(`${meshExport.coordsX[i]} ${meshExport.coordsY[i]} ${z}`);
    }
    lines.push("", `CELLS ${elems.length} ${elems.length * (nEn + 1)}`);
    for (let e = 0; e < elems.length; e++) lines.push(`${nEn} ${elems[e].join(" ")}`);
    lines.push("", `CELL_TYPES ${elems.length}`);
    for (let e = 0; e < elems.length; e++) lines.push(`${cellType}`);
    lines.push("", `POINT_DATA ${nNodes}`);
    const addScalar = (name, arr) => {
      lines.push(`SCALARS ${name} double 1`, "LOOKUP_TABLE default");
      for (let i = 0; i < nNodes; i++) lines.push(`${arr[i]}`);
    };
    addScalar("Temperature", fields.T_FEM);
    addScalar("SignedDistance", fields.SDF);
    addScalar("PhaseFraction", fields.Phase);
    addScalar("Conductivity", fields.Conductivity);
    if (fields.has_exact) {
      addScalar("ExactTemperature", fields.T_Exact);
      addScalar("AbsoluteError", fields.AbsError);
    }
    return lines.join("\n") + "\n";
  }

  const api = {
    solve: function (params) {
      return params.dim === 3 ? solve3D(params) : solve2D(params);
    },
    generateCSVText,
    generateVTKText
  };
  global.PoissonBrowserEngine = api;
  if (typeof module !== "undefined" && module.exports) {
    module.exports = api;
  }
})(typeof window !== "undefined" ? window : globalThis);
