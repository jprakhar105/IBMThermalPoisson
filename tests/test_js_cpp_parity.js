#!/usr/bin/env node
"use strict";

/**
 * Verifies numerical parity between the compiled C++17 binary (ibm_thermal_cli)
 * and the browser JavaScript IBM-FEM engine (gui/static/fem_engine.js).
 *
 * Usage:
 *   node tests/test_js_cpp_parity.js <path-to-ibm_thermal_cli>
 */

const assert = require("assert");
const { execFileSync } = require("child_process");
const fs = require("fs");
const os = require("os");
const path = require("path");

const engine = require(path.resolve(__dirname, "../gui/static/fem_engine.js"));

const binary = process.argv[2];
if (!binary || !fs.existsSync(binary)) {
  console.error("Usage: node tests/test_js_cpp_parity.js <path-to-ibm_thermal_cli>");
  process.exit(1);
}

function readCsvTemperatures(csvPath) {
  const lines = fs.readFileSync(csvPath, "utf8").trim().split(/\r?\n/);
  const header = lines[0].split(",");
  const tCol = header.indexOf("T_FEM");
  assert(tCol >= 0, `Missing T_FEM column in ${csvPath}`);
  const temps = new Float64Array(lines.length - 1);
  for (let i = 1; i < lines.length; i++) {
    temps[i - 1] = parseFloat(lines[i].split(",")[tCol]);
  }
  return temps;
}

const cases = [
  {
    name: "2D Q1 sharp_gauss benchmark",
    dim: 2, geometry: "circle", cx: 0.0, cy: 0.0, cz: 0.0, radius: 0.5, angle: 0.0,
    element: "Q1", nx: 16, k1: 1.0, k2: 10.0, interface: "sharp_gauss",
    eps_factor: 2.0, blending: "arithmetic", bc: "benchmark",
    t_body: 100.0, t_fluid: 20.0, source: 0.0, solver: "cg", precond: "ssor"
  },
  {
    name: "2D Q2 diffuse_cosine harmonic benchmark (custom eps_factor)",
    dim: 2, geometry: "circle", cx: 0.0, cy: 0.0, cz: 0.0, radius: 0.5, angle: 0.0,
    element: "Q2", nx: 10, k1: 1.0, k2: 10.0, interface: "diffuse_cosine",
    eps_factor: 1.8, blending: "harmonic", bc: "benchmark",
    t_body: 100.0, t_fluid: 20.0, source: 0.0, solver: "cg", precond: "ssor"
  },
  {
    name: "2D P1 sharp_gauss heated_body (lumped penalty)",
    dim: 2, geometry: "circle", cx: 0.05, cy: -0.05, cz: 0.0, radius: 0.45, angle: 0.0,
    element: "P1", nx: 16, k1: 1.0, k2: 10.0, interface: "sharp_gauss",
    eps_factor: 2.0, blending: "arithmetic", bc: "heated_body",
    t_body: 100.0, t_fluid: 20.0, source: 0.0, solver: "cg", precond: "ssor"
  },
  {
    name: "2D P2 diffuse_tanh convective",
    dim: 2, geometry: "ellipse", cx: 0.0, cy: 0.0, cz: 0.0, radius: 0.45, angle: 15.0,
    element: "P2", nx: 8, k1: 2.0, k2: 8.0, interface: "diffuse_tanh",
    eps_factor: 2.2, blending: "arithmetic", bc: "convective",
    t_body: 100.0, t_fluid: 20.0, source: 0.0, solver: "cg", precond: "ssor"
  },
  {
    name: "3D H1 sharp_gauss benchmark",
    dim: 3, geometry: "sphere", cx: 0.0, cy: 0.0, cz: 0.0, radius: 0.5, angle: 0.0,
    element: "H1", nx: 6, k1: 1.0, k2: 10.0, interface: "sharp_gauss",
    eps_factor: 1.5, blending: "arithmetic", bc: "benchmark",
    t_body: 100.0, t_fluid: 20.0, source: 0.0, solver: "cg", precond: "ssor"
  },
  {
    name: "3D T1 diffuse_cosine heated_body (lumped penalty)",
    dim: 3, geometry: "sphere", cx: 0.0, cy: 0.0, cz: 0.0, radius: 0.45, angle: 0.0,
    element: "T1", nx: 5, k1: 1.0, k2: 10.0, interface: "diffuse_cosine",
    eps_factor: 1.5, blending: "arithmetic", bc: "heated_body",
    t_body: 100.0, t_fluid: 20.0, source: 0.0, solver: "cg", precond: "ssor"
  },
  {
    name: "3D T1 sharp_gauss convective (P1 face Robin patches)",
    dim: 3, geometry: "sphere", cx: 0.0, cy: 0.0, cz: 0.0, radius: 0.45, angle: 0.0,
    element: "T1", nx: 5, k1: 2.0, k2: 8.0, interface: "sharp_gauss",
    eps_factor: 1.5, blending: "arithmetic", bc: "convective",
    t_body: 100.0, t_fluid: 20.0, source: 0.0, solver: "cg", precond: "ssor"
  },
  {
    name: "2D Q1 custom per-wall BCs (Dirichlet + Robin + Neumann + pin_body)",
    dim: 2, geometry: "circle", cx: 0.0, cy: 0.0, cz: 0.0, radius: 0.4, angle: 0.0,
    element: "Q1", nx: 12, k1: 2.0, k2: 8.0, interface: "sharp_gauss",
    eps_factor: 2.0, blending: "arithmetic", bc: "custom", pin_body: true,
    wall_bcs: {
      west: { type: "dirichlet", value: 90.0, h: 5.0 },
      east: { type: "robin", value: 20.0, h: 4.0 },
      south: { type: "neumann", value: -8.0, h: 5.0 },
      north: { type: "insulated", value: 0.0, h: 5.0 }
    },
    t_body: 75.0, t_fluid: 20.0, source: 0.0, solver: "cg", precond: "ssor"
  },
  {
    name: "3D H1 custom per-face BCs (Dirichlet + Robin + Neumann)",
    dim: 3, geometry: "sphere", cx: 0.0, cy: 0.0, cz: 0.0, radius: 0.45, angle: 0.0,
    element: "H1", nx: 5, k1: 2.0, k2: 8.0, interface: "sharp_gauss",
    eps_factor: 1.5, blending: "arithmetic", bc: "custom", pin_body: false,
    wall_bcs: {
      xmin: { type: "dirichlet", value: 100.0, h: 5.0 },
      xmax: { type: "robin", value: 20.0, h: 6.0 },
      ymin: { type: "neumann", value: -5.0, h: 5.0 },
      ymax: { type: "insulated", value: 0.0, h: 5.0 },
      zmin: { type: "insulated", value: 0.0, h: 5.0 },
      zmax: { type: "insulated", value: 0.0, h: 5.0 }
    },
    t_body: 100.0, t_fluid: 20.0, source: 0.0, solver: "cg", precond: "ssor"
  }
];

const tmpDir = fs.mkdtempSync(path.join(os.tmpdir(), "ibm_parity_"));
try {
  for (let idx = 0; idx < cases.length; idx++) {
    const c = cases[idx];
    const prefix = path.join(tmpDir, `case_${idx}`);
    const summaryPath = path.join(tmpDir, `summary_${idx}.json`);
    const args = [
      "--dim", String(c.dim),
      "--geometry", c.geometry,
      "--cx", String(c.cx),
      "--cy", String(c.cy),
      "--cz", String(c.cz),
      "--radius", String(c.radius),
      "--angle", String(c.angle),
      "--element", c.element,
      "--nx", String(c.nx),
      "--k1", String(c.k1),
      "--k2", String(c.k2),
      "--interface", c.interface,
      "--eps-factor", String(c.eps_factor),
      "--blending", c.blending,
      "--bc", c.bc,
      "--t-body", String(c.t_body),
      "--t-fluid", String(c.t_fluid),
      "--source", String(c.source),
      "--solver", c.solver,
      "--precond", c.precond,
      "--output", prefix,
      "--json-summary", summaryPath
    ];
    if (c.bc === "custom" && c.wall_bcs) {
      const spec = Object.entries(c.wall_bcs)
        .map(([w, cfg]) => `${w}:${cfg.type}:${cfg.value}:${cfg.h}`)
        .join(";");
      args.push("--wall-bcs", spec);
      if (c.pin_body) args.push("--pin-body");
    }

    execFileSync(binary, args, { stdio: "pipe" });
    const cppSummary = JSON.parse(fs.readFileSync(summaryPath, "utf8"));
    const cppT = readCsvTemperatures(`${prefix}.csv`);
    const jsRes = engine.solve(c);
    const jsT = jsRes.fields.T_FEM;

    assert.strictEqual(jsRes.summary.converged, true, `${c.name}: JS did not converge`);
    assert.strictEqual(cppSummary.converged, true, `${c.name}: C++ did not converge`);
    assert.strictEqual(jsT.length, cppT.length, `${c.name}: DOF count mismatch`);

    let maxDiff = 0;
    for (let i = 0; i < cppT.length; i++) {
      const d = Math.abs(jsT[i] - cppT[i]);
      if (d > maxDiff) maxDiff = d;
    }
    console.log(`[OK] ${c.name}: DOFs=${cppT.length}, max |T_js - T_cpp| = ${maxDiff.toExponential(3)}`);
    assert(maxDiff < 1e-8, `${c.name}: JS/C++ mismatch too large (${maxDiff})`);
  }

  // Verify JS validation & grid-cap reporting
  assert.throws(() => engine.solve({ ...cases[0], radius: 0 }), /strictly positive/);
  assert.throws(() => engine.solve({ ...cases[0], eps_factor: -1 }), /strictly positive/);
  assert.throws(() => engine.solve({ ...cases[0], k1: NaN }), /finite/);
  const capped = engine.solve({ ...cases[0], nx: 2 });
  assert.strictEqual(capped.summary.grid_capped, true);
  assert.strictEqual(capped.summary.used_nx, 4);
  assert(capped.summary.warnings.length > 0);
  console.log("[OK] JS validation and grid-cap notice checks passed.");
} finally {
  fs.rmSync(tmpDir, { recursive: true, force: true });
}
