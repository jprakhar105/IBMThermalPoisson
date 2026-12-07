#!/usr/bin/env python3
"""Minimalistic local Web GUI server for IBMThermalPoisson (2D & 3D).

Serves a single-page interactive HTML/Plotly scientific interface using only
the Python standard library (zero external Python dependencies required) and
executes the compiled C++17 ``ibm_thermal_cli`` solver binary on demand.

Example:
    python gui/server.py --port 8050
    python gui/server.py --binary ./build/ibm_thermal_cli --no-browser
"""

from __future__ import annotations

import argparse
import csv
import http.server
import json
import subprocess
import tempfile
import webbrowser
from pathlib import Path
from typing import Any, Dict, List, Optional

REPO_ROOT = Path(__file__).resolve().parent.parent
STATIC_DIR = Path(__file__).resolve().parent / "static"
WORK_DIR = Path(tempfile.gettempdir()) / "ibm_thermal_gui"

ALLOWED_GEOMETRIES_2D = {
    "circle", "ellipse", "rectangle", "rounded_rect",
    "annulus", "hexagon", "star", "csg_demo", "custom_csg",
}
ALLOWED_GEOMETRIES_3D = {
    "sphere", "box", "cylinder", "ellipsoid",
    "torus", "hollow_sphere", "csg_demo", "custom_csg",
}
ALLOWED_CSG_OPS = {"base", "union", "smooth_union", "diff", "intersect"}
ALLOWED_ELEMENTS_2D = {"Q1", "Q2", "P1", "P2"}
ALLOWED_ELEMENTS_3D = {"H1", "H2", "T1"}
ALLOWED_INTERFACES = {
    "diffuse_cosine", "diffuse_tanh", "sharp_gauss", "sharp_element",
}
ALLOWED_BLENDING = {"arithmetic", "harmonic"}
ALLOWED_SOLVERS = {"cg", "bicgstab"}
ALLOWED_PRECONDS = {"none", "jacobi", "ssor"}
ALLOWED_BCS = {"benchmark", "heated_plate", "heated_body", "convective"}


def find_solver_binary(explicit_path: Optional[str] = None) -> Optional[Path]:
    """Locates the compiled ``ibm_thermal_cli`` executable on disk.

    Args:
        explicit_path: Optional user-supplied path via ``--binary``.

    Returns:
        Resolved ``Path`` to the executable if found, otherwise ``None``.
    """
    if explicit_path:
        p = Path(explicit_path).resolve()
        return p if p.is_file() else None

    names = ["ibm_thermal_cli.exe", "ibm_thermal_cli"]
    search_dirs = [
        REPO_ROOT / "build",
        REPO_ROOT / "build" / "Release",
        REPO_ROOT / "build" / "Debug",
        REPO_ROOT,
    ]
    for directory in search_dirs:
        for name in names:
            candidate = directory / name
            if candidate.is_file():
                return candidate
    return None


def parse_field_csv(csv_path: Path, dim: int) -> Dict[str, Any]:
    """Reads structured nodal fields from the solver's CSV output.

    Args:
        csv_path: Path to the CSV file exported by ``ibm_thermal_cli``.
        dim: Spatial dimension (2 or 3).

    Returns:
        Dictionary with unique sorted coordinate axes (``x``, ``y``, and ``z``
        for 3D) plus flat arrays ordered lexicographically ``[iz][iy][ix]`` for
        ``T_FEM``, ``SDF``, ``Phase``, ``Conductivity``, and optional exact
        error fields.
    """
    cols: Dict[str, List[float]] = {}
    with csv_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        assert reader.fieldnames is not None
        for name in reader.fieldnames:
            cols[name] = []
        for row in reader:
            for name in reader.fieldnames:
                cols[name].append(float(row[name]))

    xs = sorted(set(cols["X"]))
    ys = sorted(set(cols["Y"]))
    payload: Dict[str, Any] = {
        "x": xs,
        "y": ys,
        "T_FEM": cols["T_FEM"],
        "SDF": cols["SDF"],
        "Phase": cols["Phase"],
        "Conductivity": cols["Conductivity"],
        "has_exact": "T_Exact" in cols and "AbsError" in cols,
    }
    if dim == 3:
        payload["z"] = sorted(set(cols["Z"]))
    if payload["has_exact"]:
        payload["T_Exact"] = cols["T_Exact"]
        payload["AbsError"] = cols["AbsError"]
    return payload


def run_simulation(binary: Path, params: Dict[str, Any]) -> Dict[str, Any]:
    """Validates GUI parameters, runs the C++ solver, and returns JSON results.

    Args:
        binary: Path to the compiled ``ibm_thermal_cli`` executable.
        params: Deserialized JSON request body from ``POST /api/solve``.

    Returns:
        Dictionary combining solver summary statistics, stdout logs, and
        structured nodal field data for Plotly rendering.

    Raises:
        ValueError: If any parameter fails validation.
        RuntimeError: If the C++ solver exits with a non-zero status.
    """
    dim = int(params.get("dim", 2))
    if dim not in (2, 3):
        raise ValueError("Dimension must be 2 or 3.")

    geometry = str(params.get("geometry", "circle" if dim == 2 else "sphere"))
    element = str(params.get("element", "Q2" if dim == 2 else "H1"))
    if dim == 2:
        if geometry not in ALLOWED_GEOMETRIES_2D:
            raise ValueError(f"Unsupported 2D geometry: {geometry}")
        if element not in ALLOWED_ELEMENTS_2D:
            raise ValueError(f"Unsupported 2D element: {element}")
    else:
        if geometry not in ALLOWED_GEOMETRIES_3D:
            raise ValueError(f"Unsupported 3D geometry: {geometry}")
        if element not in ALLOWED_ELEMENTS_3D:
            raise ValueError(f"Unsupported 3D element: {element}")

    nx = max(4, min(int(params.get("nx", 40 if dim == 2 else 12)), 160 if dim == 2 else 36))
    ny = max(4, min(int(params.get("ny", nx)), 160 if dim == 2 else 36))
    nz = max(4, min(int(params.get("nz", nx)), 36))
    if dim == 3 and element == "H2":
        # Protect interactive sessions against excessive 27-node memory usage.
        nx = min(nx, 16)
        ny = min(ny, 16)
        nz = min(nz, 16)

    k1 = float(params.get("k1", 1.0))
    k2 = float(params.get("k2", 10.0))
    if k1 <= 0.0 or k2 <= 0.0:
        raise ValueError("Thermal conductivities k1 and k2 must be strictly positive.")

    cx = max(-0.85, min(float(params.get("cx", 0.0)), 0.85))
    cy = max(-0.85, min(float(params.get("cy", 0.0)), 0.85))
    cz = max(-0.85, min(float(params.get("cz", 0.0)), 0.85))
    radius = max(0.08, min(float(params.get("radius", 0.5)), 0.85))
    angle = float(params.get("angle", 0.0))

    interface = str(params.get("interface", "diffuse_cosine"))
    blending = str(params.get("blending", "arithmetic"))
    solver = str(params.get("solver", "cg"))
    precond = str(params.get("precond", "ssor"))
    bc = str(params.get("bc", "benchmark"))
    t_body = float(params.get("t_body", 100.0))
    t_fluid = float(params.get("t_fluid", 20.0))
    source = float(params.get("source", 0.0))
    eps_factor = float(params.get("eps_factor", 2.0 if dim == 2 else 1.5))

    if interface not in ALLOWED_INTERFACES:
        raise ValueError(f"Unsupported interface model: {interface}")
    if blending not in ALLOWED_BLENDING:
        raise ValueError(f"Unsupported blending mode: {blending}")
    if solver not in ALLOWED_SOLVERS:
        raise ValueError(f"Unsupported solver: {solver}")
    if precond not in ALLOWED_PRECONDS:
        raise ValueError(f"Unsupported preconditioner: {precond}")
    if bc not in ALLOWED_BCS:
        raise ValueError(f"Unsupported boundary preset: {bc}")

    csg_spec = ""
    if geometry == "custom_csg":
        parts = params.get("csg_parts", [])
        if not isinstance(parts, list) or not parts:
            raise ValueError("Custom Composite requires at least one shape part.")
        allowed_shapes = (ALLOWED_GEOMETRIES_2D if dim == 2 else ALLOWED_GEOMETRIES_3D) - {"custom_csg"}
        terms: List[str] = []
        for idx_p, part in enumerate(parts[:8]):
            op = "base" if idx_p == 0 else str(part.get("op", "union"))
            shape = str(part.get("shape", "circle" if dim == 2 else "sphere"))
            if op not in ALLOWED_CSG_OPS:
                raise ValueError(f"Unsupported CSG op: {op}")
            if shape not in allowed_shapes:
                raise ValueError(f"Unsupported CSG shape: {shape}")
            px = max(-0.85, min(float(part.get("cx", 0.0)), 0.85))
            py = max(-0.85, min(float(part.get("cy", 0.0)), 0.85))
            pz = max(-0.85, min(float(part.get("cz", 0.0)), 0.85))
            pr = max(0.06, min(float(part.get("radius", 0.3)), 0.85))
            pang = float(part.get("angle", 0.0))
            terms.append(f"{op}:{shape}:{px}:{py}:{pz}:{pr}:{pang}")
        csg_spec = ";".join(terms)
        geometry = "circle" if dim == 2 else "sphere"

    WORK_DIR.mkdir(parents=True, exist_ok=True)
    out_prefix = WORK_DIR / "latest_run"
    summary_path = WORK_DIR / "latest_summary.json"

    cmd = [
        str(binary),
        "--dim", str(dim),
        "--geometry", geometry,
        "--cx", str(cx),
        "--cy", str(cy),
        "--cz", str(cz),
        "--radius", str(radius),
        "--angle", str(angle),
        "--element", element,
        "--nx", str(nx),
        "--ny", str(ny),
        "--k1", str(k1),
        "--k2", str(k2),
        "--interface", interface,
        "--eps-factor", str(eps_factor),
        "--blending", blending,
        "--solver", solver,
        "--precond", precond,
        "--bc", bc,
        "--t-body", str(t_body),
        "--t-fluid", str(t_fluid),
        "--source", str(source),
        "--output", str(out_prefix),
        "--json-summary", str(summary_path),
    ]
    if csg_spec:
        cmd.extend(["--csg-spec", csg_spec])
    if dim == 3:
        cmd.extend(["--nz", str(nz)])

    proc = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr.strip() or proc.stdout.strip() or "Solver failed.")

    with summary_path.open("r", encoding="utf-8") as handle:
        summary = json.load(handle)

    fields = parse_field_csv(Path(summary["csv_path"]), dim)
    return {
        "summary": summary,
        "fields": fields,
        "stdout": proc.stdout,
    }


def make_handler(binary_override: Optional[str]) -> type[http.server.BaseHTTPRequestHandler]:
    """Creates an HTTP request handler bound to the configured solver binary.

    Args:
        binary_override: Optional explicit binary path from CLI flags.

    Returns:
        Configured subclass of ``http.server.BaseHTTPRequestHandler``.
    """

    class GuiRequestHandler(http.server.BaseHTTPRequestHandler):
        """HTTP handler serving the minimalistic UI and solver REST API."""

        def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
            """Suppresses verbose per-request stdout logs for a cleaner console."""
            return

        def _send_json(self, code: int, payload: Dict[str, Any]) -> None:
            body = json.dumps(payload).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def _send_file(self, filepath: Path, content_type: str, download_name: Optional[str] = None) -> None:
            if not filepath.is_file():
                self._send_json(404, {"error": f"File not found: {filepath.name}"})
                return
            data = filepath.read_bytes()
            self.send_response(200)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(data)))
            if download_name:
                self.send_header(
                    "Content-Disposition", f'attachment; filename="{download_name}"'
                )
            self.end_headers()
            self.wfile.write(data)

        def do_GET(self) -> None:  # noqa: N802
            """Serves static frontend assets, solver status, and file downloads."""
            if self.path in ("/", "/index.html"):
                self._send_file(STATIC_DIR / "index.html", "text/html; charset=utf-8")
            elif self.path == "/fem_engine.js":
                self._send_file(
                    STATIC_DIR / "fem_engine.js",
                    "application/javascript; charset=utf-8",
                )
            elif self.path == "/technical_report.pdf":
                local_pdf = REPO_ROOT / "docs" / "technical_report.pdf"
                if local_pdf.is_file():
                    self._send_file(local_pdf, "application/pdf")
                else:
                    self.send_response(302)
                    self.send_header(
                        "Location",
                        "https://jprakhar105.github.io/IBMThermalPoisson/technical_report.pdf",
                    )
                    self.end_headers()
            elif self.path == "/api/status":
                binary = find_solver_binary(binary_override)
                self._send_json(200, {
                    "binary_found": binary is not None,
                    "binary_path": str(binary) if binary else None,
                })
            elif self.path == "/api/download/vtk":
                self._send_file(
                    WORK_DIR / "latest_run.vtk",
                    "application/octet-stream",
                    "ibm_thermal_result.vtk",
                )
            elif self.path == "/api/download/csv":
                self._send_file(
                    WORK_DIR / "latest_run.csv",
                    "text/csv; charset=utf-8",
                    "ibm_thermal_result.csv",
                )
            else:
                self._send_json(404, {"error": "Endpoint not found."})

        def do_POST(self) -> None:  # noqa: N802
            """Executes a 2D or 3D thermal Poisson solve from JSON parameters."""
            if self.path != "/api/solve":
                self._send_json(404, {"error": "Endpoint not found."})
                return

            binary = find_solver_binary(binary_override)
            if binary is None:
                self._send_json(503, {
                    "error": (
                        "Compiled C++ solver binary 'ibm_thermal_cli' not found. "
                        "Build first with: cmake -S . -B build && cmake --build build"
                    )
                })
                return

            try:
                length = int(self.headers.get("Content-Length", "0"))
                raw = self.rfile.read(length).decode("utf-8")
                params = json.loads(raw) if raw else {}
                result = run_simulation(binary, params)
                self._send_json(200, result)
            except Exception as exc:  # pylint: disable=broad-except
                self._send_json(400, {"error": str(exc)})

    return GuiRequestHandler


def main() -> None:
    """CLI entry point launching the local Poisson Solver Web GUI."""
    parser = argparse.ArgumentParser(
        description="Launch the SimScale-inspired Poisson Solver 2D/3D Web GUI."
    )
    parser.add_argument("--host", default="127.0.0.1", help="Bind host (default: 127.0.0.1)")
    parser.add_argument("--port", type=int, default=8050, help="Bind port (default: 8050)")
    parser.add_argument("--binary", default=None, help="Explicit path to ibm_thermal_cli binary")
    parser.add_argument("--no-browser", action="store_true", help="Do not auto-open the web browser")
    args = parser.parse_args()

    binary = find_solver_binary(args.binary)
    url = f"http://{args.host}:{args.port}"
    print("============================================================")
    print(" Poisson Solver — 2D & 3D Immersed Boundary FEM Workbench")
    print("============================================================")
    print(f" URL    : {url}")
    print(f" Solver : {binary if binary else 'NOT FOUND (build with build.ps1 or CMake)'}")
    print(" Press Ctrl+C to stop.")
    print("============================================================")

    server = http.server.ThreadingHTTPServer(
        (args.host, args.port), make_handler(args.binary)
    )
    if not args.no_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down GUI server.")
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
