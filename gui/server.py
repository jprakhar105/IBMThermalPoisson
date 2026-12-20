#!/usr/bin/env python3
"""Minimalistic local Web GUI server for IBMThermalPoisson (2D & 3D).

Serves a single-page interactive HTML/Plotly scientific interface using only
the Python standard library (zero external Python dependencies required) and
executes the compiled C++17 ``ibm_thermal_cli`` solver binary on demand inside
isolated per-run temporary directories.

Example:
    python gui/server.py --port 8050
    python gui/server.py --binary ./build/ibm_thermal_cli --no-browser
"""

from __future__ import annotations

import argparse
from collections import OrderedDict
import csv
import http.server
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile
import threading
from typing import Any, Dict, List, Optional, Set
from urllib.parse import parse_qs, urlparse
import uuid
import webbrowser

REPO_ROOT = Path(__file__).resolve().parent.parent
STATIC_DIR = Path(__file__).resolve().parent / "static"
WORK_DIR = Path(tempfile.gettempdir()) / "ibm_thermal_gui"

MAX_STORED_RUNS = 16
RUN_LOCK = threading.Lock()
RUN_DIRS: "OrderedDict[str, Path]" = OrderedDict()
LATEST_RUN_ID: Optional[str] = None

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
ALLOWED_BCS = {"benchmark", "heated_plate", "heated_body", "convective", "custom"}
ALLOWED_WALL_BC_TYPES = {"dirichlet", "neumann", "insulated", "robin"}


class SolverExecutionError(RuntimeError):
    """Raised when the compiled C++ solver crashes or fails unexpectedly."""


class SolverTimeoutError(TimeoutError):
    """Raised when the compiled C++ solver exceeds the execution timeout."""


def _parse_finite_float(name: str, value: Any) -> float:
    """Converts a parameter to float and rejects NaN or infinite values.

    Args:
        name: Human-readable parameter name for error messages.
        value: Raw value parsed from the JSON request body.

    Returns:
        Validated finite floating-point number.

    Raises:
        ValueError: If ``value`` cannot be parsed or is NaN/infinite.
    """
    try:
        num = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a finite number.") from exc
    if not math.isfinite(num):
        raise ValueError(f"{name} must be a finite number (got {value!r}).")
    return num


def _parse_positive_float(name: str, value: Any) -> float:
    """Converts a parameter to float and requires a strictly positive finite value.

    Args:
        name: Human-readable parameter name for error messages.
        value: Raw numeric parameter (for example conductivity or radius).

    Returns:
        Validated finite float strictly greater than zero.

    Raises:
        ValueError: If ``value`` is non-finite or <= 0.
    """
    num = _parse_finite_float(name, value)
    if num <= 0.0:
        raise ValueError(f"{name} must be strictly positive (got {num}).")
    return num


def _parse_positive_int(name: str, value: Any) -> int:
    """Converts a parameter to int and requires a strictly positive integer.

    Args:
        name: Human-readable parameter name for error messages.
        value: Raw integer value (for example spatial dimension or grid resolution).

    Returns:
        Validated integer strictly greater than zero.

    Raises:
        ValueError: If ``value`` is boolean, non-integer, or <= 0.
    """
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a positive integer.")
    try:
        num = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a positive integer.") from exc
    if num <= 0:
        raise ValueError(f"{name} must be a positive integer (got {num}).")
    return num


def _register_run_dir(run_id: str, run_dir: Path) -> None:
    """Tracks a completed per-run temporary directory and prunes old runs.

    Args:
        run_id: Unique hexadecimal identifier for the completed solve.
        run_dir: Isolated temporary folder storing that run's CSV/VTK/JSON files.
    """
    global LATEST_RUN_ID
    stale: List[Path] = []
    with RUN_LOCK:
        RUN_DIRS[run_id] = run_dir
        LATEST_RUN_ID = run_id
        while len(RUN_DIRS) > MAX_STORED_RUNS:
            _, old_dir = RUN_DIRS.popitem(last=False)
            stale.append(old_dir)
    for old_dir in stale:
        shutil.rmtree(old_dir, ignore_errors=True)


def _lookup_run_dir(run_id: Optional[str]) -> Optional[Path]:
    """Resolves a tracked run directory by run_id, or returns the latest run.

    Args:
        run_id: Optional run identifier from the download query string.

    Returns:
        Path to the isolated run directory if present, otherwise ``None``.
    """
    with RUN_LOCK:
        target = run_id if run_id else LATEST_RUN_ID
        if not target:
            return None
        return RUN_DIRS.get(target)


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
        for 3D) plus flat arrays ordered lexicographically ``[iz][iy][ix]``.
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


def run_simulation(binary: Path, params: Dict[str, Any], timeout_s: int = 120) -> Dict[str, Any]:
    """Validates GUI parameters, runs the C++ solver in an isolated temp folder, and returns JSON results.

    Args:
        binary: Path to the compiled ``ibm_thermal_cli`` executable.
        params: Deserialized JSON request body from ``POST /api/solve``.
        timeout_s: Maximum allowed solver wall-clock runtime in seconds.

    Returns:
        Dictionary combining ``run_id``, solver summary statistics (including any
        grid-cap or non-convergence warnings), stdout logs, and nodal fields.

    Raises:
        ValueError: If any user-supplied parameter fails validation.
        SolverTimeoutError: If the C++ binary exceeds ``timeout_s``.
        SolverExecutionError: If the C++ binary crashes or fails to write output.
    """
    if not isinstance(params, dict):
        raise ValueError("Request body must be a JSON object.")

    dim = _parse_positive_int("dim", params.get("dim", 2))
    if dim not in (2, 3):
        raise ValueError("Dimension must be 2 or 3.")

    geometry = str(params.get("geometry", "circle" if dim == 2 else "sphere"))
    element = str(params.get("element", "Q1" if dim == 2 else "H1"))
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

    req_nx = _parse_positive_int("nx", params.get("nx", 40 if dim == 2 else 12))
    req_ny = _parse_positive_int("ny", params.get("ny", req_nx))
    req_nz = _parse_positive_int("nz", params.get("nz", req_nx))

    min_n = 4
    max_n = 160 if dim == 2 else (16 if element == "H2" else 36)
    nx = max(min_n, min(req_nx, max_n))
    ny = max(min_n, min(req_ny, max_n))
    nz = max(min_n, min(req_nz, max_n))

    warnings: List[str] = []
    grid_capped = (nx != req_nx) or (ny != req_ny) or (dim == 3 and nz != req_nz)
    if grid_capped:
        label = f"2D" if dim == 2 else f"3D {element}"
        warnings.append(
            f"Grid resolution adjusted from {req_nx} to {nx} ({label} allowed range: {min_n} to {max_n})."
        )

    k1 = _parse_positive_float("k1", params.get("k1", 1.0))
    k2 = _parse_positive_float("k2", params.get("k2", 10.0))

    cx = max(-0.85, min(_parse_finite_float("cx", params.get("cx", 0.0)), 0.85))
    cy = max(-0.85, min(_parse_finite_float("cy", params.get("cy", 0.0)), 0.85))
    cz = max(-0.85, min(_parse_finite_float("cz", params.get("cz", 0.0)), 0.85))
    radius = _parse_positive_float("radius", params.get("radius", 0.5))
    if radius > 0.95:
        raise ValueError("radius must be <= 0.95 so the object fits inside [-1, 1].")
    angle = _parse_finite_float("angle", params.get("angle", 0.0))

    interface = str(params.get("interface", "sharp_gauss"))
    blending = str(params.get("blending", "arithmetic"))
    solver = str(params.get("solver", "cg"))
    precond = str(params.get("precond", "ssor"))
    bc = str(params.get("bc", "benchmark"))
    t_body = _parse_finite_float("t_body", params.get("t_body", 100.0))
    t_fluid = _parse_finite_float("t_fluid", params.get("t_fluid", 20.0))
    source = _parse_finite_float("source", params.get("source", 0.0))
    eps_factor = _parse_positive_float("eps_factor", params.get("eps_factor", 2.0 if dim == 2 else 1.5))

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

    wall_bcs_spec = ""
    pin_body = bool(params.get("pin_body", False))
    if bc == "custom":
        raw_walls = params.get("wall_bcs")
        if not isinstance(raw_walls, dict) or not raw_walls:
            raise ValueError("Custom boundary mode requires a wall_bcs dictionary.")
        wall_order = (
            ("west", "east", "south", "north")
            if dim == 2
            else ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
        )
        terms_bc: List[str] = []
        well_posed = pin_body
        for wname in wall_order:
            cfg = raw_walls.get(wname, {"type": "insulated", "value": 0.0, "h": 5.0})
            if not isinstance(cfg, dict):
                raise ValueError(f"Wall BC entry for {wname} must be an object.")
            wtype = str(cfg.get("type", "insulated"))
            if wtype not in ALLOWED_WALL_BC_TYPES:
                raise ValueError(f"Unsupported wall BC type for {wname}: {wtype}")
            wval = 0.0 if wtype == "insulated" else _parse_finite_float(f"{wname} value", cfg.get("value", 0.0))
            wh = _parse_positive_float(f"{wname} h", cfg.get("h", 5.0)) if wtype == "robin" else 5.0
            if wtype in ("dirichlet", "robin"):
                well_posed = True
            terms_bc.append(f"{wname}:{wtype}:{wval}:{wh}")
        if not well_posed:
            raise ValueError(
                "Custom wall BCs require at least one Dirichlet or Robin wall "
                "(or pinned object temperature) for a unique steady-state solution."
            )
        wall_bcs_spec = ";".join(terms_bc)

    csg_spec = ""
    if geometry == "custom_csg":
        parts = params.get("csg_parts", [])
        if not isinstance(parts, list) or not parts:
            raise ValueError("Custom Composite requires at least one shape part.")
        allowed_shapes = (ALLOWED_GEOMETRIES_2D if dim == 2 else ALLOWED_GEOMETRIES_3D) - {"custom_csg"}
        terms: List[str] = []
        for idx_p, part in enumerate(parts[:8]):
            if not isinstance(part, dict):
                raise ValueError("Each CSG part must be an object.")
            op = "base" if idx_p == 0 else str(part.get("op", "union"))
            shape = str(part.get("shape", "circle" if dim == 2 else "sphere"))
            if op not in ALLOWED_CSG_OPS:
                raise ValueError(f"Unsupported CSG op: {op}")
            if shape not in allowed_shapes:
                raise ValueError(f"Unsupported CSG shape: {shape}")
            px = max(-0.85, min(_parse_finite_float("csg cx", part.get("cx", 0.0)), 0.85))
            py = max(-0.85, min(_parse_finite_float("csg cy", part.get("cy", 0.0)), 0.85))
            pz = max(-0.85, min(_parse_finite_float("csg cz", part.get("cz", 0.0)), 0.85))
            pr = _parse_positive_float("csg radius", part.get("radius", 0.3))
            if pr > 0.95:
                raise ValueError("CSG part radius must be <= 0.95.")
            pang = _parse_finite_float("csg angle", part.get("angle", 0.0))
            terms.append(f"{op}:{shape}:{px}:{py}:{pz}:{pr}:{pang}")
        csg_spec = ";".join(terms)
        geometry = "circle" if dim == 2 else "sphere"

    WORK_DIR.mkdir(parents=True, exist_ok=True)
    run_id = uuid.uuid4().hex
    run_dir = Path(tempfile.mkdtemp(prefix=f"run_{run_id}_", dir=str(WORK_DIR)))
    out_prefix = run_dir / "result"
    summary_path = run_dir / "summary.json"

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
    if wall_bcs_spec:
        cmd.extend(["--wall-bcs", wall_bcs_spec])
    if bc == "custom" and pin_body:
        cmd.append("--pin-body")
    if dim == 3:
        cmd.extend(["--nz", str(nz)])

    try:
        proc = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=timeout_s,
            check=False,
        )
    except subprocess.TimeoutExpired as exc:
        shutil.rmtree(run_dir, ignore_errors=True)
        raise SolverTimeoutError(
            f"Solver timed out after {timeout_s} seconds."
        ) from exc
    except OSError as exc:
        shutil.rmtree(run_dir, ignore_errors=True)
        raise SolverExecutionError(f"Failed to launch solver binary: {exc}") from exc

    # Exit code 2 indicates the solver ran cleanly and wrote output but did not
    # converge to tolerance; expose the result with an explicit UI warning.
    non_converged = (proc.returncode == 2 and summary_path.is_file())
    if proc.returncode != 0 and not non_converged:
        shutil.rmtree(run_dir, ignore_errors=True)
        msg = proc.stderr.strip() or proc.stdout.strip() or f"Solver exited with code {proc.returncode}."
        raise SolverExecutionError(msg)

    if not summary_path.is_file():
        shutil.rmtree(run_dir, ignore_errors=True)
        raise SolverExecutionError("Solver completed without writing summary.json.")

    try:
        with summary_path.open("r", encoding="utf-8") as handle:
            summary = json.load(handle)
        fields = parse_field_csv(Path(summary["csv_path"]), dim)
    except Exception as exc:
        shutil.rmtree(run_dir, ignore_errors=True)
        raise SolverExecutionError(f"Failed to read solver outputs: {exc}") from exc

    if not summary.get("converged", True):
        res_val = summary.get("relative_residual", float("nan"))
        iters = summary.get("iterations", 0)
        warnings.append(
            f"Linear solver did not converge in {iters} iterations (relative residual = {res_val:.2e})."
        )

    summary["requested_nx"] = req_nx
    summary["used_nx"] = nx
    summary["grid_capped"] = grid_capped
    summary["warnings"] = warnings
    _register_run_dir(run_id, run_dir)

    return {
        "run_id": run_id,
        "summary": summary,
        "fields": fields,
        "stdout": proc.stdout,
    }


def make_handler(
    binary_override: Optional[str],
    allowed_origins: Optional[Set[str]] = None,
) -> type[http.server.BaseHTTPRequestHandler]:
    """Creates an HTTP request handler bound to the configured solver binary.

    Args:
        binary_override: Optional explicit binary path from CLI flags.
        allowed_origins: Whitelisted Origin headers permitted to call the API.

    Returns:
        Configured subclass of ``http.server.BaseHTTPRequestHandler``.
    """

    class GuiRequestHandler(http.server.BaseHTTPRequestHandler):
        """HTTP handler serving the minimalistic UI and hardened solver REST API."""

        def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
            """Suppresses verbose per-request stdout logs for a cleaner console."""
            return

        def _check_origin(self) -> bool:
            """Validates the HTTP Origin header to prevent cross-site local API abuse."""
            origin = self.headers.get("Origin")
            if origin is None:
                return True
            if allowed_origins is not None and origin in allowed_origins:
                return True
            host_header = self.headers.get("Host", "")
            if host_header and origin == f"http://{host_header}":
                return True
            self._send_json(403, {"error": f"Forbidden Origin header: {origin}"})
            return False

        def _send_json(self, code: int, payload: Dict[str, Any]) -> None:
            """Serializes and writes a UTF-8 JSON HTTP response.

            Args:
                code: HTTP status code (for example 200, 400, 403, 500, 504).
                payload: JSON-serializable dictionary payload.
            """
            body = json.dumps(payload).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def _send_file(self, filepath: Path, content_type: str, download_name: Optional[str] = None) -> None:
            """Streams a local file over HTTP with optional attachment headers.

            Args:
                filepath: Local file path to serve.
                content_type: MIME content-type header value.
                download_name: Optional filename for ``Content-Disposition``.
            """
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
            """Serves static frontend assets, solver status, and per-run file downloads."""
            parsed = urlparse(self.path)
            route = parsed.path
            query = parse_qs(parsed.query)
            run_id = query.get("run_id", [None])[0]

            if route in ("/", "/index.html"):
                self._send_file(STATIC_DIR / "index.html", "text/html; charset=utf-8")
            elif route == "/fem_engine.js":
                self._send_file(
                    STATIC_DIR / "fem_engine.js",
                    "application/javascript; charset=utf-8",
                )
            elif route == "/technical_report.pdf":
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
            elif route == "/api/status":
                if not self._check_origin():
                    return
                binary = find_solver_binary(binary_override)
                self._send_json(200, {
                    "binary_found": binary is not None,
                    "binary_path": str(binary) if binary else None,
                })
            elif route == "/api/download/vtk":
                if not self._check_origin():
                    return
                run_dir = _lookup_run_dir(run_id)
                if run_dir is None:
                    self._send_json(404, {"error": "No simulation result available to download."})
                    return
                self._send_file(
                    run_dir / "result.vtk",
                    "application/octet-stream",
                    "ibm_thermal_result.vtk",
                )
            elif route == "/api/download/csv":
                if not self._check_origin():
                    return
                run_dir = _lookup_run_dir(run_id)
                if run_dir is None:
                    self._send_json(404, {"error": "No simulation result available to download."})
                    return
                self._send_file(
                    run_dir / "result.csv",
                    "text/csv; charset=utf-8",
                    "ibm_thermal_result.csv",
                )
            else:
                self._send_json(404, {"error": "Endpoint not found."})

        def do_POST(self) -> None:  # noqa: N802
            """Executes a 2D or 3D thermal Poisson solve from JSON parameters."""
            route = urlparse(self.path).path
            if route != "/api/solve":
                self._send_json(404, {"error": "Endpoint not found."})
                return

            if not self._check_origin():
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
                if length < 0 or length > 1_000_000:
                    raise ValueError("Invalid Content-Length header.")
                raw = self.rfile.read(length).decode("utf-8")
                params = json.loads(raw) if raw else {}
                result = run_simulation(binary, params)
                self._send_json(200, result)
            except (ValueError, json.JSONDecodeError) as exc:
                self._send_json(400, {"error": str(exc)})
            except SolverTimeoutError as exc:
                self._send_json(504, {"error": str(exc)})
            except SolverExecutionError as exc:
                self._send_json(500, {"error": str(exc)})
            except Exception as exc:  # pylint: disable=broad-except
                self._send_json(500, {"error": f"Internal server error: {exc}"})

    return GuiRequestHandler


def main() -> None:
    """CLI entry point launching the local Poisson Solver Web GUI."""
    parser = argparse.ArgumentParser(
        description="Launch the Poisson Solver 2D/3D Local Web Workbench."
    )
    parser.add_argument("--host", default="127.0.0.1", help="Bind host (default: 127.0.0.1)")
    parser.add_argument("--port", type=int, default=8050, help="Bind port (default: 8050)")
    parser.add_argument("--binary", default=None, help="Explicit path to ibm_thermal_cli binary")
    parser.add_argument("--no-browser", action="store_true", help="Do not auto-open the web browser")
    args = parser.parse_args()

    binary = find_solver_binary(args.binary)
    url = f"http://{args.host}:{args.port}"
    allowed_origins = {
        f"http://{args.host}:{args.port}",
        f"http://127.0.0.1:{args.port}",
        f"http://localhost:{args.port}",
    }
    print("============================================================")
    print(" Poisson Solver - 2D & 3D Immersed Boundary FEM Workbench")
    print("============================================================")
    print(f" URL    : {url}")
    print(f" Solver : {binary if binary else 'NOT FOUND (build with build.ps1 or CMake)'}")
    print(" Press Ctrl+C to stop.")
    print("============================================================")

    server = http.server.ThreadingHTTPServer(
        (args.host, args.port), make_handler(args.binary, allowed_origins)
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
