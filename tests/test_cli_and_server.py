#!/usr/bin/env python3
"""End-to-end CLI and hardened local GUI server verification tests."""

from __future__ import annotations

import http.client
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import threading
from typing import Any, Dict

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "gui"))
import server as gui_server  # noqa: E402


def run_cli(binary: Path, args: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [str(binary), *args],
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )


def test_cli_end_to_end(binary: Path) -> None:
    with tempfile.TemporaryDirectory(prefix="ibm_cli_e2e_") as tmp:
        tmp_path = Path(tmp)

        # 1. Valid 2D default solve -> exit 0, creates CSV, VTK, JSON summary.
        prefix_2d = tmp_path / "case2d"
        summary_2d = tmp_path / "summary2d.json"
        proc = run_cli(
            binary,
            [
                "--dim", "2",
                "--element", "Q1",
                "--interface", "sharp_gauss",
                "--nx", "16",
                "--output", str(prefix_2d),
                "--json-summary", str(summary_2d),
            ],
        )
        assert proc.returncode == 0, f"Expected exit 0, got {proc.returncode}: {proc.stderr}"
        assert (tmp_path / "case2d.csv").is_file(), "Missing 2D CSV output"
        assert (tmp_path / "case2d.vtk").is_file(), "Missing 2D VTK output"
        assert summary_2d.is_file(), "Missing 2D JSON summary"
        data = json.loads(summary_2d.read_text(encoding="utf-8"))
        assert data["converged"] is True
        assert data["element"] == "Q1"
        assert data["relative_l2_error"] is not None and data["relative_l2_error"] < 0.05

        # 2. Valid 3D solve -> exit 0.
        prefix_3d = tmp_path / "case3d"
        proc3 = run_cli(
            binary,
            ["--dim", "3", "--element", "H1", "--nx", "6", "--output", str(prefix_3d)],
        )
        assert proc3.returncode == 0, f"3D CLI failed: {proc3.stderr}"
        assert (tmp_path / "case3d.csv").is_file()
        assert (tmp_path / "case3d.vtk").is_file()

        # 3. Non-convergence returns non-zero exit code (2) and records converged=false.
        prefix_nc = tmp_path / "nonconv"
        summary_nc = tmp_path / "nonconv.json"
        proc_nc = run_cli(
            binary,
            [
                "--dim", "2",
                "--nx", "20",
                "--max-iters", "1",
                "--tol", "1e-14",
                "--output", str(prefix_nc),
                "--json-summary", str(summary_nc),
            ],
        )
        assert proc_nc.returncode != 0, "Expected non-zero exit code on non-convergence"
        nc_data = json.loads(summary_nc.read_text(encoding="utf-8"))
        assert nc_data["converged"] is False

        # 4. Reject NaN, Inf, zero/negative radius and eps-factor.
        bad_cases = [
            ["--k1", "nan"],
            ["--k2", "inf"],
            ["--radius", "0"],
            ["--radius", "-0.25"],
            ["--eps-factor", "0"],
            ["--eps-factor", "-1.5"],
            ["--cx", "nan"],
            ["--tol", "0"],
        ]
        for flags in bad_cases:
            bad = run_cli(binary, [*flags, "--output", str(tmp_path / "bad")])
            assert bad.returncode != 0, f"CLI should have rejected {flags}"

        # 5. Custom per-wall BCs in 2D and 3D (plus rejection of pure-Neumann).
        prefix_cust = tmp_path / "custom2d"
        proc_cust = run_cli(
            binary,
            [
                "--dim", "2",
                "--nx", "12",
                "--bc", "custom",
                "--wall-bcs", "west:dirichlet:80:0;east:robin:20:4;south:neumann:-5:0;north:insulated:0:0",
                "--output", str(prefix_cust),
            ],
        )
        assert proc_cust.returncode == 0, f"Custom 2D wall BCs failed: {proc_cust.stderr}"

        bad_neumann = run_cli(
            binary,
            [
                "--dim", "2",
                "--nx", "8",
                "--bc", "custom",
                "--wall-bcs", "west:insulated:0:0;east:insulated:0:0;south:insulated:0:0;north:insulated:0:0",
                "--output", str(tmp_path / "bad_neumann"),
            ],
        )
        assert bad_neumann.returncode != 0, "Pure-Neumann custom BCs without anchor should be rejected"


def test_hardened_server(binary: Path) -> None:
    import http.server

    handler_cls = gui_server.make_handler(str(binary), allowed_origins=None)
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler_cls)
    port = srv.server_address[1]
    thread = threading.Thread(target=srv.serve_forever, daemon=True)
    thread.start()

    def post_json(payload: Dict[str, Any], origin: str | None = None) -> tuple[int, Dict[str, Any]]:
        conn = http.client.HTTPConnection("127.0.0.1", port, timeout=30)
        headers = {"Content-Type": "application/json"}
        if origin is not None:
            headers["Origin"] = origin
        conn.request("POST", "/api/solve", body=json.dumps(payload).encode("utf-8"), headers=headers)
        resp = conn.getresponse()
        body = json.loads(resp.read().decode("utf-8"))
        conn.close()
        return resp.status, body

    try:
        # 1. Cross-origin request is rejected with 403.
        status, _ = post_json({"dim": 2, "nx": 8}, origin="https://evil.example")
        assert status == 403, f"Expected 403 for forged Origin, got {status}"

        # 2. Same-origin valid solve succeeds, returns unique run_id, and flags capped grid.
        status1, body1 = post_json(
            {"dim": 2, "nx": 10, "element": "Q1", "interface": "sharp_gauss"},
            origin=f"http://127.0.0.1:{port}",
        )
        assert status1 == 200 and body1["run_id"], f"Expected 200, got {status1}: {body1}"

        status2, body2 = post_json(
            {"dim": 2, "nx": 2, "element": "Q1", "interface": "sharp_gauss"},
            origin=f"http://127.0.0.1:{port}",
        )
        assert status2 == 200
        assert body2["run_id"] != body1["run_id"], "Each run must get its own isolated run_id"
        assert body2["summary"]["grid_capped"] is True
        assert body2["summary"]["used_nx"] == 4
        assert len(body2["summary"]["warnings"]) >= 1

        # 2b. Custom per-wall BCs through /api/solve succeed, while pure-Neumann returns 400.
        st_cust, body_cust = post_json(
            {
                "dim": 2,
                "nx": 10,
                "element": "Q1",
                "bc": "custom",
                "pin_body": False,
                "wall_bcs": {
                    "west": {"type": "dirichlet", "value": 90.0, "h": 5.0},
                    "east": {"type": "robin", "value": 20.0, "h": 4.0},
                    "south": {"type": "neumann", "value": -5.0, "h": 5.0},
                    "north": {"type": "insulated", "value": 0.0, "h": 5.0},
                },
            },
            origin=f"http://127.0.0.1:{port}",
        )
        assert st_cust == 200 and body_cust["summary"]["converged"] is True, f"Custom BC API failed: {body_cust}"

        st_sing, _ = post_json(
            {
                "dim": 2,
                "nx": 8,
                "bc": "custom",
                "pin_body": False,
                "wall_bcs": {
                    "west": {"type": "insulated"},
                    "east": {"type": "insulated"},
                    "south": {"type": "insulated"},
                    "north": {"type": "insulated"},
                },
            },
            origin=f"http://127.0.0.1:{port}",
        )
        assert st_sing == 400, f"Expected 400 for pure-Neumann custom BCs, got {st_sing}"

        # 3. Invalid parameters (NaN / negative radius / zero eps_factor) return 400.
        for bad_payload in [
            {"dim": 2, "radius": -0.5},
            {"dim": 2, "eps_factor": 0.0},
            {"dim": 2, "k1": "nan"},
        ]:
            st_bad, _ = post_json(bad_payload, origin=f"http://127.0.0.1:{port}")
            assert st_bad == 400, f"Expected 400 for {bad_payload}, got {st_bad}"

        # 4. Solver crash returns 500, timeout returns 504 (not 400).
        orig_run = gui_server.run_simulation

        def fake_crash(*_a: Any, **_kw: Any) -> Dict[str, Any]:
            raise gui_server.SolverExecutionError("simulated crash")

        def fake_timeout(*_a: Any, **_kw: Any) -> Dict[str, Any]:
            raise gui_server.SolverTimeoutError("simulated timeout")

        try:
            gui_server.run_simulation = fake_crash
            st_500, _ = post_json({"dim": 2, "nx": 8}, origin=f"http://127.0.0.1:{port}")
            assert st_500 == 500, f"Expected 500 on solver crash, got {st_500}"

            gui_server.run_simulation = fake_timeout
            st_504, _ = post_json({"dim": 2, "nx": 8}, origin=f"http://127.0.0.1:{port}")
            assert st_504 == 504, f"Expected 504 on solver timeout, got {st_504}"
        finally:
            gui_server.run_simulation = orig_run
    finally:
        srv.shutdown()
        srv.server_close()


def main() -> int:
    if len(sys.argv) < 2:
        print("Usage: test_cli_and_server.py <path-to-ibm_thermal_cli>", file=sys.stderr)
        return 1
    binary = Path(sys.argv[1]).resolve()
    if not binary.is_file():
        print(f"CLI binary not found: {binary}", file=sys.stderr)
        return 1

    test_cli_end_to_end(binary)
    test_hardened_server(binary)
    print("CLI end-to-end and hardened server tests PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
