"""Lightweight stdlib HTTP server for the standalone TGS-Planner .tgs surface viewer."""
from __future__ import annotations

import json
import mimetypes
import threading
import webbrowser
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Optional
from urllib.parse import urlparse

import numpy as np


def _find_viewer_html() -> Path:
    root = Path(__file__).resolve().parents[2]
    cand = root / "tools" / "tgs_viewer" / "index.html"
    if cand.is_file():
        return cand
    raise FileNotFoundError(f"Standalone TGS viewer HTML not found at {cand}")


def serve_viewer(
    map_path: Optional[str] = None,
    *,
    trajectory_path: Optional[str] = None,
    route_path: Optional[str] = None,
    host: str = "127.0.0.1",
    port: int = 8765,
    open_browser: bool = True,
) -> int:
    html_path = _find_viewer_html()
    html_bytes = html_path.read_bytes()

    map_file = Path(map_path).resolve() if map_path else None
    if map_file is not None and not map_file.is_file():
        raise FileNotFoundError(f"Map file not found: {map_file}")

    traj_file = Path(trajectory_path).resolve() if trajectory_path else None
    if traj_file is not None and not traj_file.is_file():
        raise FileNotFoundError(f"Trajectory file not found: {traj_file}")

    route_file = Path(route_path).resolve() if route_path else None
    if route_file is not None and not route_file.is_file():
        raise FileNotFoundError(f"Route file not found: {route_file}")

    planner = None
    planner_lock = threading.Lock()
    if map_file is not None:
        try:
            from .core import TgsPlanner

            planner = TgsPlanner(str(map_file), prewarm=True)
        except Exception as exc:
            print(f"[tgs_viewer] C++ planner unavailable (view/edit mode still active): {exc}")

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, fmt, *args):
            return

        def _send(self, code: int, content_type: str, body: bytes):
            self.send_response(code)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def _send_json(self, code: int, payload: dict):
            self._send(code, "application/json; charset=utf-8", json.dumps(payload).encode("utf-8"))

        def do_GET(self):
            path = urlparse(self.path).path
            if path in ("/", "/index.html"):
                self._send(HTTPStatus.OK, "text/html; charset=utf-8", html_bytes)
                return
            if path == "/api/meta":
                self._send_json(HTTPStatus.OK, {
                    "map_name": map_file.name if map_file else None,
                    "has_trajectory": traj_file is not None,
                    "has_route": route_file is not None,
                    "planner": planner is not None,
                })
                return
            if path == "/api/map.tgs" and map_file is not None:
                self._send(HTTPStatus.OK, "application/octet-stream", map_file.read_bytes())
                return
            if path == "/api/trajectory" and traj_file is not None:
                self._send(HTTPStatus.OK, "text/plain; charset=utf-8", traj_file.read_bytes())
                return
            if path == "/api/route.json" and route_file is not None:
                self._send(HTTPStatus.OK, "application/json; charset=utf-8", route_file.read_bytes())
                return
            self._send(HTTPStatus.NOT_FOUND, "text/plain; charset=utf-8", b"Not Found")

        def do_POST(self):
            path = urlparse(self.path).path
            if path != "/api/plan":
                self._send_json(HTTPStatus.NOT_FOUND, {"error": "Not Found"})
                return
            if planner is None:
                self._send_json(HTTPStatus.BAD_REQUEST, {"error": "C++ planner not loaded"})
                return
            try:
                length = int(self.headers.get("Content-Length", "0"))
                req = json.loads(self.rfile.read(length).decode("utf-8"))
                start = np.asarray(req["start"], dtype=np.float64).reshape(3)
                goal = np.asarray(req["goal"], dtype=np.float64).reshape(3)
                from .core import PlanningPolicy

                pol = PlanningPolicy(
                    robot_radius=float(req.get("robot_radius", 0.30)),
                    height_tolerance=float(req.get("height_tolerance", 0.16)),
                    boundary_range=float(req.get("boundary_range", 0.70)),
                    boundary_weight=float(req.get("boundary_weight", 3.0)),
                    time_budget_ms=float(req.get("time_budget_ms", 3500.0)),
                )
                with planner_lock:
                    ok_s, s_res, _ = planner.resolve_goal(start, max_snap_z=0.25, policy=pol)
                    ok_g, g_res, _ = planner.resolve_goal(goal, max_snap_z=0.25, policy=pol)
                    diag = planner.diagnose(s_res if ok_s else start, g_res if ok_g else goal, pol)
                route_list = diag.route.tolist() if diag.ok and len(diag.route) >= 2 else []
                length_m = (
                    float(np.linalg.norm(np.diff(diag.route, axis=0), axis=1).sum())
                    if diag.ok and len(diag.route) >= 2
                    else 0.0
                )
                self._send_json(HTTPStatus.OK, {
                    "ok": bool(diag.ok),
                    "status": diag.status,
                    "start_status": diag.start_status,
                    "goal_status": diag.goal_status,
                    "plan_ms": round(float(diag.plan_ms), 2),
                    "radius": pol.robot_radius,
                    "length_m": round(length_m, 3),
                    "route": route_list,
                })
            except Exception as exc:
                self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})

    server = ThreadingHTTPServer((host, port), Handler)
    actual_port = server.server_address[1]
    url = f"http://{host}:{actual_port}/"
    print(f"TGS Viewer running at {url}  (Ctrl+C to stop)", flush=True)
    if map_file:
        print(f"  Map        : {map_file}", flush=True)
    if traj_file:
        print(f"  Trajectory : {traj_file}", flush=True)
    if route_file:
        print(f"  Route      : {route_file}", flush=True)
    print(f"  C++ Planner: {'enabled' if planner is not None else 'offline view/edit only'}", flush=True)

    if open_browser:
        threading.Timer(0.35, lambda: webbrowser.open(url)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
    return 0
