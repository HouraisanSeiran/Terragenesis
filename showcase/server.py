"""Terrain showcase: generate a world map, pick a window on it, look at the result (styled / plain / 3-D).

A small local web page over the two command-line entries of this repository:

- world map: ``python -m terrain_pipeline.world_map`` (10,000 km frame; ``quick`` = land and sea on 50 km
  cells, ``full`` = plus coarse mountain heights on 20 km cells and the planning-layer climate);
- window: ``python -m terrain_pipeline.mountain_region`` for a 300 / 600 / 1000 km window picked on the map,
  with the map's land band, so the window shows the same coast as the map.

Both run as child processes through ``flash_runner.py``, which can override a few generation constants
(``params.json``). With every parameter at its default the output is byte for byte the plain command's.
After a job, ``render/`` draws the styled picture (display only, the data are not changed).

Start (repository root, after ``pip install -r requirements.txt -r showcase/requirements.txt``)::

    python showcase/server.py                    # http://127.0.0.1:8770
    python showcase/server.py --port 9000 --host 0.0.0.0 --out D:/maps

Results go to ``showcase-output/<job id>/`` (or ``--out``). One job runs at a time.
"""
from __future__ import annotations

import argparse
import json
import os
import secrets
import subprocess
import sys
import threading
import time
import webbrowser
from pathlib import Path
from typing import Literal

import numpy as np
from fastapi import FastAPI, HTTPException, Query
from fastapi.responses import FileResponse, JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, ConfigDict, Field, model_validator

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
RENDER = HERE / "render"
RUNNER = HERE / "flash_runner.py"
SPEC = json.loads((HERE / "params.json").read_text(encoding="utf-8"))
PARAMS = {p["id"]: p for p in SPEC["params"]}

SPACING_M = 960.0                   # window corners snap to the 960 m lattice
REGION_SIZES_KM = (300, 600, 1000)
REGION_ESTIMATE_S = {300: 60, 600: 170, 1000: 420}     # terrain + styled picture, 8-core laptop
# Two world-map levels. A coarser grid than 20 km is not faster: the time goes into the plate network of the
# whole frame.
LEVELS = {                          # first = default: a quick map has no mountains to click on
    "full": dict(seconds=300),
    "quick": dict(seconds=50),
}
DEFAULT_SEED = 20260903
NPZ = {"world": "world-map.npz", "region": "mountain-region.npz"}
RESULTS = {"world": "world-map.json", "region": "mountain-region.json"}
IMAGES = {"world": "world-map.png", "region": "mountain-region.png"}
STYLED = {"world": "world-map-styled.png", "region": "mountain-region-styled.png"}
STYLE_WIDTH = {"world": 2000, "region": 1300}     # px; the world picture is 5 km per px on the 10,000 km frame
WORLD_RIVERS = 10                                  # river systems drawn on the world map (like an atlas)
STYLE_TIMEOUT_S = 600
HEIGHTMAP_MAX = 512


class Refused(Exception):
    def __init__(self, status, detail):
        super().__init__(detail)
        self.status, self.detail = status, detail


def _check_params(values, kind):
    """Keep known parameters that apply to ``kind`` and differ from the default; reject out-of-range values."""
    out = {}
    for pid, value in (values or {}).items():
        spec = PARAMS.get(pid)
        if spec is None:
            raise ValueError(f"unknown parameter {pid}")
        if kind not in spec["applies"]:
            continue
        if spec.get("kind") == "bool":
            value = bool(value)
        elif spec.get("kind") == "choice":
            if value not in [c[0] for c in spec["choices"]]:
                raise ValueError(f"{pid} must be one of {[c[0] for c in spec['choices']]}")
        else:
            value = float(value)
            if not spec["min"] <= value <= spec["max"]:
                raise ValueError(f"{pid} must lie in {spec['min']}..{spec['max']}")
        if value != spec["default"]:
            out[pid] = value
    return out


class WorldRequest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    seed: int = Field(DEFAULT_SEED, ge=0, le=2**63 - 1)
    level: Literal["quick", "full"] = "full"
    land_low: float = Field(0.30, gt=0, lt=1)
    land_high: float = Field(0.40, gt=0, lt=1)
    params: dict = Field(default_factory=dict)

    @model_validator(mode="after")
    def _check(self):
        if self.land_low > self.land_high:
            raise ValueError("the lower land fraction is above the upper one")
        self.params = _check_params(self.params, "world")
        return self


class RegionRequest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    world_job_id: str = Field(min_length=1, max_length=64)
    origin_x_m: float
    origin_z_m: float
    size_km: int = 600
    params: dict = Field(default_factory=dict)

    @model_validator(mode="after")
    def _check(self):
        if self.size_km not in REGION_SIZES_KM:
            raise ValueError(f"window size must be one of {REGION_SIZES_KM} km")
        self.params = _check_params(self.params, "region")
        return self


def _now():
    return time.strftime("%Y-%m-%dT%H:%M:%S")


def _kill_tree(proc):
    if proc is None or proc.poll() is not None:
        return
    if sys.platform == "win32":
        subprocess.run(["taskkill", "/PID", str(proc.pid), "/T", "/F"], capture_output=True,
                       creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    else:
        proc.kill()


class Jobs:
    """Job queue (one at a time), stored as ``<out>/<job id>/job.json`` so the history survives a restart."""

    def __init__(self, out, python=None):
        self.jobs_dir = Path(out)
        self.python = Path(python or sys.executable)
        self._lock = threading.RLock()
        self._jobs, self._active, self._proc, self._cancel = {}, None, None, set()
        if self.jobs_dir.is_dir():
            for f in self.jobs_dir.glob("*/job.json"):
                try:
                    job = json.loads(f.read_text(encoding="utf-8"))
                except (OSError, ValueError):
                    continue
                if job.get("status") in ("queued", "running"):
                    job["status"] = "interrupted"
                self._jobs[job["id"]] = job

    # ------------------------------------------------------------------ state
    def _save(self, job):
        d = self.jobs_dir / job["id"]
        d.mkdir(parents=True, exist_ok=True)
        tmp = d / "job.json.tmp"
        tmp.write_text(json.dumps(job, ensure_ascii=False, indent=2), encoding="utf-8")
        tmp.replace(d / "job.json")

    def _public(self, job):
        out = {k: v for k, v in job.items() if k != "argv"}
        # The terrain is done but the styled picture is still being drawn: keep the page waiting.
        if out.get("status") == "succeeded" and "styled" not in job and self._active == job["id"]:
            out.update(status="running", phase="styling")
        return out

    def options(self):
        problems = []
        if not (REPO / "terrain_pipeline" / "world_map.py").is_file():
            problems.append(f"terrain_pipeline/world_map.py not found under {REPO}")
        if not self.python.is_file():
            problems.append(f"Python not found: {self.python}")
        return dict(ready=not problems, problems=problems, busy=self._active is not None, spec=SPEC,
                    levels=[dict(id=k, seconds=v["seconds"]) for k, v in LEVELS.items()],
                    region_sizes_km=list(REGION_SIZES_KM),
                    region_seconds={str(k): v for k, v in REGION_ESTIMATE_S.items()},
                    defaults=dict(seed=DEFAULT_SEED, level="full", land_low=0.30, land_high=0.40))

    def list(self):
        with self._lock:
            jobs = sorted(self._jobs.values(), key=lambda j: j["created"], reverse=True)
            return [self._public(j) for j in jobs[:40]]

    def view(self, jid):
        with self._lock:
            job = self._jobs.get(jid)
            if job is None:
                raise Refused(404, "no such job")
            out = self._public(job)
        log = self.jobs_dir / jid / "log.txt"
        out["log_tail"] = log.read_text(encoding="utf-8", errors="replace").splitlines()[-30:] if log.is_file() else []
        return out

    def _succeeded(self, jid):
        with self._lock:
            job = self._jobs.get(jid)
        if job is None or job.get("status") != "succeeded":
            raise Refused(404, "the job has not finished")
        return job

    def image_path(self, jid, style="soft"):
        job = self._succeeded(jid)
        d = self.jobs_dir / jid
        if style != "plain" and (job.get("styled") or {}).get("ok") and (d / STYLED[job["kind"]]).is_file():
            return d / STYLED[job["kind"]]
        if not (d / IMAGES[job["kind"]]).is_file():
            raise Refused(404, "image not found")
        return d / IMAGES[job["kind"]]

    def texture_path(self, jid):
        return self.image_path(jid, "soft")

    def heightmap(self, jid, limit=HEIGHTMAP_MAX):
        """Block-mean heights (sea 0) on at most ``limit`` cells per side, row 0 = north."""
        job = self._succeeded(jid)
        d = np.load(self.jobs_dir / jid / NPZ[job["kind"]])
        land = d["land"].astype(bool)
        if job["kind"] == "region":
            h = np.where(land, np.maximum(d["bed_m"].astype(np.float64), 0), 0)
        elif "height_m" in d.files:
            h = np.where(land, np.maximum(d["height_m"].astype(np.float64), 0), 0)
        else:
            h = np.where(land, 150.0, 0.0)           # quick map: land and sea only
        spacing = float(d["spacing_m"])
        k = max(1, int(np.ceil(max(h.shape) / limit)))
        rows, cols = h.shape[0] // k, h.shape[1] // k
        h = h[:rows * k, :cols * k].reshape(rows, k, cols, k).mean(axis=(1, 3)).astype("<f4")
        return h, spacing * k

    # ------------------------------------------------------------------ submit
    def submit_world(self, req: WorldRequest):
        argv = [str(RUNNER), "world", "--", "--seed", str(req.seed), "--level", req.level,
                "--land-band", repr(req.land_low), repr(req.land_high), "--png"]
        params = dict(seed=req.seed, level=req.level, land_low=req.land_low, land_high=req.land_high,
                      overrides=req.params)
        return self._start("world", params, argv, LEVELS[req.level]["seconds"])

    def submit_region(self, req: RegionRequest):
        with self._lock:
            world = self._jobs.get(req.world_job_id)
        if world is None or world.get("kind") != "world" or world.get("status") != "succeeded":
            raise Refused(422, "pick a finished world map first")
        result = world.get("result") or {}
        x0, z0, side = result["frame_m"]
        size_m = req.size_km * 1000.0
        ox = round(req.origin_x_m / SPACING_M) * SPACING_M
        oz = round(req.origin_z_m / SPACING_M) * SPACING_M
        if not (x0 <= ox and ox + size_m <= x0 + side and z0 <= oz and oz + size_m <= z0 + side):
            raise Refused(422, "the window is outside the world map")
        # Plate parameters come from the world map, so the window shows the map's mountain belts.
        world_overrides = {k: v for k, v in (world["params"].get("overrides") or {}).items()
                           if "region" in PARAMS[k]["applies"]}
        overrides = {**world_overrides, **req.params}
        seed = world["params"]["seed"]
        argv = [str(RUNNER), "region", "--", "--seed", str(seed), "--origin-x-m", repr(ox), "--origin-z-m", repr(oz),
                "--size-km", str(req.size_km), "--png", *result["land_policy_args"]]
        if overrides.get("flow_erosion") is False:
            argv.append(PARAMS["flow_erosion"]["flag_off"])
        params = dict(world_job_id=req.world_job_id, seed=seed, origin_x_m=ox, origin_z_m=oz, size_km=req.size_km,
                      land_band=result.get("band"), overrides=overrides)
        return self._start("region", params, argv, REGION_ESTIMATE_S[req.size_km])

    def _start(self, kind, params, argv, estimate_s):
        problems = self.options()["problems"]
        if problems:
            raise Refused(503, "; ".join(problems))
        with self._lock:
            if self._active is not None:
                raise Refused(409, "another job is running; wait for it or cancel it")
            jid = time.strftime("%Y%m%d-%H%M%S-") + secrets.token_hex(3)
            out = self.jobs_dir / jid
            job = dict(id=jid, kind=kind, status="queued", params=params, created=_now(), started=None,
                       finished=None, estimate_s=estimate_s, result=None, error=None,
                       argv=[str(self.python), *argv, "--out", str(out)])
            self._jobs[jid] = job
            self._active = jid
            self._save(job)
        threading.Thread(target=self._run, args=(jid,), daemon=True).start()
        return self._public(job)

    def cancel(self, jid):
        with self._lock:
            job = self._jobs.get(jid)
            if job is None:
                raise Refused(404, "no such job")
            if job["status"] not in ("queued", "running"):
                return self._public(job)
            self._cancel.add(jid)
            proc = self._proc if self._active == jid else None
        _kill_tree(proc)
        return self._public(job)

    # ------------------------------------------------------------------ run
    def _run(self, jid):
        with self._lock:
            job = self._jobs[jid]
            job.update(status="running", started=_now())
            self._save(job)
        d = self.jobs_dir / jid
        started = time.perf_counter()
        try:
            with open(d / "log.txt", "w", encoding="utf-8") as log:
                log.write("$ " + " ".join(job["argv"]) + "\n")
                log.flush()
                rc = self._run_terrain(jid, job["argv"], log)
            if jid in self._cancel:
                job.update(status="cancelled")
            elif rc != 0:
                lines = [x for x in (d / "log.txt").read_text(encoding="utf-8", errors="replace").splitlines()
                         if x.strip()]
                job.update(status="failed", error=f"exit code {rc}: {lines[-1] if lines else ''}")
            else:
                job.update(status="succeeded", result=json.loads((d / RESULTS[job["kind"]]).read_text(encoding="utf-8")))
                job["styled"] = self._style(job, d)
        except Exception as error:  # noqa: BLE001 - recorded on the job; the page shows it
            job.update(status="failed", error=f"{type(error).__name__}: {error}")
        finally:
            with self._lock:
                job.update(finished=_now(), seconds=round(time.perf_counter() - started, 1))
                self._save(job)
                self._active, self._proc = None, None
                self._cancel.discard(jid)

    def _env(self, extra=None):
        return {**os.environ, "PYTHONIOENCODING": "utf-8", "PYTHONUTF8": "1", **(extra or {})}

    def _run_terrain(self, jid, argv, log):
        with self._lock:
            overrides = dict(self._jobs[jid]["params"].get("overrides") or {})
        constants = {k: v for k, v in overrides.items()
                     if not PARAMS[k].get("render") and PARAMS[k].get("kind") not in ("bool", "choice")}
        flags = getattr(subprocess, "CREATE_NO_WINDOW", 0) | getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0)
        proc = subprocess.Popen(argv, cwd=str(REPO), stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                creationflags=flags,
                                env=self._env({"TERRAIN_SHOWCASE_PARAMS": json.dumps(constants)}))
        with self._lock:
            self._proc = proc
            cancelled = jid in self._cancel
        if cancelled:
            _kill_tree(proc)
        return proc.wait()

    def _style(self, job, d):
        """Draw the styled picture next to the plain one. Never raises: the outcome is stored on the job."""
        t0 = time.perf_counter()
        kind, out = job["kind"], d / STYLED[job["kind"]]
        seed = str(job["params"].get("seed", DEFAULT_SEED))
        if kind == "world":
            extras = d / "world-extras.npz"
            if extras.is_file():
                argv = [str(RENDER / "style_world_satellite.py"), str(d / NPZ[kind]), str(extras), str(out),
                        "--width", str(STYLE_WIDTH[kind]), "--rivers", str(WORLD_RIVERS), "--seed", seed]
            else:
                argv = [str(RENDER / "style_world.py"), str(d / NPZ[kind]), str(out), "--width", "1500"]
        else:
            season = (job["params"].get("overrides") or {}).get("season", PARAMS["season"]["default"])
            argv = [str(RENDER / "render_region.py"), str(d / NPZ[kind]), str(out),
                    "--width", str(STYLE_WIDTH[kind]), "--season", season, "--seed", seed]
        try:
            with open(d / "log.txt", "a", encoding="utf-8") as log:
                log.write(f"\n[style] {kind} -> {out.name}\n")
                log.flush()
                proc = subprocess.run([str(self.python), *argv], cwd=str(REPO), stdout=log, stderr=subprocess.STDOUT,
                                      stdin=subprocess.DEVNULL, env=self._env(), timeout=STYLE_TIMEOUT_S,
                                      creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            return dict(ok=proc.returncode == 0 and out.is_file(), seconds=round(time.perf_counter() - t0, 1))
        except Exception as error:  # noqa: BLE001 - the plain map is still good
            return dict(ok=False, error=f"{type(error).__name__}: {error}", seconds=round(time.perf_counter() - t0, 1))


def create_app(jobs: Jobs) -> FastAPI:
    app = FastAPI(title="Terragenesis showcase")

    def guarded(fn, *args):
        try:
            return fn(*args)
        except Refused as error:
            return JSONResponse({"detail": error.detail}, status_code=error.status)

    @app.get("/api/options")
    def options():
        return jobs.options()

    @app.post("/api/world")
    def submit_world(req: WorldRequest):
        return guarded(jobs.submit_world, req)

    @app.post("/api/region")
    def submit_region(req: RegionRequest):
        return guarded(jobs.submit_region, req)

    @app.get("/api/jobs")
    def list_jobs():
        return jobs.list()

    @app.get("/api/jobs/{jid}")
    def job(jid: str):
        return guarded(jobs.view, jid)

    @app.post("/api/jobs/{jid}/cancel")
    def cancel(jid: str):
        return guarded(jobs.cancel, jid)

    @app.get("/api/jobs/{jid}/image")
    def image(jid: str, style: Literal["soft", "plain"] = "soft"):
        try:
            return FileResponse(jobs.image_path(jid, style), headers={"Cache-Control": "no-cache"})
        except Refused as error:
            return JSONResponse({"detail": error.detail}, status_code=error.status)

    @app.get("/api/jobs/{jid}/texture")
    def texture(jid: str):
        try:
            return FileResponse(jobs.texture_path(jid), headers={"Cache-Control": "no-cache"})
        except Refused as error:
            return JSONResponse({"detail": error.detail}, status_code=error.status)

    @app.get("/api/jobs/{jid}/heightmap")
    def heightmap(jid: str, limit: int = Query(HEIGHTMAP_MAX, ge=32, le=1024)):
        try:
            h, spacing = jobs.heightmap(jid, limit)
        except Refused as error:
            return JSONResponse({"detail": error.detail}, status_code=error.status)
        except (OSError, KeyError, ValueError) as error:
            raise HTTPException(500, f"cannot read heights: {error}")
        headers = {"X-Rows": str(h.shape[0]), "X-Cols": str(h.shape[1]), "X-Spacing-M": repr(spacing),
                   "X-Max-M": repr(float(h.max())),
                   "Access-Control-Expose-Headers": "X-Rows, X-Cols, X-Spacing-M, X-Max-M"}
        return Response(h.tobytes(), media_type="application/octet-stream", headers=headers)

    app.mount("/", StaticFiles(directory=str(HERE / "static"), html=True), name="static")
    return app


def main():
    import uvicorn
    ap = argparse.ArgumentParser(description="Terragenesis terrain showcase (local web page)")
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8770)
    ap.add_argument("--out", type=Path, default=REPO / "showcase-output", help="folder for the generated maps")
    ap.add_argument("--no-browser", action="store_true")
    a = ap.parse_args()
    app = create_app(Jobs(a.out))
    url = f"http://{'127.0.0.1' if a.host == '0.0.0.0' else a.host}:{a.port}/"
    if not a.no_browser:
        threading.Timer(1.5, lambda: webbrowser.open(url)).start()
    print(f"Terragenesis showcase: {url}  (results in {a.out})", flush=True)
    uvicorn.run(app, host=a.host, port=a.port, log_level="warning")


if __name__ == "__main__":
    main()
