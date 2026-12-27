#!/usr/bin/env python3
"""
server.py - the NGM forecast desk: a small website that runs the model on this
machine and shows the charts.

    python3 server.py                     # http://127.0.0.1:8080
    python3 server.py --host 0.0.0.0      # reachable from other machines

Standard library only.  Fetching a new date additionally needs numpy and
numcodecs (see tools/fetch_era5.py).

Anyone who can reach this server can start model runs and trigger downloads, so
keep it on localhost or behind your own login if the machine is on the internet.
"""
import argparse
import json
import mimetypes
import os
import re
import shutil
import subprocess
import sys
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

ROOT = os.path.dirname(os.path.abspath(__file__))
WEB = os.path.join(ROOT, "web")
CASES = os.path.join(ROOT, "cases")
RUNS = os.path.join(ROOT, "runs")
NGM = os.path.join(ROOT, "ngm")

ID_RE = re.compile(r"^[A-Za-z0-9_-]{1,64}$")
START_RE = re.compile(r"^(19[5-9]\d|20[0-2]\d)-(0[1-9]|1[0-2])-(0[1-9]|[12]\d|3[01])T(00|06|12|18)$")
MAX_BODY = 4096
KEEP_RUNS = 12

lock = threading.Lock()
jobs = {}            # run id -> Popen
fetching = threading.Lock()
MAX_ACTIVE = 2

IDEAL = {
    "id": "ideal-moist",
    "name": "Idealised storm track on a water planet",
    "ideal": "moist", "hours": 240, "lengths": [120, 240], "every": 12,
}


def read_json(path, default=None):
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        return default


def list_cases():
    out = []
    if os.path.isdir(CASES):
        for name in sorted(os.listdir(CASES)):
            d = os.path.join(CASES, name)
            meta = read_json(os.path.join(d, "case.json"))
            if not ID_RE.match(name) or not meta or not os.path.exists(os.path.join(d, "analysis_000.ngma")):
                continue
            c = {"id": name, "name": str(meta.get("name", name))[:120], "start": meta.get("start"),
                 "source": str(meta.get("source", ""))[:120], "hours": 48, "lengths": [24, 36, 48], "every": 1}
            if os.path.exists(os.path.join(d, "preview", "a_000.bin")):
                c["preview"] = {"meta": "api/cases/%s/preview/meta" % name, "frame": "api/cases/%s/preview/frame" % name}
            out.append(c)
    out.append(dict(IDEAL))
    return out


def make_preview(case_id):
    """Put the starting analysis on the model grids so the page has something to show."""
    d = os.path.join(CASES, case_id, "preview")
    os.makedirs(d, exist_ok=True)
    subprocess.run([NGM, "--case", os.path.join(CASES, case_id), "--out", d, "--hours", "0", "--quiet"],
                   cwd=ROOT, timeout=120, check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def prune_runs():
    if not os.path.isdir(RUNS):
        return
    names = sorted(n for n in os.listdir(RUNS) if ID_RE.match(n) and os.path.isdir(os.path.join(RUNS, n)))
    for n in names[:-KEEP_RUNS]:
        if n not in jobs:
            shutil.rmtree(os.path.join(RUNS, n), ignore_errors=True)


def active_jobs():
    for rid in [r for r, p in jobs.items() if p.poll() is not None]:
        del jobs[rid]
    return len(jobs)


class Handler(BaseHTTPRequestHandler):
    server_version = "ngm-desk/1"

    def log_message(self, fmt, *args):
        if self.server.verbose:
            sys.stderr.write("%s %s\n" % (self.address_string(), fmt % args))

    # -- helpers ---------------------------------------------------------
    def send_json(self, obj, code=200):
        body = json.dumps(obj).encode()
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def send_file(self, path, ctype=None, cache="no-cache"):
        try:
            with open(path, "rb") as f:
                data = f.read()
        except OSError:
            self.send_json({"error": "not found"}, 404)
            return
        self.send_response(200)
        self.send_header("Content-Type", ctype or mimetypes.guess_type(path)[0] or "application/octet-stream")
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", cache)
        self.end_headers()
        self.wfile.write(data)

    def body(self):
        try:
            n = int(self.headers.get("Content-Length", "0"))
        except ValueError:
            return None
        if n <= 0 or n > MAX_BODY:
            return None
        # browsers cannot send this content type across sites without asking first,
        # which keeps other web pages from starting runs on this server
        if self.headers.get("Content-Type", "").split(";")[0].strip().lower() != "application/json":
            return None
        try:
            obj = json.loads(self.rfile.read(n))
        except ValueError:
            return None
        return obj if isinstance(obj, dict) else None

    # -- routes ----------------------------------------------------------
    def do_GET(self):
        path = self.path.split("?", 1)[0]
        parts = [p for p in path.split("/") if p]
        if parts[:1] == ["api"]:
            return self.api_get(parts[1:])
        rel = "/".join(parts) or "index.html"
        if rel == "config.json":        # the static copy of the page finds "browser" here
            return self.send_json({"mode": "server"})
        if rel == "favicon.ico":
            self.send_response(204)
            self.end_headers()
            return
        full = os.path.realpath(os.path.join(WEB, rel))
        if not full.startswith(os.path.realpath(WEB) + os.sep) or not os.path.isfile(full):
            self.send_json({"error": "not found"}, 404)
            return
        ctype = "application/wasm" if full.endswith(".wasm") else None
        self.send_file(full, ctype)

    def api_get(self, p):
        if p == ["info"]:
            return self.send_json({"mode": "server", "cases": list_cases(), "cores": os.cpu_count()})
        if len(p) == 4 and p[0] == "cases" and p[2] == "preview" and ID_RE.match(p[1]):
            d = os.path.join(CASES, p[1], "preview")
            if p[3] == "meta":
                return self.send_file(os.path.join(d, "meta.json"), "application/json")
            if p[3] == "frame":
                return self.send_file(os.path.join(d, "a_000.bin"), "application/octet-stream")
        if len(p) >= 3 and p[0] == "runs" and ID_RE.match(p[1]):
            d = os.path.join(RUNS, p[1])
            if not os.path.isdir(d):
                return self.send_json({"error": "no such run"}, 404)
            if p[2] == "status" and len(p) == 3:
                st = read_json(os.path.join(d, "status.json"), {"state": "queued", "hour": 0, "hours": 0, "wall": 0, "message": ""})
                with lock:
                    proc = jobs.get(p[1])
                if st["state"] in ("queued", "running") and (proc is None or proc.poll() is not None):
                    # the process is gone without reporting: re-read once, then call it failed
                    st = read_json(os.path.join(d, "status.json"), st)
                    if st["state"] in ("queued", "running"):
                        st["state"], st["message"] = "failed", "the model stopped unexpectedly"
                frames = {"f": [], "a": []}
                for name in os.listdir(d):
                    m = re.match(r"^([fa])_(\d{3})\.bin$", name)
                    if m:
                        frames[m.group(1)].append(int(m.group(2)))
                frames["f"].sort()
                frames["a"].sort()
                st["frames"] = frames
                st["meta"] = read_json(os.path.join(d, "meta.json"))
                return self.send_json(st)
            if p[2] == "frame" and len(p) == 5 and p[3] in ("f", "a") and re.match(r"^\d{1,3}$", p[4]):
                return self.send_file(os.path.join(d, "%s_%03d.bin" % (p[3], int(p[4]))), "application/octet-stream")
        self.send_json({"error": "not found"}, 404)

    def do_POST(self):
        parts = [p for p in self.path.split("?", 1)[0].split("/") if p]
        req = self.body()
        if req is None:
            return self.send_json({"error": "bad request"}, 400)
        if parts == ["api", "runs"]:
            return self.start_run(req)
        if parts == ["api", "cases"]:
            return self.fetch_case(req)
        self.send_json({"error": "not found"}, 404)

    def start_run(self, req):
        case = req.get("case")
        hours, every, numerics = req.get("hours"), req.get("every", 3), req.get("numerics", "modern")
        layout = req.get("layout", 2 if numerics == "original" else 4)      # the grids that go with the version
        if not isinstance(case, str) or not ID_RE.match(case):
            return self.send_json({"error": "unknown case"}, 400)
        if not (isinstance(hours, int) and 3 <= hours <= 360 and every in (1, 3, 6, 12) and layout in (0, 1, 2, 3, 4)
                and numerics in ("modern", "original")):
            return self.send_json({"error": "bad run settings"}, 400)
        if hours % every:
            return self.send_json({"error": "the length must be a multiple of the output interval"}, 400)
        cmd = [NGM, "--hours", str(hours), "--every", str(every), "--layout", str(layout), "--quiet"]
        if numerics == "original":
            cmd += ["--numerics", "original"]
        if case == IDEAL["id"]:
            cmd += ["--ideal", IDEAL["ideal"]]
        else:
            cdir = os.path.join(CASES, case)
            if not os.path.exists(os.path.join(cdir, "analysis_000.ngma")):
                return self.send_json({"error": "unknown case"}, 400)
            cmd += ["--case", cdir]
        if not os.path.exists(NGM):
            return self.send_json({"error": "the model is not built yet: run make"}, 500)
        with lock:
            if active_jobs() >= MAX_ACTIVE:
                return self.send_json({"error": "the server is busy with other runs, try again in a minute"}, 429)
            rid = time.strftime("%Y%m%d-%H%M%S") + "-%03d" % (int(time.time() * 1000) % 1000)
            rdir = os.path.join(RUNS, rid)
            os.makedirs(rdir)
            jobs[rid] = subprocess.Popen(cmd + ["--out", rdir], cwd=ROOT, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            prune_runs()
        self.send_json({"id": rid})

    def fetch_case(self, req):
        start = req.get("start")
        if not isinstance(start, str) or not START_RE.match(start):
            return self.send_json({"error": "the start must look like 1993-03-12T12, at 00, 06, 12 or 18 UTC"}, 400)
        cid = "era5-" + start.replace("T", "-")
        cdir = os.path.join(CASES, cid)
        if not fetching.acquire(blocking=False):
            return self.send_json({"error": "another download is in progress"}, 429)
        try:
            if not os.path.exists(os.path.join(cdir, "case.json")):
                name = "%s %s UTC" % (start[:10], start[11:])
                r = subprocess.run([sys.executable, os.path.join(ROOT, "tools", "fetch_era5.py"), start, "--hours", "48",
                                    "--out", cdir, "--name", name], cwd=ROOT, capture_output=True, text=True, timeout=600)
                if r.returncode != 0:
                    shutil.rmtree(cdir, ignore_errors=True)
                    msg = (r.stderr or r.stdout or "").strip().splitlines()
                    return self.send_json({"error": msg[-1][:300] if msg else "the download failed"}, 502)
            if os.path.exists(NGM):
                make_preview(cid)
        except subprocess.TimeoutExpired:
            shutil.rmtree(cdir, ignore_errors=True)
            return self.send_json({"error": "the download timed out"}, 504)
        finally:
            fetching.release()
        self.send_json({"id": cid})


def main():
    ap = argparse.ArgumentParser(description="NGM forecast desk")
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8080)
    ap.add_argument("--verbose", action="store_true", help="log every request")
    a = ap.parse_args()
    os.makedirs(CASES, exist_ok=True)
    os.makedirs(RUNS, exist_ok=True)
    if not os.path.exists(NGM):
        print("note: the model binary is missing; run `make` first", file=sys.stderr)
    else:
        for c in list_cases():
            if "start" in c and "preview" not in c:
                make_preview(c["id"])
    srv = ThreadingHTTPServer((a.host, a.port), Handler)
    srv.verbose = a.verbose
    print("NGM forecast desk on http://%s:%d" % (a.host, a.port))
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
