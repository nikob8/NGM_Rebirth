#!/usr/bin/env python3
"""Pack a case for the static (browser-only) demo page.

Static hosts often refuse unknown binary file types, so the demo ships its
numbers as JSON: every field is scaled to 16-bit integers and base64 encoded.
The page turns them back into the same arrays the server version sends.

    python3 tools/pack_web.py cases/superstorm93 --id superstorm93 \
        --name "Storm of the Century, from 12 UTC 12 March 1993"

The script asks the model for its grids and for the analyses interpolated to
those grids (no forecast is run), then writes web/demo/<id>/ and updates web/demo/cases.json.
"""
import argparse
import base64
import json
import os
import struct
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TYPES = ["snow", "sleet", "frzrain"]    # precipitation by type: only a forecast has these, so analyses are packed without


def quantize(slabs):
    """slabs: list of float32 arrays -> packed dict (int16, -32768 means missing)."""
    table, parts = [], []
    for a in slabs:
        a = np.asarray(a, dtype=np.float64).ravel()
        ok = np.isfinite(a)
        lo = float(a[ok].min()) if ok.any() else 0.0
        hi = float(a[ok].max()) if ok.any() else 0.0
        mid = 0.5 * (lo + hi)
        scale = (hi - lo) / 65000.0 if hi > lo else 1.0
        q = np.full(a.shape, -32768, dtype=np.int16)
        q[ok] = np.clip(np.rint((a[ok] - mid) / scale), -32500, 32500).astype(np.int16)
        table.append([int(a.size), mid, scale])
        parts.append(q.astype("<i2").tobytes())
    return {"slabs": table, "data": base64.b64encode(b"".join(parts)).decode("ascii")}


def pack_analysis(src, dst):
    with open(src, "rb") as f:
        raw = f.read()
    if raw[:6] != b"NGMA1\n":
        sys.exit(src + " is not an NGMA1 analysis file")
    nlat, nlon, nlev = struct.unpack("<3i", raw[6:18])
    lat0, dlat, lon0, dlon = struct.unpack("<4d", raw[18:50])
    date = struct.unpack("<4i", raw[50:66])
    vals = np.frombuffer(raw, dtype="<f4", offset=66)
    plev = vals[:nlev]
    n2 = nlat * nlon
    body = vals[nlev:nlev + (5 * nlev + 4) * n2].reshape(5 * nlev + 4, n2)
    out = {
        "format": "ngm-analysis-q16",
        "nlat": nlat, "nlon": nlon, "nlev": nlev,
        "lat0": lat0, "dlat": dlat, "lon0": lon0, "dlon": dlon,
        "date": list(date), "plev": [float(p) for p in plev],
    }
    out.update(quantize(list(body)))
    with open(dst, "w") as f:
        json.dump(out, f, separators=(",", ":"))


def pack_frame(src, dst, meta, only=None):
    """One chart frame as JSON.  With `only`, just the fields named there, in the frame's own order."""
    vals = np.fromfile(src, dtype="<f4")
    slabs, pos = [], 0
    for g in meta["grids"]:
        n = g["nx"] * g["ny"]
        for name in meta["fields"]:
            if only is None or name in only:
                slabs.append(vals[pos:pos + n])
            pos += n
    if pos != vals.size:
        sys.exit(src + " does not match the grids in meta.json")
    out = {"format": "ngm-frame-q16"}
    out.update(quantize(slabs))
    with open(dst, "w") as f:
        json.dump(out, f, separators=(",", ":"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", help="case directory made by fetch_era5.py")
    ap.add_argument("--id", required=True, help="short name used in file paths")
    ap.add_argument("--name", help="name shown in the page's list")
    ap.add_argument("--lengths", default="24,36,48", help="forecast lengths offered, hours")
    ap.add_argument("--watch", help="box to look for the storm centre in: south,north,west,east in degrees (west negative)")
    ap.add_argument("--web", default=os.path.join(ROOT, "web"))
    args = ap.parse_args()

    with open(os.path.join(args.case, "case.json")) as f:
        case = json.load(f)
    exe = os.path.join(ROOT, "ngm")
    if not os.path.exists(exe):
        sys.exit("build the model first (make)")
    out = os.path.join(args.web, "demo", args.id)
    os.makedirs(out, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([exe, "--case", args.case, "--out", tmp, "--hours", str(case["hours"]),
                        "--verify-only", "--quiet"], check=True)
        with open(os.path.join(tmp, "meta.json")) as f:
            meta = json.load(f)
        fields = [name for name in meta["fields"] if name not in TYPES]
        with open(os.path.join(out, "meta.json"), "w") as f:
            json.dump(dict(meta, fields=fields), f, indent=1)
        verification = {}
        for a in case["analyses"]:
            src = os.path.join(tmp, "a_%03d.bin" % a["hour"])
            if not os.path.exists(src):
                continue
            name = "a_%03d.json" % a["hour"]
            pack_frame(src, os.path.join(out, name), meta, fields)
            if a["hour"] > 0:
                verification[str(a["hour"])] = "demo/%s/%s" % (args.id, name)
    # The same verifying analyses as the original numerics hold them: on their own layers and
    # with the nests where the NGM had them.  Hour 0 is not needed, because a forecast's own
    # first frame is the analysis on its grids.
    verification_original = {}
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([exe, "--case", args.case, "--out", tmp, "--hours", str(case["hours"]),
                        "--verify-only", "--quiet", "--numerics", "original"], check=True)
        with open(os.path.join(tmp, "meta.json")) as f:
            meta_original = json.load(f)
        for a in case["analyses"]:
            src = os.path.join(tmp, "a_%03d.bin" % a["hour"])
            if a["hour"] == 0 or not os.path.exists(src):
                continue
            name = "ao_%03d.json" % a["hour"]
            pack_frame(src, os.path.join(out, name), meta_original, fields)
            verification_original[str(a["hour"])] = "demo/%s/%s" % (args.id, name)
    pack_analysis(os.path.join(args.case, case["analyses"][0]["file"]), os.path.join(out, "analysis_000.json"))

    lengths = [int(x) for x in args.lengths.split(",") if int(x) <= case["hours"]] or [case["hours"]]
    entry = {
        "id": args.id,
        "name": args.name or case.get("name", args.id),
        "start": case["start"].replace("Z", ":00Z") if case["start"].count(":") == 1 else case["start"],
        "hours": max(lengths), "lengths": lengths, "every": 3,
        "analysis": "demo/%s/analysis_000.json" % args.id,
        "preview": {"meta": "demo/%s/meta.json" % args.id, "frame": "demo/%s/a_000.json" % args.id},
        "verification": verification,
        "verification_original": verification_original,
    }
    if args.watch:
        south, north, west, east = [float(x) for x in args.watch.split(",")]
        entry["watch"] = {"lat": [south, north], "lon": [west, east]}
    listing = os.path.join(args.web, "demo", "cases.json")
    cases = []
    if os.path.exists(listing):
        with open(listing) as f:
            cases = json.load(f).get("cases", [])
    cases = [c for c in cases if c.get("id") != args.id]
    real = [c for c in cases if "ideal" not in c] + [entry]
    ideal = [c for c in cases if "ideal" in c] or [
        {"id": "ideal-moist", "name": "Idealised storm track on a water planet", "ideal": 1,
         "hours": 240, "lengths": [120, 240], "every": 12}]
    with open(listing, "w") as f:
        json.dump({"cases": real + ideal}, f, indent=1)
    size = sum(os.path.getsize(os.path.join(out, n)) for n in os.listdir(out))
    print("wrote %s (%.1f MB)" % (out, size / 1e6))


if __name__ == "__main__":
    main()
