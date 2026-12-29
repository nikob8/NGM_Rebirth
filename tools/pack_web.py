#!/usr/bin/env python3
"""Pack a case for the static (browser-only) demo page.

Static hosts often refuse unknown binary file types, so the demo ships its
numbers as JSON: whole numbers, base64 encoded.  The page turns them back into
the same arrays the server version sends.  The fields of a chart are rounded to the
steps in DRAWN, those of a starting analysis to the finer ones in pack_analysis(),
and stored as differences between neighbouring points, one byte each, which
compresses well.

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
# The fields of a packed chart, and the steps they are rounded to.  The page draws all but those of the lowest layer: tsfc, its
# temperature, which it drew until the end of December 2026, and usfc and vsfc, its wind, which is for other sites:
# https://github.com/nikob8/atmospheric-website shows it on a globe.
DRAWN = {"mslp": 0.05, "z500": 0.5, "avor500": 0.1, "thick": 1, "z700": 0.5, "rh": 1, "precip": 0.02, "omega700": 0.1,
         "t850": 0.1, "tsfc": 0.1, "usfc": 0.2, "vsfc": 0.2, "wind250": 0.5, "snow": 0.02, "sleet": 0.02, "frzrain": 0.02,
         "t2m": 0.1}
TYPES = ["snow", "sleet", "frzrain"]    # precipitation by type: only a forecast has these
FORECAST_ONLY = TYPES + ["usfc", "vsfc"]        # analyses are packed without these: nothing here needs their wind


def pack_analysis(src, dst):
    """A starting analysis as JSON, rounded about as finely as the GFS files give it."""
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
    number = (len(vals) - nlev) // n2           # 5 on every level, 4 of the surface, and 5 of snow and soil if it has them
    body = vals[nlev:nlev + number * n2].reshape(number, nlat, nlon)
    if not np.isfinite(body).all():
        sys.exit(src + " has values that are not numbers")
    moist = [float("%.1e" % max(1e-9, np.percentile(q, 99) / 1000)) for q in body[4 * nlev:5 * nlev]]
    steps = [0.05] * nlev + [0.02] * nlev + [0.05] * 2 * nlev + moist + [0.1, 0.01, 0.02, 0.01] + [0.5, 0.05, 0.05, 0.05, 0.01]
    out = {
        "format": "ngm-analysis-d8",
        "nlat": nlat, "nlon": nlon, "nlev": nlev,
        "lat0": lat0, "dlat": dlat, "lon0": lon0, "dlon": dlon,
        "date": list(date), "plev": [float(p) for p in plev],
    }
    out.update(pack_fields(body, steps))
    with open(dst, "w") as f:
        json.dump(out, f, separators=(",", ":"))


def pack_fields(fields, steps):
    """fields: list of 2-D arrays, steps: what each is rounded to -> packed dict.

    The difference stored for a point is its value less those of its neighbours to the left and in the row
    before, plus that of the point between them, so that running sums along both axes give the values back.
    Those that do not fit into one byte are written as -128 and follow at the end, as 32-bit integers."""
    table, small, large = [], [], []
    for a, step in zip(fields, steps):
        q = np.rint(np.asarray(a, dtype=np.float64) / step).astype(np.int64)
        d = np.diff(np.diff(q, axis=0, prepend=0), axis=1, prepend=0)
        fits = np.abs(d) < 128
        table.append([a.shape[1], a.shape[0], step])
        small.append(np.where(fits, d, -128).astype(np.int8).tobytes())
        large.append(d[~fits].astype("<i4").tobytes())
    return {"slabs": table, "data": base64.b64encode(b"".join(small + large)).decode("ascii")}


def unpack_fields(j):
    """The list of 2-D arrays that pack_fields() was given, rounded."""
    raw, out, pos = base64.b64decode(j["data"]), [], 0
    total = sum(nx * ny for nx, ny, _ in j["slabs"])
    d = np.frombuffer(raw, dtype=np.int8, count=total).astype(np.int64)
    d[d == -128] = np.frombuffer(raw, dtype="<i4", offset=total)
    for nx, ny, step in j["slabs"]:
        q = np.cumsum(np.cumsum(d[pos:pos + nx * ny].reshape(ny, nx), axis=0), axis=1)
        out.append(q * step)
        pos += nx * ny
    return out


def drawn(meta, but=()):
    """The description of the grids for a packed frame: the same, with the fields of a packed chart."""
    return dict(meta, fields=[f for f in meta["fields"] if f in DRAWN and f not in but])


def pack_frame(src, dst, meta, only=DRAWN, parts=None, steps=DRAWN):
    """One chart frame as JSON: the fields named in `only`, in the frame's own order, and of each grid
    the part that is described in `parts`, or all of it.  `steps` holds what each is rounded to."""
    vals = np.fromfile(src, dtype="<f4")
    fields, names, pos = [], [], 0
    for g, p in zip(meta["grids"], parts or meta["grids"]):
        n = g["nx"] * g["ny"]
        i, j = (round((p[at] - g[at]) / g["dx"]) for at in ("x0", "y0"))
        for name in meta["fields"]:
            if name in only:
                fields.append(vals[pos:pos + n].reshape(g["ny"], g["nx"])[j:j + p["ny"], i:i + p["nx"]])
                names.append(name)
            pos += n
    if pos != vals.size:
        sys.exit(src + " does not match the grids in meta.json")
    if not all(np.isfinite(a).all() for a in fields):
        sys.exit(src + " has values that are not numbers")
    out = {"format": "ngm-frame-d8", "fields": names[:len(names) // len(meta["grids"])]}
    out.update(pack_fields(fields, [steps[name] for name in names]))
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
        fields = drawn(meta, FORECAST_ONLY)["fields"]
        with open(os.path.join(out, "meta.json"), "w") as f:
            json.dump(drawn(meta, FORECAST_ONLY), f, indent=1)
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
        "hours": max(lengths), "lengths": lengths, "every": 1,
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
