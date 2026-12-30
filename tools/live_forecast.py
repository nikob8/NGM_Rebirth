#!/usr/bin/env python3
"""
live_forecast.py - make today's forecast, keep the recent ones, and score the old ones.

This is what the scheduled job runs (see .github/workflows/live-forecast.yml), and it
works the same on your own machine:

    make
    pip install numpy eccodes
    python3 tools/live_forecast.py --data live-data --site site
    python3 -m http.server -d site 8080        # then open http://127.0.0.1:8080

Each time it is run it

  1. makes the forecasts that are due.  There is one every three hours, from 00, 03, 06 UTC
     and so on, for 48 hours.  It starts from the GFS analysis for that time where there is
     one already, and otherwise from the GFS's own forecast for it, 3 or 6 hours ahead.
     Those from 00 and 12 UTC are made again once the analysis is out;
  2. runs the original NGM from the analyses for 00 and 12 UTC, so that the two versions can
     be compared, and from any earlier start in the track record that it has not been run
     from yet;
  3. compares every stored forecast with the GFS analyses for the hours that have passed.
     The scores of those from 00 and 12 UTC, the start times of the NGM, go into the track
     record, with those of the GFS's own forecasts from the same starts beside them;
  4. corrects the temperatures that new forecasts have for the airports by what earlier ones got wrong
     there (tools/airports.py), and scores these too;
  5. drops all but the last few forecasts (the scores stay in the record), and of the older
     ones among these the charts between the three-hourly ones;
  6. with --site, puts the web page and the stored data together into one folder that
     any static host can serve.

A forecast from an analysis is stored once and never recomputed, so the track record is a
record of what the model said at the time.  The forecasts on the page are the modern mode's, which the
page calls the Updated NGM.  Of the original mode's only the scores are published.

The data folder holds
    index.json                the stored forecasts, newest first
    record.json               the track record, one entry per forecast and lead time: "scores"
                              for the modern mode, "original" for the original NGM, "gfs" for
                              the GFS itself, and "airports" for the temperature at the airports
    runs/<start>/             a forecast from 00 or 12 UTC: meta.json and a chart for every third hour
    runs/<start>/original/    the original NGM's forecast from the same start: the scored
                              fields at the scored lead times
    runs/<start>/airports.json    the temperature at every airport and hour, as the model has it and corrected,
                              and in airports.npz the weather that the errors there may go by
    airports/                 what the airports measured in the past days (measured.json), and what the model
                              usually gets wrong there (past.npz)
    analyses/<time>-<grid>.json   GFS analyses on the model's grids, to start from and score against
    analyses/<time>f<hours>-<grid>.json   the same for a GFS forecast that a forecast here started from
    brief/                    what is kept for a day at most, and can be done without: the hourly charts
                              between those above, the forecasts from the other starts as a whole, what
                              only the globe on another site shows (w_HHH.json and s_HHH.json), and
                              start/analysis.json, the newest starting analysis, so the page can rerun
                              it in the browser
The site has all charts of a forecast together, in live/runs/<start>/.  `brief` is apart because the
scheduled job keeps the rest on a branch of the repository, where GitHub may never clear away what
has been replaced, and `brief` in a cache.  If the cache is lost, the forecasts of the past 12 hours
from the other starts are made again, and those from 00 and 12 UTC keep a chart for every third hour.
"""
import argparse
import base64
import concurrent.futures
import datetime as dt
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import airports                                     # noqa: E402
import fetch_gfs                                    # noqa: E402
from pack_web import FORECAST_ONLY, TYPES, drawn, pack_analysis, pack_frame, unpack_fields      # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HOURS = 48                  # forecast length
EVERY = 1                   # hours between stored charts
THINNED = 3                 # the same for all but the newest HOURLY forecasts
HOURLY = 4
# What the newest forecast has besides its charts, for the globe (see README.md), and what it is rounded to: the wind 10 m above the
# ground and at the pressures of WINDS (hPa), and the height and vorticity at those of HEIGHTS.  The charts have the ones at 500 hPa.
WINDS, HEIGHTS = [850, 700, 500, 300, 200], [850, 700, 300]
ALSO = {"u10": 0.2, "v10": 0.2}
ALSO.update({"%s%d" % (part, level): 0.5 for level in WINDS for part in "uv"})
ALSO.update({"%s%d" % (part, level): step for level in HEIGHTS for part, step in (("z", 0.5), ("avor", 0.1))})
# And every SOUNDINGS hours the air above every point, on the layers of the model, for the skew-Ts there: s_HHH.json.  What each is rounded to goes
# by the part of its name before the @: t@0 is the temperature 2 m above the ground, and t@1 that of the lowest layer.
SOUNDINGS = 3
AIR = {"psfc": 0.1, "zs": 1, "t": 0.1, "dew": 0.1, "u": 0.5, "v": 0.5}
CYCLE = 12                  # hours between the forecasts that are scored: 00 and 12 UTC, as the NGM ran
LEADS = [12, 24, 36, 48]    # lead times that are scored
SCORE_EDGE = 9              # rows at the edge of a grid left out of the scores (as in main.c and app.js)
HEMISPHERE = {"nx": 145, "ny": 145, "dx": 181509.28, "x0": -13068668.16, "y0": -13068668.16}      # as far as the equator
SCORE_DX = 80e3             # scores are taken on the finest grid that is no finer than this (m): the 91 km one
# Whatever grids a forecast ran on, the area that is scored is the NGM's grid C of 1985, less its edge.
AREA = {"nx": 85, "ny": 83, "dx": 90754.64, "x0": -3085657.76, "y0": -8893954.72}
SCORED = ["mslp", "z500", "t850"]
AIRPORT_LEADS = [(4, 12), (13, 24), (25, 36), (37, 48)]     # hours whose airport temperatures are scored together; the first three can be known when a forecast is made
UTC = dt.timezone.utc


def rid(when):
    return when.strftime("%Y%m%d%H")


def is_scored(run):
    """Whether a stored forecast goes into the track record: from 00 or 12 UTC, and from the analysis."""
    return from_rid(run["id"]).hour % CYCLE == 0 and not run.get("lead")


def verified_at(start):
    """The lead times at which a forecast can be compared with an analysis for 00 or 12 UTC."""
    return [h for h in range(1, HOURS + 1) if (start.hour + h) % CYCLE == 0]


def iso(when):
    return when.strftime("%Y-%m-%dT%H:%M:00Z")


def from_rid(text):
    return dt.datetime.strptime(text, "%Y%m%d%H")


def from_iso(text):
    return dt.datetime.strptime(text, "%Y-%m-%dT%H:%M:%SZ")


def read_json(path, default=None):
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        return default


def write_json(path, obj, **kw):
    text = json.dumps(obj, **kw)
    if kw.get("indent"):
        # lists of plain numbers read better on one line
        text = re.sub(r"\[\s*(-?\d+(?:,\s*-?\d+)*)\s*\]",
                      lambda m: "[" + ", ".join(x.strip() for x in m.group(1).split(",")) + "]", text)
    tmp = path + ".part"
    with open(tmp, "w") as f:
        f.write(text)
    os.replace(tmp, path)


def part_drawn(g):
    """The part of a grid that a stored chart holds.  Of a grid finer than 91 km it is the part within AREA, all that
    the map of North America shows; elsewhere the 91 km grid will do.  The 45 km grid reaches far out over both
    oceans since the end of December 2026, and with all of it the site would get close to the 1 GB that GitHub
    Pages allows.  Of the outermost grid, which goes on beyond the equator since then, it is the part that it had
    before.  What the whole grid is like goes with it, for the page to tell."""
    if g["dx"] > SCORE_DX and g["parent"] >= 0:
        return g
    area = AREA if g["parent"] >= 0 else HEMISPHERE
    part = {"whole": {k: g[k] for k in ("nx", "ny", "x0", "y0")}}
    for n, at in (("nx", "x0"), ("ny", "y0")):
        first = max(0, round((area[at] - g[at]) / g["dx"]))
        last = min(g[n] - 1, round((area[at] + (area[n] - 1) * area["dx"] - g[at]) / g["dx"]))
        part[n], part[at] = last - first + 1, round(g[at] + first * g["dx"], 2)
    return g if (part["nx"], part["ny"]) == (g["nx"], g["ny"]) else dict(g, **part)


def as_stored(meta, fields):
    """The description of a stored chart: that of the model's frame with fewer fields, and with less of the finest grid."""
    return dict(meta, fields=fields, grids=[part_drawn(g) for g in meta["grids"]])


def grid_key(meta):
    """Frames can only be compared when they are on the same grids with the same fields, from as many layers.
    This short code names that layout; it changes if the model's grids or layers are ever changed.
    The precipitation types and the wind near the ground are left out of it: an analysis is stored without, and
    it serves the forecasts from before these were stored as well as those after."""
    # the oldest forecasts were stored with all of the model's fields, and their code has the wind in it
    without = TYPES if "psfc" in meta["fields"] else FORECAST_ONLY
    text = ";".join("%dx%d@%.0f,%.0f,%.0f" % (g["nx"], g["ny"], g["dx"], g["x0"], g["y0"]) for g in meta["grids"]) \
        + ";" + ",".join(f for f in meta["fields"] if f not in without)
    if meta["nz"] != 16:                # as many as every forecast had until the end of December 2026
        text += ";%d" % meta["nz"]
    return hashlib.sha1(text.encode()).hexdigest()[:8]


def read_frame(path, meta):
    """A packed frame -> list (one per grid) of {field: 2-D array}; None if it does not fit the grids."""
    j = read_json(path) or {}
    grids = meta["grids"]
    if j.get("format") == "ngm-frame-d8":
        names, sizes, arrays = j["fields"], [[nx, ny] for nx, ny, _ in j["slabs"]], unpack_fields(j)
    elif j.get("format") == "ngm-frame-q16":
        # as charts were stored until the grids were made finer, at the end of December 2026
        names = meta["fields"][:len(j["slabs"]) // len(grids)]
        q, ends = np.frombuffer(base64.b64decode(j["data"]), dtype="<i2"), np.cumsum([s[0] for s in j["slabs"]])
        shapes = [(g["ny"], g["nx"]) for g in grids for _ in names]
        if [s[0] for s in j["slabs"]] != [ny * nx for ny, nx in shapes]:
            return None
        sizes = [[nx, ny] for ny, nx in shapes]
        arrays = [(mid + scale * part.astype(np.float64)).reshape(shape)
                  for part, (_, mid, scale), shape in zip(np.split(q, ends[:-1]), j["slabs"], shapes)]
    else:
        return None
    if sizes != [[g["nx"], g["ny"]] for g in grids for _ in names]:
        return None
    return [dict(zip(names, arrays[gi * len(names):])) for gi in range(len(grids))]


def scored_grid(meta):
    """The number of the grid that scores are taken on.  Both versions of the model have the 91 km grid,
    and where a finer one lies inside it, it holds that grid's averages."""
    return max([gi for gi, g in enumerate(meta["grids"]) if g["dx"] > SCORE_DX], default=0)


def score(meta, gi, forecast, analysis, start=None, area=AREA):
    """Root-mean-square error of the forecast on one grid, weighted by area, and with `start` that of
    "no change".  It covers the scored part of `area`, or the hemisphere with None, north of 20N.
    The same sum as stat() in web/app.js."""
    g, re = meta["grids"][gi], meta["re"]
    x = g["x0"] + g["dx"] * np.arange(g["nx"])[None, :]
    y = g["y0"] + g["dx"] * np.arange(g["ny"])[:, None]
    r2 = x * x + y * y
    sinlat = (re * re - r2) / (re * re + r2)
    w = 1.0 / (re * re + r2) ** 2
    ok = sinlat >= np.sin(np.radians(20.0))
    for at, low, n in ((x, area["x0"], area["nx"]), (y, area["y0"], area["ny"])) if area else ():
        rows = (at - low) / area["dx"]
        ok &= (rows > SCORE_EDGE - 0.01) & (rows < n - 1 - SCORE_EDGE + 0.01)
    w = np.where(ok, w, 0.0)
    out = {}
    for name in SCORED:
        d = forecast[gi][name] - analysis[gi][name]
        digits = 1 if name == "z500" else 2
        out[name] = round(float(np.sqrt(np.sum(w * d * d) / np.sum(w))), digits)
        if start:
            p = start[gi][name] - analysis[gi][name]
            out[name + "_nc"] = round(float(np.sqrt(np.sum(w * p * p) / np.sum(w))), digits)
        out[name + "_bias"] = round(float(np.sum(w * d) / np.sum(w)), digits)
    return out


class Live:
    def __init__(self, data, work, exe, quiet=False, catch_up=20):
        self.data, self.work, self.exe, self.quiet = data, work, exe, quiet
        self.until = time.monotonic() + 60 * catch_up       # no more catching up on earlier starts after this
        if os.path.isdir(os.path.join(data, "start")):       # where it was until the end of December 2026
            os.makedirs(os.path.join(data, "brief"), exist_ok=True)
            shutil.rmtree(os.path.join(data, "brief", "start"), ignore_errors=True)
            shutil.move(os.path.join(data, "start"), os.path.join(data, "brief", "start"))
        for d in ("runs", "analyses", "brief/start"):
            os.makedirs(os.path.join(data, d), exist_ok=True)
        self.start_analysis = os.path.join(data, "brief", "start", "analysis.json")
        self.index = read_json(os.path.join(data, "index.json")) or {"runs": []}
        self.record = read_json(os.path.join(data, "record.json")) or {"scores": []}
        for name in ("original", "gfs", "airports"):
            self.record.setdefault(name, [])
        self.changed = False
        self.notes = []
        self.ngma = {}          # GFS data downloaded during this session: (time, lead) -> path
        self.on_original = {}   # the same on the original NGM's grids: time -> what on_grids() returns
        self.airports, self.correction = airports.Airports(), airports.Correction()
        self.at_airports = {}   # what the forecasts made during this session say at the airports: id -> what read_off() returns
        self.reconcile()

    def say(self, text):
        self.notes.append(text)
        if not self.quiet:
            print(text, flush=True)

    # -- pieces ------------------------------------------------------------
    def run(self, rid_):
        return next((r for r in self.index["runs"] if r["id"] == rid_), None)

    def brief_dir(self, run):
        return os.path.join(self.data, "brief", run["id"] + ("f%03d" % run["lead"] if run.get("lead") else ""))

    def run_dir(self, run):
        return os.path.join(self.data, "runs", run["id"]) if is_scored(run) else self.brief_dir(run)

    def chart(self, run, hour):
        return os.path.join(self.brief_dir(run) if hour % THINNED else self.run_dir(run), "f_%03d.json" % hour)

    def extra(self, run, hour):
        return os.path.join(self.brief_dir(run), "w_%03d.json" % hour)

    def sounding(self, run, hour):
        return os.path.join(self.brief_dir(run), "s_%03d.json" % hour)

    def drop_extras(self, run):
        """Forget what is in ALSO, and the soundings: only the newest forecast has them, because they take more room than the charts."""
        there = [p for h in range(0, HOURS + 1, EVERY) for p in (self.extra(run, h), self.sounding(run, h)) if os.path.exists(p)]
        had = [run.pop(name, None) for name in ("winds", "soundings")]
        if any(had) or there:         # an older copy of `brief` can bring files back that the list no longer has
            self.changed = True
        for path in there:
            os.remove(path)

    def reconcile(self):
        """Take out of the list what is gone from the disk because `brief` was lost."""
        kept = []
        for r in self.index["runs"]:
            more = [self.extra(r, h) for h in r["frames"]] + [self.sounding(r, h) for h in r.get("soundings", [])]
            if not all(map(os.path.exists, more)):
                self.drop_extras(r)
            there = [h for h in r["frames"] if os.path.exists(self.chart(r, h))]
            if there != r["frames"]:
                self.changed = True
                r["every"], r["frames"] = THINNED, [h for h in r["frames"] if h % THINNED == 0]
                if not set(r["frames"]) <= set(there):
                    self.say("The forecast from %s is no longer stored" % from_rid(r["id"]).strftime("%H UTC %d %b %Y"))
                    continue
            kept.append(r)
        self.index["runs"] = kept

    def analysis_name(self, when, key, lead=0):
        cycle = rid(when - dt.timedelta(hours=lead))
        return "analyses/%s%s-%s.json" % (cycle, "f%03d" % lead if lead else "", key)

    def analysis_path(self, when, key, lead=0):
        return os.path.join(self.data, self.analysis_name(when, key, lead))

    def download(self, when, lead=0):
        """The GFS analysis for one time as an .ngma file (kept for the session), or with `lead` the
        GFS's forecast for it from that many hours before."""
        if (when, lead) not in self.ngma:
            d = os.path.join(self.work, "gfs_%s_%d" % (rid(when), lead))
            os.makedirs(d, exist_ok=True)
            fetch_gfs.fetch_analysis(when, os.path.join(d, "analysis_000.ngma"), quiet=self.quiet, lead=lead)
            self.ngma[when, lead] = d
        return self.ngma[when, lead]

    def model(self, case, out, hours, numerics="modern", grids=(), every=THINNED, also=(), soundings=0):
        """Run the model, on the grids and layers of the version unless `grids` holds options for others.
        `also`: the names of fields to write too, in files of their own.  `soundings`: after how many hours to write the
        next ones of those, or 0 for none."""
        os.makedirs(out, exist_ok=True)
        try:
            p = subprocess.run([self.exe, "--case", case, "--out", out, "--hours", str(hours), "--every", str(every),
                                "--numerics", numerics, "--quiet", *grids, *(["--also", ",".join(also)] if also else []),
                                *(["--soundings", str(soundings)] if soundings else [])],
                               cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=1800)
        except subprocess.TimeoutExpired as e:
            raise RuntimeError("the model took longer than half an hour") from e
        if p.returncode:
            raise RuntimeError("the model stopped with code %d: %s" % (p.returncode, p.stdout.strip()[-400:]))
        return read_json(os.path.join(out, "meta.json")), read_json(os.path.join(out, "status.json")) or {}

    def on_grids(self, case, numerics="modern"):
        """The weather in a downloaded .ngma file as one mode's grids and layers hold it: the description
        of the grids, and the scored fields, rounded like those of a stored chart."""
        with tempfile.TemporaryDirectory(dir=self.work) as out:
            meta, _ = self.model(case, out, 0, numerics)
            packed = os.path.join(out, "a.json")
            pack_frame(os.path.join(out, "a_000.bin"), packed, meta, SCORED)
            meta["fields"] = [f for f in meta["fields"] if f in SCORED]
            return meta, read_frame(packed, meta)

    def in_batches(self, name, todo, work):
        """work(time) for every time in the list, side by side on all cores.  New ones are started for as
        long as there is time for catching up, but the first batch always runs.  What cannot be done is
        noted and left for a later pass."""
        n, out = os.cpu_count() or 1, []
        for k in range(0, len(todo), n):
            if k and time.monotonic() > self.until:
                self.say("%s: %d earlier times are left for the next run" % (name, len(todo) - k))
                break
            with concurrent.futures.ThreadPoolExecutor(n) as pool:
                for when, job in [(t, pool.submit(work, t)) for t in todo[k:k + n]]:
                    try:
                        out.append(job.result())
                    except (fetch_gfs.NotAvailable, OSError, RuntimeError) as e:
                        self.say("%s: nothing for %s: %s" % (name, when.strftime("%H UTC %d %b"), e))
        return out

    def grid_analysis(self, when, key):
        """Make sure the analysis for one time is stored on the model's grids.  False if it cannot be had."""
        if os.path.exists(self.analysis_path(when, key)):
            return True
        try:
            case = self.download(when)
        except fetch_gfs.NotAvailable:
            return False
        out = os.path.join(self.work, "an_" + rid(when))
        # The forecasts stored until the end of December 2026 have 24 layers and no temperature at 2 m, the older of them
        # a smaller 45 km grid too, then 16 layers, and the oldest the grids of 1985 and all of the model's fields.  The
        # last of them is scored in the first days of 2027; after that the options can go.
        new = ("t2m", "u10", "v10")
        for grids in ((), ("--layers", "24"), ("--layers", "24", "--layout", "4"), ("--layers", "16", "--layout", "4"),
                      ("--layers", "16", "--layout", "2")):
            meta, _ = self.model(case, out, 0, grids=grids)
            for fields in (drawn(meta)["fields"], drawn(meta, new)["fields"], [f for f in meta["fields"] if f not in new]):
                if grid_key(as_stored(meta, fields)) == key:
                    self.store_analysis(when, os.path.join(out, "a_000.bin"), meta, key, but=[f for f in new if f not in fields])
                    return True
        return False

    def store_analysis(self, when, src, meta, key, lead=0, but=()):
        path = self.analysis_path(when, key, lead)
        pack_frame(src, path, meta, drawn(meta, [*FORECAST_ONLY, *but])["fields"], [part_drawn(g) for g in meta["grids"]])
        j = read_json(path)
        j["grid"] = key
        j["valid"] = iso(when)
        write_json(path, j, separators=(",", ":"))
        self.changed = True

    # -- steps -------------------------------------------------------------
    def forecasts(self, todo):
        """Make and store the forecasts in the list, pairs of the start and the hours between it and the
        GFS analysis that its data come from.  Returns how many could be made."""
        leads = dict(todo)
        made = self.in_batches("Forecast", [when for when, _ in todo], lambda when: self.compute(when, leads[when]))
        for when, case, out, meta, status in made:
            self.store(when, leads[when], case, out, meta, status)
        return len(made)

    def compute(self, when, lead):
        case, out = self.download(when, lead), os.path.join(self.work, "run_" + rid(when))
        return (when, case, out) + self.model(case, out, HOURS, every=EVERY, also=ALSO, soundings=SOUNDINGS)

    def store(self, when, lead, case, out, meta, status):
        source = "GFS analysis of " + when.strftime("%H UTC %d %b %Y") if not lead \
            else "GFS's %d h forecast for %s" % (lead, when.strftime("%H UTC %d %b %Y"))
        meta["title"] = "Live forecast from the " + source
        meta["start"] = iso(when)
        run = {"id": rid(when), "lead": lead}
        for d in (self.run_dir(run), self.brief_dir(run)):
            shutil.rmtree(d, ignore_errors=True)
            os.makedirs(d)
        extra = dict(meta, fields=meta.pop("also"))
        air = dict(meta, fields=meta.pop("air"), grids=meta["grids"][:-1] or meta["grids"])     # without the finest: see write_soundings() in main.c
        fine = {name: AIR[name.split("@")[0]] for name in air["fields"]}
        newest = all(r["id"] <= run["id"] for r in self.index["runs"])
        frames, stored = list(range(0, HOURS + 1, EVERY)), as_stored(meta, drawn(meta)["fields"])
        for h in frames:
            pack_frame(os.path.join(out, "f_%03d.bin" % h), self.chart(run, h), meta, parts=stored["grids"])
            if newest:
                pack_frame(os.path.join(out, "w_%03d.bin" % h), self.extra(run, h), extra, ALSO, stored["grids"], ALSO)
            if newest and h % SOUNDINGS == 0:
                pack_frame(os.path.join(out, "s_%03d.bin" % h), self.sounding(run, h), air, fine, stored["grids"], fine)
        write_json(os.path.join(self.run_dir(run), "meta.json"), stored, indent=1)
        key = grid_key(stored)
        self.store_analysis(when, os.path.join(out, "a_000.bin"), meta, key, lead)
        self.at_airports[run["id"]] = airports.read_off(out, meta, self.airports)
        shutil.rmtree(out)
        entry = {
            "id": rid(when), "start": iso(when), "lead": lead, "hours": HOURS, "every": EVERY, "frames": frames,
            "made": iso(dt.datetime.now(UTC)), "seconds": round(float(status.get("wall", 0)), 1),
            "grid": key, "start_analysis": self.analysis_name(when, key, lead), "leads": verified_at(when), "verification": {},
        }
        if newest:
            entry["winds"], entry["soundings"] = WINDS, [h for h in frames if h % SOUNDINGS == 0]
        others = [r for r in self.index["runs"] if r["id"] != rid(when)]
        self.index["runs"] = sorted(others + [entry], key=lambda r: r["id"], reverse=True)      # in place of one from a GFS forecast
        if self.index["runs"][0]["id"] == rid(when):
            # the newest start is also published in the form the model reads, for runs in the browser
            pack_analysis(os.path.join(case, "analysis_000.ngma"), self.start_analysis)
        self.changed = True
        self.say("Forecast from the %s: computed in %.0f s" % (source, entry["seconds"]))

    def verify(self, now):
        """Score stored forecasts against the analyses for the hours that have passed."""
        done = {(s["start"], s["lead"]) for s in self.record["scores"]}
        for r in sorted(self.index["runs"], key=lambda r: r["id"]):
            start = from_rid(r["id"])
            meta = read_json(os.path.join(self.run_dir(r), "meta.json"))
            if not meta:
                continue
            for lead in verified_at(start):
                valid = start + dt.timedelta(hours=lead)
                # an analysis appears about three and a half hours after its time
                if str(lead) in r["verification"] or valid + dt.timedelta(hours=3) > now:
                    continue
                if not self.grid_analysis(valid, r["grid"]):
                    continue
                r["verification"][str(lead)] = self.analysis_name(valid, r["grid"])
                self.changed = True
                if (r["start"], lead) in done or not is_scored(r):
                    continue
                f = read_frame(self.chart(r, lead), meta)
                a = read_frame(self.analysis_path(valid, r["grid"]), meta)
                a0 = read_frame(self.analysis_path(start, r["grid"]), meta)
                if not (f and a and a0):
                    continue
                inner = scored_grid(meta)
                s = {"start": r["start"], "lead": lead}
                if meta["grids"][-1]["dx"] < SCORE_DX:
                    s["finest"] = round(meta["grids"][-1]["dx"] / 1000)       # km; the site marks where these begin
                s.update(score(meta, inner, f, a, a0))
                if inner > 0:
                    s["hemisphere"] = score(meta, 0, f, a, a0, area=None)
                self.record["scores"].append(s)
                self.say("Scored %s +%d h: pressure error %.1f hPa (no change %.1f), 500 mb %.0f m (no change %.0f)"
                         % (start.strftime("%H UTC %d %b"), lead, s["mslp"], s["mslp_nc"], s["z500"], s["z500_nc"]))
        self.record["scores"].sort(key=lambda s: (s["start"], s["lead"]))

    # -- the temperature at the airports -----------------------------------
    def airport_file(self, run, kind="json"):
        return os.path.join(self.run_dir(run), "airports." + kind)

    def learn_from_airports(self, stored, reports, now):
        """What the model gets wrong at the airports, brought up to date with the hours of the stored forecasts that have passed."""
        path = os.path.join(self.data, "airports", "past.npz")
        past = airports.Past.load(path, self.airports) or airports.Past.load(airports.START, self.airports) or airports.Past(self.airports)
        # twice a day is enough, and keeps down what is written to the repository
        if past.until and now - past.until < dt.timedelta(hours=12) and not any(is_scored(self.run(name)) for name in self.at_airports):
            return past
        past.fade(now.replace(minute=0))
        for name, rows in stored.items():
            start, done = from_rid(name), past.learned.get(name, 0)
            hour = lambda h: start + dt.timedelta(hours=h)
            # an hour whose reports could not be had is waited for, but not for longer than half a day
            until = next((h - 1 for h in range(done + 1, HOURS + 1) if not reports.complete(hour(h)) and hour(h) > now - dt.timedelta(hours=12)), HOURS)
            x = airports.read_weather(self.airport_file(self.run(name), "npz"), self.airports) if until > done else None
            if x is not None:
                hours = range(done + 1, until + 1)
                seen = np.array([reports.at(hour(h)) for h in hours]).T
                past.learn(start, hours, airports.errors(rows["model"][:, hours], seen), x[:, hours])
                past.learned[name] = until
        past.learned = {name: h for name, h in past.learned.items() if from_rid(name) > now - dt.timedelta(days=10)}
        past.save(path)
        self.changed = True
        return past

    def correct_airports(self, now):
        """Correct the temperatures at the airports of the new forecasts by what the model got wrong there before, and score the
        older ones.  A corrected forecast is stored once and not changed later."""
        folder = os.path.join(self.data, "airports")
        os.makedirs(folder, exist_ok=True)
        stored = {}                     # the forecasts that count, with what they say at the airports
        for r in self.index["runs"]:
            if is_scored(r) and r.get("airports") and r["id"] not in self.at_airports:
                rows = airports.read_rows(self.airport_file(r), self.airports)
                if rows and {"model", "corrected"} <= set(rows[0]):
                    stored[r["id"]] = rows[0]

        reports = airports.Reports(self.airports, os.path.join(folder, "measured.json"))
        first = min([from_rid(r["id"]) for r in self.index["runs"] if r.get("airports") or r["id"] in self.at_airports] + [now]).replace(minute=0)
        new, problem = reports.update(max(first, now.replace(minute=0) - dt.timedelta(days=4)), now)
        if problem:
            self.say("Reports of the airports: %s" % problem)
        reports.save()

        past = self.learn_from_airports(stored, reports, now)
        for name, rows in self.at_airports.items():
            run, start = self.run(name), from_rid(name)
            # the newest of the first hours that were measured already when the forecast was made
            age = max([h for h in range(airports.KNOWN + 1) if start + dt.timedelta(hours=h) in reports.hours], default=0)
            latest = airports.errors(rows["t"][:, age], reports.at(start + dt.timedelta(hours=age)))
            corrected = rows["t"] - self.correction.error(past, rows, start, age, latest)
            airports.write_rows(self.airport_file(run), self.airports, {"model": rows["t"], "corrected": corrected}, start=iso(start), age=age)
            if is_scored(run):
                airports.write_weather(self.airport_file(run, "npz"), airports.weather(rows), self.airports)
            run["airports"] = True
        if new or self.at_airports:
            self.changed = True
            self.say("Airports: %d new hour%s of reports, %d forecast%s corrected"
                     % (new, "" if new == 1 else "s", len(self.at_airports), "" if len(self.at_airports) == 1 else "s"))

        done = {(s["start"], s["lead"]) for s in self.record["airports"]}
        for name, rows in stored.items():
            run, start = self.run(name), from_rid(name)
            if from_iso(run["made"]) > start + dt.timedelta(hours=6):
                continue                # made up for later on, when more was known than there would have been in time
            for a, b in AIRPORT_LEADS:
                times = [start + dt.timedelta(hours=h) for h in range(a, b + 1)]
                if (run["start"], b) in done or not all(map(reports.complete, times)):
                    continue
                seen, part = np.array([reports.at(t) for t in times]).T, slice(a, b + 1)
                error = airports.errors(rows["model"][:, part], seen)
                ok, rms = np.isfinite(error), lambda e: round(float(np.sqrt(np.mean(e[ok] ** 2))), 3)
                if ok.any():
                    s = {"start": run["start"], "lead": b, "n": int(ok.sum()), "model": rms(error), "corrected": rms(rows["corrected"][:, part] - seen)}
                    self.record["airports"].append(s)
                    self.changed = True
                    self.say("Airports %s +%d to +%d h: temperature error %.2f, uncorrected %.2f"
                             % (start.strftime("%H UTC %d %b"), a, b, s["corrected"], s["model"]))
        self.record["airports"].sort(key=lambda s: (s["start"], s["lead"]))

    # -- the original NGM, for the comparison ------------------------------
    def original_dir(self, start):
        """Where the original NGM's forecast from one start is kept: beside the stored forecast from
        that start, or for this session only when that one has been dropped already."""
        stored = self.run(rid(start))
        return os.path.join(self.data, "runs", rid(start), "original") if stored \
            else os.path.join(self.work, "past_" + rid(start))

    def run_original(self, start):
        """Run the original NGM from one analysis and keep the charts that are scored."""
        out, dst = os.path.join(self.work, "original_" + rid(start)), self.original_dir(start)
        meta, _ = self.model(self.download(start), out, HOURS, "original")
        os.makedirs(dst, exist_ok=True)
        for h in [0] + LEADS:
            pack_frame(os.path.join(out, "f_%03d.bin" % h), os.path.join(dst, "f_%03d.json" % h), meta, SCORED)
        shutil.rmtree(out)
        meta["fields"] = [f for f in meta["fields"] if f in SCORED]
        meta["made"] = iso(dt.datetime.now(UTC))
        write_json(os.path.join(dst, "meta.json"), meta, indent=1)      # last, so that it vouches for the rest

    def originals(self):
        """Run the original NGM from every start that still lacks it, the newest first.  That is one
        start in an ordinary pass; earlier ones are caught up on."""
        have, want = {}, {r["start"]: set(LEADS) for r in self.index["runs"] if is_scored(r)}
        for s in self.record["original"]:
            have.setdefault(s["start"], set()).add(s["lead"])
        for s in self.record["scores"]:
            want.setdefault(s["start"], set()).add(s["lead"])
        todo = [from_iso(t) for t in sorted(want, reverse=True) if want[t] - have.get(t, set())]
        todo = [t for t in todo if not os.path.exists(os.path.join(self.original_dir(t), "meta.json"))]
        t0 = time.monotonic()
        made = len(self.in_batches("Original NGM", todo, self.run_original))
        if made:
            self.changed = True
            self.say("Original NGM: computed %d forecast%s in %.0f s" % (made, "" if made == 1 else "s", time.monotonic() - t0))

    def original_analysis(self, when):
        """The analysis for one time as the original NGM's own grids and layers hold it."""
        if when not in self.on_original:
            self.on_original[when] = self.on_grids(self.download(when), "original")
        return self.on_original[when]

    def verify_original(self):
        """Score the original NGM wherever the modern mode has been scored: the same starts and lead
        times, against the same analyses and over the same area."""
        done, new = {(s["start"], s["lead"]) for s in self.record["original"]}, 0
        for s in self.record["scores"]:
            start, lead = from_iso(s["start"]), s["lead"]
            src = self.original_dir(start)
            meta = None if (s["start"], lead) in done else read_json(os.path.join(src, "meta.json"))
            if not meta:
                continue
            valid = start + dt.timedelta(hours=lead)
            try:
                ameta, a = self.original_analysis(valid)
            except fetch_gfs.NotAvailable:
                continue
            if grid_key(ameta) != grid_key(meta):
                continue
            f, a0 = [read_frame(os.path.join(src, "f_%03d.json" % h), meta) for h in (lead, 0)]
            if not (f and a0):
                continue
            inner = scored_grid(meta)
            o = {"start": s["start"], "lead": lead}
            if from_iso(meta["made"]) > valid:
                o["hindcast"] = True        # computed after the hours it is for
            o.update(score(meta, inner, f, a, a0))
            if inner > 0:
                o["hemisphere"] = score(meta, 0, f, a, a0, area=None)
            self.record["original"].append(o)
            new += 1
        if new:
            self.changed = True
            self.say("Original NGM: %d new score%s" % (new, "" if new == 1 else "s"))
        self.record["original"].sort(key=lambda s: (s["start"], s["lead"]))

    # -- the GFS itself, for the comparison --------------------------------
    def gfs_scores(self, valid, leads):
        """Score the GFS's own forecasts for one time.  They are taken onto the modern mode's grids and
        layers, as the analyses are, and scored on the same one of them."""
        _, a = self.on_grids(self.download(valid))
        out = []
        for lead in leads:
            with tempfile.TemporaryDirectory(dir=self.work) as case:
                try:
                    fetch_gfs.fetch_analysis(valid, os.path.join(case, "analysis_000.ngma"), quiet=True, lead=lead)
                except fetch_gfs.NotAvailable as e:
                    self.say("GFS: %s" % e)
                    continue
                meta, f = self.on_grids(case)
            s = {"start": iso(valid - dt.timedelta(hours=lead)), "lead": lead}
            s.update(score(meta, scored_grid(meta), f, a))
            out.append(s)
        return out

    def verify_gfs(self):
        """Score the GFS wherever the modern mode has been scored: the same starts and lead times, against
        the same analyses and over the same area.  Its forecasts stay in NOAA's archive, so they are not
        stored here."""
        done, todo = {(s["start"], s["lead"]) for s in self.record["gfs"]}, {}
        for s in self.record["scores"]:
            if (s["start"], s["lead"]) not in done:
                todo.setdefault(from_iso(s["start"]) + dt.timedelta(hours=s["lead"]), []).append(s["lead"])
        some = self.in_batches("GFS", sorted(todo, reverse=True), lambda valid: self.gfs_scores(valid, todo[valid]))
        new = [s for scores in some for s in scores]
        if new:
            self.changed = True
            self.record["gfs"] = sorted(self.record["gfs"] + new, key=lambda s: (s["start"], s["lead"]))
            self.say("GFS: %d new score%s" % (len(new), "" if len(new) == 1 else "s"))

    def prune(self, keep, scored, now):
        """Keep the newest forecasts, and of those that go into the track record some more: older ones go
        once scored (or once too old to be scored).  Only the newest keep a chart for every hour, and
        only the very newest what is in ALSO."""
        runs, kept = self.index["runs"], []
        record = [r["id"] for r in runs if is_scored(r)]
        for i, r in enumerate(runs):
            full = all(str(lead) in r["verification"] for lead in LEADS)
            stale = now - from_rid(r["id"]) > dt.timedelta(days=7)
            if i:
                self.drop_extras(r)
            if i < keep or r["id"] in record[:scored] or (r["id"] in record and not (full or stale)):
                kept.append(r)
                if i >= HOURLY and r["every"] < THINNED:
                    for h in [h for h in r["frames"] if h % THINNED]:
                        os.remove(self.chart(r, h))
                    r["every"], r["frames"] = THINNED, [h for h in r["frames"] if h % THINNED == 0]
                    self.changed = True
        self.index["runs"] = kept
        # nothing stays on disk that the index does not point to
        used = {self.run_dir(r) for r in kept} | {self.brief_dir(r) for r in kept if r["every"] < THINNED}
        for part in ("runs", "brief"):
            for name in os.listdir(os.path.join(self.data, part)):
                path = os.path.join(self.data, part, name)
                if path not in used and name != "start":
                    shutil.rmtree(path, ignore_errors=True)
                    self.changed = True
        used = {os.path.basename(v) for r in kept for v in list(r["verification"].values()) + [r["start_analysis"]]}
        for name in os.listdir(os.path.join(self.data, "analyses")):
            if name not in used:
                os.remove(os.path.join(self.data, "analyses", name))
                self.changed = True

    def save(self):
        newest = self.index["runs"][0] if self.index["runs"] else None
        for r in self.index["runs"]:
            r.pop("analysis", None)
        if newest and os.path.exists(self.start_analysis):
            j = read_json(self.start_analysis) or {}
            if j.get("date") == [int(newest["id"][0:4]), int(newest["id"][4:6]), int(newest["id"][6:8]), int(newest["id"][8:10])]:
                newest["analysis"] = "start/analysis.json"
        self.index["source"] = fetch_gfs.SOURCE_TEXT
        self.index["leads"] = LEADS
        if self.changed:
            self.index["updated"] = iso(dt.datetime.now(UTC))
        write_json(os.path.join(self.data, "index.json"), self.index, indent=1)
        write_json(os.path.join(self.data, "record.json"), self.record, indent=0)


def build_site(live, site):
    """The web page plus the stored data, as one folder for a static host."""
    web = os.path.join(ROOT, "web")
    os.makedirs(site, exist_ok=True)
    for name in os.listdir(web):
        src, dst = os.path.join(web, name), os.path.join(site, name)
        if os.path.isdir(src):
            shutil.rmtree(dst, ignore_errors=True)
            shutil.copytree(src, dst)
        else:
            shutil.copy2(src, dst)
    out = os.path.join(site, "live")
    shutil.rmtree(out, ignore_errors=True)
    # the page shows the original NGM's scores, not its charts
    shutil.copytree(live.data, out, ignore=shutil.ignore_patterns(".git", "*.part", "*.npz", "original", "brief"))
    os.makedirs(os.path.join(out, "airports"), exist_ok=True)
    write_json(os.path.join(out, "airports", "list.json"), live.airports.listing(), separators=(",", ":"))
    shutil.copytree(os.path.dirname(live.start_analysis), os.path.join(out, "start"))
    for r in live.index["runs"]:
        if os.path.isdir(live.brief_dir(r)):
            shutil.copytree(live.brief_dir(r), os.path.join(out, "runs", r["id"]), dirs_exist_ok=True)
    write_json(os.path.join(site, "config.json"), {"mode": "browser"})
    open(os.path.join(site, ".nojekyll"), "w").close()      # tells GitHub Pages to serve the files as they are


def main():
    ap = argparse.ArgumentParser(description="Make the newest live forecast, score the old ones, build the site")
    ap.add_argument("--data", required=True, help="folder that holds the stored forecasts and the track record")
    ap.add_argument("--site", help="also assemble the static site (web page plus data) in this folder")
    ap.add_argument("--cycle", default="latest", help="start time such as 2026-12-01T12, or latest (default)")
    ap.add_argument("--backfill", type=int, default=24, metavar="HOURS",
                    help="also make the forecasts that are missing from this many hours before (default 24; "
                         "beyond 12 only those from 00 and 12 UTC)")
    ap.add_argument("--keep", type=int, default=8, help="how many forecasts to keep (default 8, one day)")
    ap.add_argument("--keep-scored", type=int, default=6,
                    help="how many of those from 00 and 12 UTC to keep (default 6, three days)")
    ap.add_argument("--catch-up", type=float, default=20, metavar="MINUTES",
                    help="how long to go on filling in earlier starts that the original NGM or the GFS lacks scores for (default 20)")
    ap.add_argument("--no-forecast", action="store_true", help="only score, prune and build the site")
    ap.add_argument("--ngm", default=os.path.join(ROOT, "ngm"), help="the model program (default ./ngm)")
    ap.add_argument("--now", help="pretend it is this UTC time, such as 2026-12-02T04:17 (for testing)")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()
    if not a.no_forecast and not os.path.exists(a.ngm):
        sys.exit("build the model first (make)")
    if not 0 <= a.backfill <= 720 or a.keep < 1 or a.keep_scored < 0:
        sys.exit("--backfill must be 0 to 720 hours, --keep at least 1 and --keep-scored at least 0")

    now = dt.datetime.now(UTC).replace(tzinfo=None, second=0, microsecond=0)
    if a.now:
        try:
            now = dt.datetime.strptime(a.now, "%Y-%m-%dT%H:%M")
        except ValueError:
            sys.exit("--now must look like 2026-12-02T04:17")
    os.makedirs(a.data, exist_ok=True)
    with tempfile.TemporaryDirectory() as work:
        live = Live(a.data, work, a.ngm, a.quiet, a.catch_up)
        if not a.no_forecast:
            newest = now if a.cycle == "latest" else fetch_gfs.parse_time(a.cycle, 3)
            todo = fetch_gfs.due(newest, a.backfill, {r["id"]: r.get("lead", 0) for r in live.index["runs"]})
            if todo and not live.forecasts(todo):
                sys.exit("None of the forecasts could be made: " + "; ".join(live.notes[-len(todo):]))
            if not live.index["runs"]:
                sys.exit("No GFS data to start from could be found; the servers may be down")
            live.originals()
        try:
            live.verify(now)
            live.verify_original()
            live.verify_gfs()
        except (OSError, RuntimeError) as e:
            # scoring can wait for the next run; the forecast itself still goes out
            live.say("Scoring was cut short: %s" % e)
        try:
            live.correct_airports(now)
        except (OSError, RuntimeError, ValueError, KeyError) as e:
            live.say("The airports have to wait: %s" % e)
        live.prune(a.keep, a.keep_scored, now)
        live.save()
    if a.site:
        build_site(live, a.site)

    if not live.changed:
        live.say("Nothing new: the newest forecast is already stored.")
    runs = live.index["runs"]
    lines = ["Stored forecasts: %d, newest from %s. Track record: %d scores, %d of the original NGM and %d of the GFS."
             % (len(runs), from_rid(runs[0]["id"]).strftime("%H UTC %d %b %Y") if runs else "none",
                len(live.record["scores"]), len(live.record["original"]), len(live.record["gfs"]))]
    if not a.quiet:
        print(lines[0])
    out = os.environ.get("GITHUB_OUTPUT")
    if out:
        with open(out, "a") as f:
            f.write("changed=%s\n" % ("true" if live.changed else "false"))
            f.write("newest=%s\n" % (runs[0]["id"] if runs else ""))
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a") as f:
            f.write("### Live forecast\n\n" + "\n".join("- " + n for n in live.notes + lines) + "\n")


if __name__ == "__main__":
    main()
