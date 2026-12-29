#!/usr/bin/env python3
"""
learn.py - find out what the Updated NGM gets wrong every time, and write src/ngm_learned.c, which takes it out.

    pip install numpy numcodecs
    make && python3 tools/learn.py --work learning --jobs 4

For each date in DATES this fetches ERA5's analyses, one every six hours for two days (fetch_era5.py), and lets the
model follow them (--follow, see src/ngm_learn.c).  What that takes, on average over the two days, is what the model
lacks.  On one date about half of it is chance.  The dates are six in every month, spread over the years 1981 to 2020 by lot,
from 00 and 12 UTC alike, and at least twelve days from any date that this project tests its forecasts on.

A fit over all dates gives a mean, a wave of one year and one of half a year for every field, layer and place, each made
smaller by as much of it as chance alone would give.  Seven tenths of that go into the table.  It keeps them as a sum of
patterns on the map (a singular value decomposition), as many as it takes for all but a small part of the energy.  With 80
of them the table tells as much about dates that were left out of the fit as with all.

Everything is kept in the work directory, some 50 MB for each date, and a second call goes on where the first one stopped.
One date takes three to four minutes on one processor core.  The table belongs to the model it was learned from: after a
change of the physics or the grids delete the notes in the work directory (the cases can stay) and run this again.
Then build the program anew (make, and make wasm for the page).
"""
import argparse
import concurrent.futures
import datetime as dt
import glob
import json
import os
import shutil
import subprocess
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATES = """
1981-01-04T00 1991-01-13T12 1995-01-22T00 2005-01-05T12 2009-01-14T00 2019-01-23T12
1992-02-09T12 2002-02-18T00 2006-02-27T12 2016-02-10T00 2020-02-19T12 1989-02-02T00
2003-03-14T00 2013-03-23T12 2017-03-06T00 1986-03-15T12 1990-03-24T00 2000-03-07T12
2014-04-19T12 1983-04-02T00 1987-04-11T12 1997-04-20T00 2001-04-03T12 2011-04-12T00
1984-05-24T00 1994-05-07T12 1998-05-16T00 2008-05-25T12 2012-05-08T00 1981-05-17T12
1995-06-03T12 2005-06-12T00 2009-06-21T12 2019-06-04T00 1982-06-13T12 1992-06-22T00
2006-07-08T00 2016-07-17T12 2020-07-26T00 1989-07-09T12 1996-07-18T00 2003-07-27T12
2017-08-13T12 1986-08-22T00 1990-08-05T12 2000-08-14T00 2004-08-23T12 2014-08-06T00
1987-09-18T00 1997-09-27T12 2001-09-10T00 2011-09-19T12 2015-09-02T00 1984-09-11T12
1998-10-23T12 2008-10-06T00 2012-10-15T12 1981-10-24T00 1985-10-07T12 1995-10-16T00
2012-11-02T00 2019-11-11T12 1982-11-20T00 1992-11-03T12 1996-11-12T00 2006-11-21T12
2020-12-07T12 1989-12-16T00 1993-12-25T12 2003-12-08T00 2010-12-17T12 2017-12-26T00
""".split()
HOURS, WITHIN = 48, 6       # length of a run, and the time within which it is drawn to the analyses
LAYOUT = 7                  # the modern mode's grids without the finest, which takes two thirds of the time
APART = 4                   # the table's points are as many grid lengths of the outermost grid apart
WIDTH = 2.0                 # width of the smoothing (standard deviation, in the same grid lengths)
# A run starts at the analysis, and at first nothing draws it.  After t hours it is short of the full strength by
# exp(-t / WITHIN).  This is what it has on average over the quarters of the day, where hours 3 to 6 count twice because
# the digital filter goes over them twice:
_t = np.concatenate([np.arange(0, 6, 0.1), np.arange(3, HOURS, 0.1)]) + 0.05
SHORT = np.mean([np.mean(1 - np.exp(-_t[_t % 24 // 6 == i] / WITHIN)) for i in range(4)])
# the layers of the modern mode, from the top down, as parts of the surface pressure (src/ngm_core.c)
THICK = [0.023, 0.025, 0.027, 0.030, 0.033, 0.037, 0.041, 0.045, 0.051, 0.056, 0.063, 0.069, 0.069,
         0.063, 0.056, 0.051, 0.045, 0.041, 0.037, 0.033, 0.030, 0.027, 0.025, 0.016, 0.007]
# How much of what the runs say goes into the table.  With all of it the forecasts were as good after a day, but not after two, in
# eight winter cases and four from the warm half of the year: the errors would not have gone on growing at the same pace.
DOSE = 0.7
LEFT_OUT = 0.03             # the part of the energy that the patterns may leave out


def name(date):
    return "t" + date.replace("-", "").replace("T", "")


def write_notes(run, out):
    """Smooth what a run has noted and keep every fourth point of it."""
    with open(os.path.join(run, "meta.json")) as f:
        meta = json.load(f)
    g, rows = meta["grids"][0], 1 + 4 * meta["nz"]
    taken = np.fromfile(os.path.join(run, "taken.bin"), "<f4").reshape(4, rows, g["ny"], g["nx"]).astype(float)
    # smooth it, without what lies beyond the edge of the model
    n = g["nx"]
    at = np.arange(n) - (n - 1) / 2
    blur = np.exp(-0.5 * ((at[:, None] - at[None]) / WIDTH) ** 2) * (abs(at[:, None] - at[None]) <= 4 * WIDTH)
    inside = (at[:, None] ** 2 + at[None] ** 2 < (np.cos(np.radians(17)) / (1 - np.sin(np.radians(17))) * meta["re"] / g["dx"]) ** 2) * 1.0
    first = (n - 1) // 2 % APART
    pick = blur[first::APART]
    small = np.einsum("jm,qrmn,in->qrji", pick, taken * inside, pick, optimize=True) / (pick @ inside @ pick.T + 1e-3)
    np.savez_compressed(out + ".part.npz", taken=small.astype("f4"), start=meta["start"], re=meta["re"], apart=APART * g["dx"])
    os.replace(out + ".part.npz", out)


def learn_from(date, work, exe):
    """The notes of one date: a file with the changes per day for each quarter of the day, [quarter, row, y, x]."""
    out = os.path.join(work, "notes", name(date) + ".npz")
    if os.path.exists(out):
        return out
    case, run = os.path.join(work, "cases", name(date)), os.path.join(work, "runs", name(date))
    if not os.path.exists(os.path.join(case, "case.json")):
        subprocess.run([sys.executable, os.path.join(ROOT, "tools", "fetch_era5.py"), date, "--hours", str(HOURS), "--step", "6",
                        "--out", case, "--cache", case + ".cache"], check=True, stdout=subprocess.DEVNULL)
        shutil.rmtree(case + ".cache", ignore_errors=True)
    os.makedirs(run, exist_ok=True)
    subprocess.run([exe, "--case", case, "--out", run, "--hours", str(HOURS), "--every", "6", "--layout", str(LAYOUT),
                    "--follow", str(WITHIN), "--quiet"], check=True, stdout=subprocess.DEVNULL)
    write_notes(run, out)
    for path in glob.glob(os.path.join(run, "*")):
        os.remove(path)
    return out


def waves(day):
    """The mean, and the waves of one year and of half a year, at a day of the year (src/ngm_learn.c has the same)."""
    a = 2 * np.pi * np.atleast_1d(day) / 365.25
    return np.stack([np.ones_like(a), np.cos(a), np.sin(a), np.cos(2 * a), np.sin(2 * a)], axis=1)


def day_of_year(start):
    """The day a day into the run, 1 at the start of 2 January, in a year without a 29 February"""
    t = dt.datetime.fromisoformat(start.replace("Z", "+00:00"))
    return [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334][t.month - 1] + t.day + t.hour / 24


def read(paths):
    """The notes of many dates: the days of the year, the changes per day [date, quarter, row, y, x], and the map."""
    notes = [np.load(p) for p in paths]
    return (np.array([day_of_year(str(d["start"])) for d in notes]), np.stack([d["taken"] for d in notes]),
            float(notes[0]["re"]), float(notes[0]["apart"]))


def on_map(n, re, apart):
    """The latitude of the points, and the area that each stands for"""
    x = (np.arange(n) - (n - 1) / 2) * apart
    r2 = x[:, None] ** 2 + x[None] ** 2
    return np.degrees(np.arcsin((re * re - r2) / (re * re + r2))), (2 / (1 + r2 / re ** 2)) ** 2


def fit(days, taken, re, apart):
    """[wave, row, y, x] from [date, row, y, x].  What the dates leave of the fit tells how large each wave of a row would
    come out by chance alone, over the map as a whole; it gets smaller in the ratio that this makes likely."""
    basis = waves(days)
    solve = np.linalg.pinv(basis)
    c = np.tensordot(solve, taken, axes=1)
    lat, area = on_map(taken.shape[-1], re, apart)
    area = np.where(lat > -10, area, 0)
    rest = ((taken - np.tensordot(basis, c, axes=1)) ** 2).sum(axis=0) / (len(days) - basis.shape[1])
    chance = (solve ** 2).sum(axis=1)[:, None] * (rest * area).sum(axis=(1, 2))[None]
    size = (c ** 2 * area).sum(axis=(2, 3))
    for w in ([0], [1, 2], [3, 4]):
        c[w] *= np.clip(1 - chance[w].sum(axis=0) / size[w].sum(axis=0), 0, 1)[None, :, None, None]
    return c * DOSE / SHORT


def units(thick):
    """What counts as much as 1 K/day in the energy of the air, for each row, and the share of a layer in it"""
    cp, r, lv, t = 1004.64, 287.04, 2.5e6, 280.0
    middle = np.cumsum(thick) - np.array(thick) / 2
    unit = [100000 / t * np.sqrt(cp / r)]
    for s in middle:
        unit += [np.sqrt(cp / t), np.sqrt(cp / t), s ** (-r / cp), cp / lv]
    return np.array(unit), np.array([1.0] + [d for d in thick for _ in range(4)])


def patterns(fitted, thick, re, apart):
    """The fit as a sum of few patterns: (unit [row], weight [pattern, row, wave], pattern [pattern, y, x])"""
    unit, share = units(thick)
    n = fitted.shape[-1]
    lat, area = on_map(n, re, apart)
    area = np.where(lat > -20, area * np.clip((lat + 30) / 50, 0.1, 1), 0)
    scale = (np.sqrt(share)[None, :] / unit[None, :])[..., None]
    a = (fitted.reshape(fitted.shape[0], len(unit), -1) * scale * np.sqrt(area).ravel()).reshape(-1, n * n)
    u, s, vt = np.linalg.svd(a, full_matrices=False)
    many = int(np.searchsorted(np.cumsum(s ** 2) / np.sum(s ** 2), 1 - LEFT_OUT)) + 1
    p = np.where(area.ravel() > 0, vt[:many] / np.sqrt(np.maximum(area.ravel(), 1e-9)), 0)
    top = abs(p).max(axis=1)
    w = (u[:, :many] * s[:many]).reshape(fitted.shape[0], len(unit), many) / scale * top
    return w.transpose(2, 1, 0), np.round(p / top[:, None] * 127).reshape(many, n, n).astype(int)


def rows_of(numbers, width=132):
    lines, line = [], ""
    for v in numbers:
        t = "%d," % v
        if len(line) + len(t) > width:
            lines.append(line)
            line = ""
        line += t
    return "\n".join(lines + [line])


def write(path, w, p, layers, dates):
    """The table as a C file"""
    unit = abs(w).max(axis=(0, 2)) / 32767
    whole = np.round(w / unit[None, :, None]).astype(int)
    with open(path, "w") as f:
        f.write("""/*
 * ngm_learned.c - what the model lacks, as ngm_learn.c describes it: the change of each field in a day
 *
 * It is a sum of patterns on the map (from -127 to 127), each with five weights, for the waves of the year, for every row: the
 * surface pressure (Pa), and then from the top down the winds along the grid (m/s), the potential temperature (K) and the moisture
 * (kg/kg) of every layer.  A weight counts in the unit of its row.
 *
 * Made by tools/learn.py from %d runs that followed ERA5's analyses.  Do not edit.
 */
#include "ngm.h"

const int ngm_learned_side = %d, ngm_learned_layers = %d, ngm_learned_patterns = %d;

const float ngm_learned_unit[] = {
%s
};

""" % (dates, p.shape[-1], layers, len(p), "\n".join(", ".join("%.4ef" % (v / 127) for v in unit[i:i + 8]) + "," for i in range(0, len(unit), 8))))
        f.write("const short ngm_learned_weight[] = {\n%s\n};\n\n" % rows_of(whole.ravel()))
        f.write("const signed char ngm_learned_pattern[] = {\n%s\n};\n" % rows_of(p.ravel()))


def main():
    ap = argparse.ArgumentParser(description="Learn what the Updated NGM gets wrong every time.")
    ap.add_argument("--work", required=True, help="directory for the analyses and the notes of the runs")
    ap.add_argument("--jobs", type=int, default=os.cpu_count(), help="dates to work on at a time")
    ap.add_argument("--exe", default=os.path.join(ROOT, "ngm"))
    ap.add_argument("--out", default=os.path.join(ROOT, "src", "ngm_learned.c"))
    a = ap.parse_args()
    for d in ("cases", "runs", "notes"):
        os.makedirs(os.path.join(a.work, d), exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
        paths = []
        for path in pool.map(lambda d: learn_from(d, a.work, a.exe), DATES):
            paths.append(path)
            print("%d of %d dates" % (len(paths), len(DATES)), flush=True)
    days, taken, re, apart = read(paths)
    w, p = patterns(fit(days, taken.mean(axis=1), re, apart), THICK, re, apart)
    write(a.out, w, p, len(THICK), len(paths))
    print("%s: %d patterns" % (a.out, len(p)))


if __name__ == "__main__":
    main()
