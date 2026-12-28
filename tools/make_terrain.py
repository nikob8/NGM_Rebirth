#!/usr/bin/env python3
"""
make_terrain.py - build src/ngm_terrain.c, the mountains and coasts under the modern mode's nested grids.

    pip install numpy eccodes
    python3 tools/make_terrain.py

For every point of the 91 km grids and of the 45 km grid, this works out the mean height of
the land in the grid box around the point, and how much of the box is land.  Both are the
GFS's own, which it gives every quarter of a degree: two fields of about 1 MB from NOAA's open
data.  The model works out those of its 182 km nest from the 91 km table.

A filter then takes waves two grid lengths long, which the model's differences cannot handle,
out of the heights, and weakens the next longer ones: a wave four grid lengths long keeps 75%
of its height, one of six 94%.  The smoothing of the original mode leaves them 25% and 56%.

Last, the steepest slopes south of 32N are eased, because the model rains far too much on
them.  At its full height, Mexico's western escarpment got up to 74 mm in two days of July
1993, where ERA5 has at most 34 mm.  Farther north steep slopes did no such harm, in four
summer cases and fifteen winter storms.  (Measured at 91 km; the 45 km grid has the same limit
to its slopes.)
"""
import argparse
import datetime as dt
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fetch_gfs                                    # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIELD = "https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.{ymd}/{hh}/atmos/gfs.t{hh}z.pgrb2.0p25.f000"
RE = 6.3712e6 * (1.0 + np.sin(np.radians(60.0)))    # the model's map: polar stereographic, true at 60N
LONC = -105.0
DX = 363018.56 / 4                  # the coarser table's spacing on the map
# each table: spacing in units of DX, points along x and y, and the first point in steps from the pole
TABLES = [(1.0, 149, 128, -66, -110),       # grid C of 1985, and the larger inner grid of 1991
          (0.5, 157, 153, -62, -190)]       # the grid that is twice as fine
PER_BOX = 10                        # samples along each side of a box
ORDER = 2                           # the filter keeps 1 - sin(k dx / 2)^(2 * ORDER) of a wave
STEEPEST = 400 / DX                 # the steepest slope between neighbouring points,
SOUTH = 32.0                        # if both lie south of this latitude


def surface(when, var):
    """HGT, the GFS's surface height in metres, or LAND, 1 on land and 0 on the sea and on lakes:
    (field [lat, lon] from the south, spacing in degrees)."""
    url = FIELD.format(ymd=when.strftime("%Y%m%d"), hh=when.strftime("%H"))
    row = next(r for r in fetch_gfs.read_index(url) if (r["var"], r["level"]) == (var, "surface"))
    z, lat, lon = fetch_gfs.decode(fetch_gfs.http_get(url, (row["start"], row["end"])))
    if lat[0] != -90 or lon[0] != 0 or z.shape != (721, 1440):
        sys.exit("the GFS file is not laid out as expected")
    return z, 0.25


def latitude(x, y):
    r2 = x * x + y * y
    return np.degrees(np.arcsin((RE * RE - r2) / (RE * RE + r2)))


def sample(z, step, x, y):
    """Values at map positions, between the four around each."""
    lat = latitude(x, y)
    lon = np.degrees(np.arctan2(y, x)) + 90.0 + LONC
    fj, fi = (lat + 90.0) / step, (lon % 360.0) / step
    j, i = np.minimum(fj.astype(int), z.shape[0] - 2), fi.astype(int)
    b, a = fj - j, fi - i
    i, i1 = i % z.shape[1], (i + 1) % z.shape[1]
    return (1 - b) * ((1 - a) * z[j, i] + a * z[j, i1]) + b * ((1 - a) * z[j + 1, i] + a * z[j + 1, i1])


def box_means(z, step, dx, nx, ny, i0, j0):
    at = (np.arange(PER_BOX) + 0.5) / PER_BOX - 0.5
    x = (i0 + np.arange(nx)[:, None] + at).ravel() * dx
    y = (j0 + np.arange(ny)[:, None] + at).ravel() * dx
    s = sample(z, step, *np.meshgrid(x, y))
    return s.reshape(ny, PER_BOX, nx, PER_BOX).mean(axis=(1, 3))


def without_shortest(h):
    """Take out waves two grid lengths long, along x and then along y."""
    for axis in (1, 0):
        h = np.moveaxis(h, axis, 0).copy()
        d = h
        for _ in range(ORDER):
            e = np.zeros_like(d)
            e[1:-1] = 0.25 * (2.0 * d[1:-1] - d[:-2] - d[2:])
            d = e
        h[ORDER:-ORDER] -= d[ORDER:-ORDER]
        h = np.moveaxis(h, 0, axis)
    return h


def without_cliffs(h, dx, nx, ny, i0, j0):
    """Ease every slope steeper than STEEPEST between neighbours in the south.  Both ends move by the
    same amount, so that the land keeps its volume."""
    h = h.copy()
    south = latitude(*np.meshgrid((i0 + np.arange(nx)) * dx, (j0 + np.arange(ny)) * dx)) < SOUTH
    most = STEEPEST * dx
    worst = most
    while worst >= 1:
        worst = 0.0
        for a, s in ((h, south), (h.T, south.T)):       # steps along y, then along x
            for first in (0, 1):                # every second step at a time: no point moves twice
                low, high = a[first:-1:2], a[first + 1::2]
                over = high - low
                over -= np.clip(over, -most, most)
                over *= s[first:-1:2] & s[first + 1::2]
                low += over / 2
                high -= over / 2
                worst = max(worst, np.abs(over).max())
    return h


def main():
    ap = argparse.ArgumentParser(description="Build src/ngm_terrain.c from the GFS's surface heights and land mask")
    ap.add_argument("--date", default="latest", help="GFS analysis to take them from, such as 2026-12-27T12 (default latest)")
    ap.add_argument("--out", default=os.path.join(ROOT, "src", "ngm_terrain.c"))
    a = ap.parse_args()
    when = fetch_gfs.latest_cycle() if a.date == "latest" else dt.datetime.strptime(a.date, "%Y-%m-%dT%H")
    height, land = surface(when, "HGT"), surface(when, "LAND")
    with open(a.out, "w") as f:
        f.write("/*\n * ngm_terrain.c - mean height of the land (m) around each point of the modern mode's nested grids, and how\n"
                " * much of the box around the point is land, in twentieths: a none, b one, and so on to u, all of it.\n"
                " *\n * Made by tools/make_terrain.py from the surface heights and the land mask of the GFS (NOAA / NCEP).\n"
                " * Do not edit.\n */\n"
                '#include "ngm.h"\n')
        entries = []
        for name, (part, *table) in zip(("coarse", "fine"), TABLES):
            table = [part * DX] + table
            h = np.maximum(without_shortest(box_means(*height, *table)), 0.0)
            h = np.rint(without_cliffs(h, *table)).astype(int)
            f.write("\nstatic const short %s[%d][%d] = {\n" % (name, h.shape[0], h.shape[1]))
            for row in h:
                text, lines = "", []
                for v in row:
                    if len(text) > 110:
                        lines.append(text)
                        text = ""
                    text += "%d," % v
                f.write("{" + "\n ".join(lines + [text.rstrip(",")]) + "},\n")
            f.write("};\n")
            share = np.rint(20 * box_means(*land, *table)).astype(int)
            f.write("\nstatic const char %s_land[%d][%d] = {\n" % (name, h.shape[0], h.shape[1] + 1))
            for row in share:
                f.write('"%s",\n' % "".join(chr(ord("a") + v) for v in row))
            f.write("};\n")
            entries.append("    { %.2f, %d, %d, %d, %d, &%s[0][0], &%s_land[0][0] },\n" % (*table, name, name))
            print("%s table: %d by %d points at %.0f km, highest %d m, %.0f%% land"
                  % (name, table[1], table[2], table[0] / 1000, h.max(), 5 * share.mean()))
        f.write("\nconst NgmTerrain ngm_terrain[NGM_NTERRAIN] = {\n" + "".join(entries) + "};\n")
    print("wrote " + a.out)


if __name__ == "__main__":
    main()
