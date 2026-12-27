#!/usr/bin/env python3
"""
make_terrain.py - build src/ngm_terrain.c, the mountains under the modern mode's nested grids.

    pip install numpy eccodes
    python3 tools/make_terrain.py

For every point of grid C, and of the wider inner grid of the 1991 set-up, this works out
the mean height of the land in the grid box around the point.  The heights are the GFS's
own, which it gives every quarter of a degree: one field of about 1 MB from NOAA's open
data.  The model adds grid B's from the same table.

A filter then takes out waves two grid lengths long, which the model's differences cannot
handle, and weakens the next longer ones: a wave four grid lengths long keeps 75% of its
height, one of six 94%.  The smoothing of the original mode leaves them 25% and 56%.

Last, the steepest slopes south of 32N are eased, because the model rains far too much on
them.  At its full height, Mexico's western escarpment got up to 74 mm in two days of July
1993, where ERA5 has at most 34 mm.  Farther north steep slopes did no such harm, in four
summer cases and fifteen winter storms.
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
DX = 363018.56 / 4                  # grid C's spacing on the map
NX, NY, I0, J0 = 149, 128, -66, -110                # the table's size, and its first point in steps from the pole
PER_BOX = 10                        # samples along each side of a box
ORDER = 2                           # the filter keeps 1 - sin(k dx / 2)^(2 * ORDER) of a wave
STEEPEST = 400                      # metres by which neighbouring points may differ,
SOUTH = 32.0                        # if both lie south of this latitude


def heights(when):
    """The GFS's surface height in metres: (field [lat, lon] from the south, spacing in degrees)."""
    url = FIELD.format(ymd=when.strftime("%Y%m%d"), hh=when.strftime("%H"))
    row = next(r for r in fetch_gfs.read_index(url) if (r["var"], r["level"]) == ("HGT", "surface"))
    z, lat, lon = fetch_gfs.decode(fetch_gfs.http_get(url, (row["start"], row["end"])))
    if lat[0] != -90 or lon[0] != 0 or z.shape != (721, 1440):
        sys.exit("the GFS file is not laid out as expected")
    return z, 0.25


def latitude(x, y):
    r2 = x * x + y * y
    return np.degrees(np.arcsin((RE * RE - r2) / (RE * RE + r2)))


def sample(z, step, x, y):
    """Heights at map positions, between the four values around each."""
    lat = latitude(x, y)
    lon = np.degrees(np.arctan2(y, x)) + 90.0 + LONC
    fj, fi = (lat + 90.0) / step, (lon % 360.0) / step
    j, i = np.minimum(fj.astype(int), z.shape[0] - 2), fi.astype(int)
    b, a = fj - j, fi - i
    i, i1 = i % z.shape[1], (i + 1) % z.shape[1]
    return (1 - b) * ((1 - a) * z[j, i] + a * z[j, i1]) + b * ((1 - a) * z[j + 1, i] + a * z[j + 1, i1])


def box_means(z, step):
    at = (np.arange(PER_BOX) + 0.5) / PER_BOX - 0.5
    x = (I0 + np.arange(NX)[:, None] + at).ravel() * DX
    y = (J0 + np.arange(NY)[:, None] + at).ravel() * DX
    s = sample(z, step, *np.meshgrid(x, y))
    return s.reshape(NY, PER_BOX, NX, PER_BOX).mean(axis=(1, 3))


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


def without_cliffs(h):
    """Ease every step higher than STEEPEST between neighbours in the south.  Both ends move by the
    same amount, so that the land keeps its volume."""
    h = h.copy()
    south = latitude(*np.meshgrid((I0 + np.arange(NX)) * DX, (J0 + np.arange(NY)) * DX)) < SOUTH
    worst = STEEPEST
    while worst >= 1:
        worst = 0.0
        for a, s in ((h, south), (h.T, south.T)):       # steps along y, then along x
            for first in (0, 1):                # every second step at a time: no point moves twice
                low, high = a[first:-1:2], a[first + 1::2]
                over = high - low
                over -= np.clip(over, -STEEPEST, STEEPEST)
                over *= s[first:-1:2] & s[first + 1::2]
                low += over / 2
                high -= over / 2
                worst = max(worst, np.abs(over).max())
    return h


def main():
    ap = argparse.ArgumentParser(description="Build src/ngm_terrain.c from the GFS's surface heights")
    ap.add_argument("--date", default="latest", help="GFS analysis to take the heights from, such as 2026-12-27T12 (default latest)")
    ap.add_argument("--out", default=os.path.join(ROOT, "src", "ngm_terrain.c"))
    a = ap.parse_args()
    when = fetch_gfs.latest_cycle() if a.date == "latest" else dt.datetime.strptime(a.date, "%Y-%m-%dT%H")
    h = np.maximum(without_shortest(box_means(*heights(when))), 0.0)
    h = np.rint(without_cliffs(h)).astype(int)
    with open(a.out, "w") as f:
        f.write("/*\n * ngm_terrain.c - mean height of the land (m) around each point of grid C and of the 1991 inner grid.\n"
                " *\n * Made by tools/make_terrain.py from the surface heights of the GFS (NOAA / NCEP).  Do not edit.\n */\n"
                '#include "ngm.h"\n\nconst short ngm_terrain[NGM_TERRAIN_NY][NGM_TERRAIN_NX] = {\n')
        for row in h:
            text, lines = "", []
            for v in row:
                if len(text) > 110:
                    lines.append(text)
                    text = ""
                text += "%d," % v
            f.write("{" + "\n ".join(lines + [text.rstrip(",")]) + "},\n")
        f.write("};\n")
    print("wrote %s: %d by %d points, highest %d m" % (a.out, NX, NY, h.max()))


if __name__ == "__main__":
    main()
