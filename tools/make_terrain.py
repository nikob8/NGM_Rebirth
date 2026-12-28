#!/usr/bin/env python3
"""
make_terrain.py - build src/ngm_terrain.c, the mountains and coasts under the modern mode's grids.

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

A second set of tables, for all the grids, tells how rough the land is within each box, for the
drag of the mountains that the grid cannot show (src/ngm_drag.c).  It is the spread of the GFS's
own heights, which are 13 km apart (another field of 2 MB), about the heights of the grid.  The
45 km grid gets at least as much of it as the 91 km table has at the same place.  Its own spread
is only half as large, partly because the GFS's heights leave out what is finer still, and
partly because a grid does not make the most of mountains that are only a few points wide.  With
two thirds of it the forecasts were 1 to 2% worse.

A third set tells how rough the plants make the land, for the drag on the wind near the ground:
from millimetres in the desert and on ice to a metre and more in a forest.  It is the GFS's own
roughness length, which it has from a map of vegetation and which is the same all year round.  A
box with fields and forest in it gets the length that slows the wind down as much as both
together.
"""
import argparse
import datetime as dt
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fetch_gfs                                    # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = "https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.{ymd}/{hh}/atmos/gfs.t{hh}z."
QUARTER = FILES + "pgrb2.0p25.f000"             # every quarter of a degree
OWN = FILES + "sfluxgrbf000.grib2"              # the model's own points, 13 km apart
RE = 6.3712e6 * (1.0 + np.sin(np.radians(60.0)))    # the model's map: polar stereographic, true at 60N
LONC = -105.0
DX = 363018.56 / 4                  # the coarser table's spacing on the map
# each table: spacing in units of DX, points along x and y, and the first point in steps from the pole
OUTER = (2.0, 145, 145, -72, -72)           # the hemispheric grid, for the roughness only
TABLES = [(1.0, 149, 133, -66, -110),       # grid C of 1985, the larger inner grid of 1991, and the still larger one of now
          (0.5, 281, 213, -124, -208)]      # the grid that is twice as fine
PER_BOX = 10                        # samples along each side of a box
ORDER = 2                           # the filter keeps 1 - sin(k dx / 2)^(2 * ORDER) of a wave
STEEPEST = 400 / DX                 # the steepest slope between neighbouring points,
SOUTH = 32.0                        # if both lie south of this latitude
SMOOTH = 20.0                       # land with less spread (m) than this counts as smooth
LEAST = 0.005                       # the least roughness length of land in the tables (m)
LOWEST = 90.0                       # height of the model's lowest layer (m)


def surface(when, var, url=QUARTER, shape=(721, 1440)):
    """HGT, the GFS's surface height in metres, or LAND, 1 on land and 0 on the sea and on lakes:
    (field [lat, lon] from the south, its first latitude, steps of latitude and of longitude)."""
    url = url.format(ymd=when.strftime("%Y%m%d"), hh=when.strftime("%H"))
    row = next(r for r in fetch_gfs.read_index(url) if (r["var"], r["level"]) == (var, "surface"))
    z, lat, lon = fetch_gfs.decode(fetch_gfs.http_get(url, (row["start"], row["end"])))
    if lat[0] > -89.9 or lon[0] != 0 or z.shape != shape:
        sys.exit("the GFS file is not laid out as expected")
    return z, lat[0], lat[1] - lat[0], 360.0 / shape[1]


def latitude(x, y):
    r2 = x * x + y * y
    return np.degrees(np.arcsin((RE * RE - r2) / (RE * RE + r2)))


def sample(field, x, y):
    """Values at map positions, between the four around each."""
    z, south, dlat, dlon = field
    lat = latitude(x, y)
    lon = np.degrees(np.arctan2(y, x)) + 90.0 + LONC
    fj, fi = np.minimum((lat - south) / dlat, z.shape[0] - 1), (lon % 360.0) / dlon
    j, i = np.minimum(fj.astype(int), z.shape[0] - 2), fi.astype(int)
    b, a = fj - j, fi - i
    i, i1 = i % z.shape[1], (i + 1) % z.shape[1]
    return (1 - b) * ((1 - a) * z[j, i] + a * z[j, i1]) + b * ((1 - a) * z[j + 1, i] + a * z[j + 1, i1])


def box_means(field, dx, nx, ny, i0, j0, per_box=PER_BOX):
    x, y = within_boxes(nx, per_box), within_boxes(ny, per_box)
    s = sample(field, *np.meshgrid((i0 + x) * dx, (j0 + y) * dx))
    return s.reshape(ny, per_box, nx, per_box).mean(axis=(1, 3))


def within_boxes(n, per_box):
    """The places of the samples in the boxes around n points, in grid lengths from the first point."""
    return (np.arange(n)[:, None] + (np.arange(per_box) + 0.5) / per_box - 0.5).ravel()


def between(h, x, y):
    """The heights h drawn on between their points, at x and y grid lengths from the first one."""
    i, j = np.clip(x.astype(int), 0, h.shape[1] - 2), np.clip(y.astype(int), 0, h.shape[0] - 2)
    a, b = np.clip(x - i, 0, 1), np.clip(y - j, 0, 1)[:, None]
    return ((1 - b) * ((1 - a) * h[j][:, i] + a * h[j][:, i + 1]) + b * ((1 - a) * h[j + 1][:, i] + a * h[j + 1][:, i + 1]))


def roughness(field, h, land, dx, nx, ny, i0, j0):
    """The spread (m) of the heights in the box around each point on land about the grid's own, h."""
    x, y = within_boxes(nx, 16), within_boxes(ny, 16)
    off = sample(field, *np.meshgrid((i0 + x) * dx, (j0 + y) * dx)) - between(h, x, y)
    return off.reshape(ny, 16, nx, 16).std(axis=(1, 3)) * (land > 0.5)


def nearest(field, x, y):
    """Values at map positions, from the nearest point."""
    z, south, dlat, dlon = field
    j = np.rint((latitude(x, y) - south) / dlat).astype(int)
    i = np.rint(((np.degrees(np.arctan2(y, x)) + 90.0 + LONC) % 360.0) / dlon).astype(int)
    return z[np.clip(j, 0, z.shape[0] - 1), i % z.shape[1]]


def cover(length, land, dx, nx, ny, i0, j0):
    """The roughness length (m) whose drag at the lowest layer is the mean over the land in the box; 0 without land."""
    x, y = np.meshgrid((i0 + within_boxes(nx, 16)) * dx, (j0 + within_boxes(ny, 16)) * dx)
    there = nearest(land, x, y) > 0.5
    drag = there / np.log(LOWEST / np.clip(nearest(length, x, y), LEAST, 3.0)) ** 2
    there, drag = (a.reshape(ny, 16, nx, 16).sum(axis=(1, 3)) for a in (there, drag))
    return np.where(there > 0, LOWEST * np.exp(-1 / np.sqrt(np.maximum(drag, 1e-3) / np.maximum(there, 1))), 0.0)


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


def letters(f, name, table):
    """A table of small whole numbers, as text: a for 0, b for 1 and so on."""
    f.write("\nstatic const char %s[%d][%d] = {\n" % (name, table.shape[0], table.shape[1] + 1))
    for row in table:
        f.write('"%s",\n' % "".join(chr(ord("a") + v) for v in row))
    f.write("};\n")


def main():
    ap = argparse.ArgumentParser(description="Build src/ngm_terrain.c from the GFS's surface heights and land mask")
    ap.add_argument("--date", default="latest", help="GFS analysis to take them from, such as 2026-12-27T12 (default latest)")
    ap.add_argument("--out", default=os.path.join(ROOT, "src", "ngm_terrain.c"))
    a = ap.parse_args()
    when = fetch_gfs.latest_cycle() if a.date == "latest" else dt.datetime.strptime(a.date, "%Y-%m-%dT%H")
    height, land = surface(when, "HGT"), surface(when, "LAND")
    finest, own_land, length = (surface(when, var, OWN, (1536, 3072)) for var in ("HGT", "LAND", "SFCR"))
    with open(a.out, "w") as f:
        f.write("/*\n * ngm_terrain.c - mean height of the land (m) around each point of the modern mode's nested grids, and how\n"
                " * much of the box around the point is land, in twentieths: a none, b one, and so on to u, all of it.  Then,\n"
                " * for all its grids, how rough the land in the box is, the spread of its heights about those of the grid:\n"
                " * a less than %.0f m, b %.0f m, and from there on 20%% more with each letter.  And how rough the plants on it\n"
                " * are, as a length: a no land, b %.0f mm, and from there on 30%% more with each letter.\n"
                " *\n * Made by tools/make_terrain.py from the surface heights and the land mask of the GFS (NOAA / NCEP).\n"
                " * Do not edit.\n */\n"
                '#include "ngm.h"\n' % (SMOOTH, SMOOTH, 1000 * LEAST))
        entries, rough, around = [], [], None
        for name, (part, *table) in zip(("outer", "coarse", "fine"), [OUTER] + TABLES):
            table = [part * DX] + table
            h = np.maximum(without_shortest(box_means(height, *table)), 0.0)
            share = box_means(land, *table)
            spread = roughness(finest, h, share, *table)
            if name == "fine":              # beside what the coarser table has at the same places
                (dx, nx, ny, i0, j0), (dx1, _, _, i1, j1) = table, before
                less = between(around, (i0 + np.arange(nx)) * dx / dx1 - i1, (j0 + np.arange(ny)) * dx / dx1 - j1)
                spread = np.maximum(spread, less * (share > 0.5))
            around, before = spread, table
            step = np.rint(np.log(np.maximum(spread, 1.0) / SMOOTH) / np.log(1.2)).astype(int) + 1
            letters(f, name + "_rough", np.where(spread < SMOOTH, 0, np.maximum(step, 1)))
            plants = cover(length, own_land, *table)
            letters(f, name + "_cover", np.where(plants > 0, np.rint(np.log(np.maximum(plants, LEAST) / LEAST) / np.log(1.3)).astype(int) + 1, 0))
            rough.append("    { %.2f, %d, %d, %d, %d, &%s_rough[0][0], &%s_cover[0][0] },\n" % (*table, name, name))
            print("%s table: %d by %d points at %.0f km, %.0f%% land, spread of the heights there %.0f m on average and %.0f m at most"
                  % (name, table[1], table[2], table[0] / 1000, 100 * share.mean(), spread[share > 0.5].mean(), spread.max()))
            if name == "outer":             # the hemispheric grid takes its heights from the analysis
                continue
            h = np.rint(without_cliffs(h, *table)).astype(int)
            print("    highest %d m" % h.max())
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
            letters(f, name + "_land", np.rint(20 * share).astype(int))
            entries.append("    { %.2f, %d, %d, %d, %d, &%s[0][0], &%s_land[0][0] },\n" % (*table, name, name))
        f.write("\nconst NgmTerrain ngm_terrain[NGM_NTERRAIN] = {\n" + "".join(entries) + "};\n")
        f.write("\nconst NgmRoughness ngm_roughness[NGM_NROUGHNESS] = {\n" + "".join(rough) + "};\n")
    print("wrote " + a.out)


if __name__ == "__main__":
    main()
