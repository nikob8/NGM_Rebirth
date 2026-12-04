#!/usr/bin/env python3
"""
make_basemap.py - build web/basemap.json from Natural Earth GeoJSON (public domain).

    python3 tools/make_basemap.py DIR_WITH_GEOJSON web/basemap.json

Keeps the part of the world the model covers, thins the lines and stores
coordinates as integers (hundredths of a degree) to keep the file small.
"""
import json
import math
import sys

SOUTH = -25.0


def simplify(pts, tol):
    """Douglas-Peucker on (lon, lat) pairs."""
    if len(pts) < 3:
        return pts
    keep = [False] * len(pts)
    keep[0] = keep[-1] = True
    stack = [(0, len(pts) - 1)]
    if pts[0] == pts[-1]:
        # a closed ring: split it at the vertex farthest from the start
        far = max(range(len(pts)), key=lambda i: math.hypot(pts[i][0] - pts[0][0], pts[i][1] - pts[0][1]))
        keep[far] = True
        stack = [(0, far), (far, len(pts) - 1)]
    while stack:
        a, b = stack.pop()
        ax, ay = pts[a]
        bx, by = pts[b]
        dx, dy = bx - ax, by - ay
        n = math.hypot(dx, dy) or 1e-12
        worst, wi = 0.0, -1
        for i in range(a + 1, b):
            px, py = pts[i]
            d = abs(dx * (py - ay) - dy * (px - ax)) / n
            if d > worst:
                worst, wi = d, i
        if worst > tol and wi > 0:
            keep[wi] = True
            stack.append((a, wi))
            stack.append((wi, b))
    return [p for p, k in zip(pts, keep) if k]


def rings(geom):
    t, c = geom["type"], geom["coordinates"]
    if t == "Polygon":
        return [c[0]]
    if t == "MultiPolygon":
        return [poly[0] for poly in c]
    if t == "LineString":
        return [c]
    if t == "MultiLineString":
        return list(c)
    return []


def pack(lines, tol, closed, min_pts):
    out = []
    for line in lines:
        pts = [(p[0], p[1]) for p in line]
        if max(p[1] for p in pts) < SOUTH:
            continue
        if closed:
            # clamp far-south vertices instead of cutting, so polygons stay closed
            pts = [(x, max(y, SOUTH - 5)) for x, y in pts]
        else:
            pts = [p for p in pts if p[1] >= SOUTH]
        pts = simplify(pts, tol)
        if len(pts) < min_pts:
            continue
        flat = []
        for x, y in pts:
            flat.append(int(round(x * 100)))
            flat.append(int(round(y * 100)))
        out.append(flat)
    return out


def load(d, name, where=None):
    with open("%s/%s.geojson" % (d, name)) as f:
        feats = json.load(f)["features"]
    lines = []
    for ft in feats:
        if where and not where(ft["properties"]):
            continue
        lines += rings(ft["geometry"])
    return lines


def main():
    d, out = sys.argv[1], sys.argv[2]
    land = pack(load(d, "ne_50m_land"), 0.06, True, 6)
    lakes = pack(load(d, "ne_50m_lakes", lambda p: (p.get("scalerank") if p.get("scalerank") is not None else 9) <= 1), 0.05, True, 6)
    borders = pack(load(d, "ne_50m_admin_0_boundary_lines_land"), 0.06, False, 2)
    states = pack(load(d, "ne_50m_admin_1_states_provinces_lines",
                       lambda p: (p.get("adm0_a3") or p.get("ADM0_A3")) in ("USA", "CAN")), 0.06, False, 2)
    data = {"scale": 100, "land": land, "lakes": lakes, "borders": borders, "states": states,
            "source": "Natural Earth, public domain"}
    with open(out, "w") as f:
        json.dump(data, f, separators=(",", ":"))
    n = sum(len(x) // 2 for k in ("land", "lakes", "borders", "states") for x in data[k])
    print("%s: %d lines, %d points" % (out, sum(len(data[k]) for k in ("land", "lakes", "borders", "states")), n))


if __name__ == "__main__":
    main()
