#!/usr/bin/env python3
"""Print the deepest low on the finest grid, forecast against analysis."""
import sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import numpy as np
from ngmrun import Run

r = Run(sys.argv[1])
box = [float(v) for v in sys.argv[2:6]] if len(sys.argv) > 5 else [20, 60, -100, -55]
gi = len(r.grids) - 1
lat, lon = r.latlon(gi)
mask = (lat >= box[0]) & (lat <= box[1]) & (lon >= box[2]) & (lon <= box[3])
m = 9
mask[:m, :] = False; mask[-m:, :] = False; mask[:, :m] = False; mask[:, -m:] = False
ah = set(r.hours("a"))
print("hour   forecast low            analysis low           max 6-h style precip")
for h in r.hours("f"):
    f = r.frame(h)[gi]
    p = np.where(mask, f["mslp"], 9999)
    j, i = np.unravel_index(np.argmin(p), p.shape)
    s = "%4d   %6.1f hPa %5.1fN %6.1fW" % (h, p[j, i], lat[j, i], -lon[j, i])
    if h in ah:
        a = r.frame(h, "a")[gi]
        q = np.where(mask, a["mslp"], 9999)
        jj, ii = np.unravel_index(np.argmin(q), q.shape)
        s += "   %6.1f hPa %5.1fN %6.1fW" % (q[jj, ii], lat[jj, ii], -lon[jj, ii])
    else:
        s += " " * 26
    s += "   precip max %.0f mm, mean %.1f mm" % (np.where(mask, f["precip"], 0).max(), f["precip"][mask].mean())
    print(s)
