"""Read the output of an NGM run (meta.json plus f_HHH.bin / a_HHH.bin frames)."""
import json
import math
import os

import numpy as np


class Run:
    def __init__(self, path):
        self.path = path
        with open(os.path.join(path, "meta.json")) as f:
            self.meta = json.load(f)
        self.fields = self.meta["fields"]
        self.grids = self.meta["grids"]

    def hours(self, prefix="f"):
        out = []
        for name in sorted(os.listdir(self.path)):
            if name.startswith(prefix + "_") and name.endswith(".bin"):
                out.append(int(name[len(prefix) + 1:-4]))
        return out

    def frame(self, hour, prefix="f"):
        """Return {grid index: {field: 2-D array [ny, nx]}}."""
        raw = np.fromfile(os.path.join(self.path, "%s_%03d.bin" % (prefix, hour)), dtype="<f4")
        out, pos = {}, 0
        for gi, g in enumerate(self.grids):
            n = g["nx"] * g["ny"]
            out[gi] = {}
            for f in self.fields:
                out[gi][f] = raw[pos:pos + n].reshape(g["ny"], g["nx"])
                pos += n
        return out

    def latlon(self, gi):
        g = self.grids[gi]
        x = g["x0"] + g["dx"] * np.arange(g["nx"])[None, :]
        y = g["y0"] + g["dx"] * np.arange(g["ny"])[:, None]
        re = self.meta["re"]
        r2 = x * x + y * y
        lat = np.degrees(np.arcsin((re * re - r2) / (re * re + r2)))
        lon = np.degrees(np.arctan2(y, x)) + self.meta["lonc"] + 90.0
        lon = (lon + 180.0) % 360.0 - 180.0
        return lat, lon
