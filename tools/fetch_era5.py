#!/usr/bin/env python3
"""
fetch_era5.py - get initial and verifying analyses for an NGM run.

Reads ERA5 reanalysis (1959-2021, six-hourly, 1.5 degree, 13 pressure levels)
from the public WeatherBench 2 archive on Google Cloud Storage over plain HTTPS
and writes one small binary file per time for the model to read.  The 1.5 degree
resolution is close to that of the analyses the NGM was started from.

The start also gets the snow on the ground and the temperature and moisture of the
soil, which only the modern mode reads.  They come from the full ERA5 in Google's
public ARCO archive.

    python3 tools/fetch_era5.py 1993-03-12T12 --hours 48 --out cases/superstorm93

Needs: numpy, numcodecs  (pip install numpy numcodecs)

ERA5 is produced by ECMWF for the Copernicus Climate Change Service.
"""
import argparse
import datetime as dt
import json
import os
import struct
import sys
import time
import urllib.error
import urllib.request

import numpy as np
from numcodecs import Blosc

BASE = ("https://storage.googleapis.com/weatherbench2/datasets/era5/"
        "1959-2022-6h-240x121_equiangular_with_poles_conservative.zarr")
EPOCH = dt.datetime(1959, 1, 1)       # the archive counts hours from here
# every hour on ERA5's own grid of 0.25 degree, one file per field and hour
FULL = "https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
FULL_EPOCH = dt.datetime(1900, 1, 1)
G = 9.80665
LAT_SOUTH = -30.0     # the modern mode goes on to 18S, and needs what lies beyond that edge too

V3D = ["geopotential", "temperature", "u_component_of_wind", "v_component_of_wind", "specific_humidity"]
V2D = ["sea_surface_temperature", "2m_temperature", "sea_ice_cover"]
VFIX = ["geopotential_at_surface", "land_sea_mask"]
SOIL_T = ["soil_temperature_level_%d" % i for i in (1, 2, 3)]           # 0-7, 7-28 and 28-100 cm down
SOIL_W = ["volumetric_soil_water_layer_%d" % i for i in (1, 2, 3)]
ROOTS = [0.35, 0.40, 0.25]            # the share of each depth in what plants can draw on
# how much water the soil holds when plants can draw no more, and when it is full, by ERA5's type of soil (0: none)
DRY = [0.059, 0.059, 0.151, 0.133, 0.279, 0.335, 0.267, 0.151]
WET = [0.244, 0.244, 0.347, 0.383, 0.448, 0.541, 0.663, 0.347]


def get(url, cache_dir, name, quiet=False):
    """Download with a local cache."""
    path = os.path.join(cache_dir, name.replace("/", "_"))
    if os.path.exists(path) and os.path.getsize(path) > 0:
        with open(path, "rb") as f:
            return f.read()
    if not quiet:
        print("  downloading", name, flush=True)
    req = urllib.request.Request(url, headers={"User-Agent": "ngm-fetch"})
    with urllib.request.urlopen(req, timeout=180) as r:
        data = r.read()
    tmp = path + ".part"
    with open(tmp, "wb") as f:
        f.write(data)
    os.replace(tmp, path)
    return data


class Store:
    def __init__(self, cache_dir):
        self.cache = cache_dir
        os.makedirs(cache_dir, exist_ok=True)
        self.meta = json.loads(get(BASE + "/.zmetadata", cache_dir, "zmetadata.json", True))["metadata"]
        self.codec = Blosc()
        self.chunks = {}

    def array(self, var):
        return self.meta[var + "/.zarray"]

    def chunk(self, var, index):
        key = var + "/" + ".".join(str(i) for i in index)
        if key not in self.chunks:
            za = self.array(var)
            raw = get(BASE + "/" + key, self.cache, key)
            a = np.frombuffer(self.codec.decode(raw), dtype=za["dtype"]).reshape(za["chunks"])
            if len(self.chunks) > 12:
                self.chunks.clear()
            self.chunks[key] = a
        return self.chunks[key]

    def fixed(self, var):
        za = self.array(var)
        return self.chunk(var, [0] * len(za["shape"]))

    def at_time(self, var, tindex):
        za = self.array(var)
        n = za["chunks"][0]
        a = self.chunk(var, [tindex // n] + [0] * (len(za["shape"]) - 1))
        return a[tindex % n]


def full_field(var, when, cache_dir, codec):
    """One field of the full ERA5 at one hour, [lat, lon] from south to north."""
    key = "%s/%d.0.0" % (var, (when - FULL_EPOCH).total_seconds() // 3600)
    for wait in (2, 4, 8, None):
        try:
            raw = get(FULL + "/" + key, cache_dir, key)
            break
        except OSError:
            if wait is None:
                raise
            time.sleep(wait)
    return np.frombuffer(codec.decode(raw), "<f4").reshape(721, 1440)[::-1].astype(np.float64)


def snow_and_soil(when, lat, lon, air, cache_dir, codec):
    """The state of the ground on land, as means over the land in the square around each point: water in the snow (kg/m2),
    the temperature of the soil at three depths (K; that of the air where there is no land), and how wet the soil is,
    from 0 (plants can draw no more) to 1 (all that it can hold)."""
    f = {v: full_field(v, when, cache_dir, codec) for v in ["snow_depth", "land_sea_mask", "soil_type"] + SOIL_T + SOIL_W}
    land = f["land_sea_mask"] > 0.5
    kind = np.clip(np.rint(np.nan_to_num(f["soil_type"])), 0, 7).astype(int)
    root = sum(w * f[v] for w, v in zip(ROOTS, SOIL_W))
    dry, full = np.array(DRY)[kind], np.array(WET)[kind]
    wetness = np.clip((root - dry) / (full - dry), 0, 1)

    n = int(round((lat[1] - lat[0]) / 0.25))            # points of the fine grid in a square, whose edges count half
    share = np.ones(n + 1)
    share[[0, -1]] = 0.5
    rows, cols = np.rint((lat + 90) / 0.25).astype(int) - n // 2, np.rint(lon / 0.25).astype(int) - n // 2

    def coarse(x, other):
        x = np.where(land & np.isfinite(x), x, 0.0)
        total, weight = np.zeros((2, len(lat), len(lon)))
        for a, wa in enumerate(share):
            j = rows + a
            inside = (j >= 0) & (j <= 720)
            for b, wb in enumerate(share):
                at = np.ix_(np.clip(j, 0, 720), (cols + b) % 1440)
                w = wa * wb * land[at] * inside[:, None]
                total += w * x[at]
                weight += w
        return np.where(weight > 0, total / np.maximum(weight, 1e-9), other)

    return [coarse(1000 * f["snow_depth"], 0.0)] + [coarse(f[v], air) for v in SOIL_T] + [coarse(wetness, 0.5)]


def write_ngma(path, when, lat, lon, plev, f3, f2):
    """f3: z,t,u,v,q as [lev,lat,lon]; f2: zs,lsm,tsfc,ice as [lat,lon], and the five of snow_and_soil() if there are any."""
    with open(path, "wb") as f:
        f.write(b"NGMA1\n")
        f.write(struct.pack("<3i", len(lat), len(lon), len(plev)))
        f.write(struct.pack("<4d", float(lat[0]), float(lat[1] - lat[0]), float(lon[0]), float(lon[1] - lon[0])))
        f.write(struct.pack("<4i", when.year, when.month, when.day, when.hour))
        f.write(np.asarray(plev, "<f4").tobytes())
        for a in f3:
            f.write(np.ascontiguousarray(a, "<f4").tobytes())
        for a in f2:
            f.write(np.ascontiguousarray(a, "<f4").tobytes())


def main():
    ap = argparse.ArgumentParser(description="Fetch ERA5 analyses for an NGM run")
    ap.add_argument("start", help="start time, e.g. 1993-03-12T12 (00, 06, 12 or 18 UTC; 1959-2021)")
    ap.add_argument("--hours", type=int, default=48, help="forecast length to fetch verifying analyses for")
    ap.add_argument("--step", type=int, default=12, help="hours between verifying analyses")
    ap.add_argument("--out", required=True, help="case directory to write")
    ap.add_argument("--cache", default=None, help="download cache directory (default: <out>/../.cache)")
    ap.add_argument("--name", default=None, help="a title for the case")
    a = ap.parse_args()

    try:
        start = dt.datetime.strptime(a.start, "%Y-%m-%dT%H")
    except ValueError:
        sys.exit("start time must look like 1993-03-12T12")
    if start.hour % 6:
        sys.exit("analyses exist at 00, 06, 12 and 18 UTC only")
    if a.step % 6 or a.step <= 0:
        sys.exit("--step must be a multiple of 6 hours")
    end = start + dt.timedelta(hours=a.hours)

    os.makedirs(a.out, exist_ok=True)
    cache = a.cache or os.path.join(os.path.dirname(os.path.abspath(a.out)), ".cache")
    st = Store(cache)

    def coord(name):
        za = st.array(name)
        parts = []
        for c in range(-(-za["shape"][0] // za["chunks"][0])):
            raw = get(BASE + "/%s/%d" % (name, c), cache, "%s/%d" % (name, c), True)
            parts.append(np.frombuffer(st.codec.decode(raw), dtype=za["dtype"]))
        return np.concatenate(parts)[:za["shape"][0]]

    lat, lon, lev = coord("latitude"), coord("longitude"), coord("level")
    times = coord("time")                 # hours since EPOCH

    def time_index(when):
        h = int((when - EPOCH).total_seconds() // 3600)
        i = int(np.searchsorted(times, h))
        if i >= len(times) or times[i] != h:
            first = EPOCH + dt.timedelta(hours=int(times[0]))
            last = EPOCH + dt.timedelta(hours=int(times[-1]))
            sys.exit("%s is outside this archive, which covers %s to %s"
                     % (when.strftime("%Y-%m-%d %H UTC"), first.strftime("%Y-%m-%d"), last.strftime("%Y-%m-%d")))
        return i

    time_index(start)
    time_index(end)
    keep = lat >= LAT_SOUTH - 1e-6
    lat_k = lat[keep]
    zs = st.fixed("geopotential_at_surface").T[keep] / G          # stored [lon, lat]
    lsm = st.fixed("land_sea_mask").T[keep]

    files = []
    for h in range(0, a.hours + 1, a.step):
        when = start + dt.timedelta(hours=h)
        ti = time_index(when)
        print(when.strftime("%Y-%m-%d %H UTC"), flush=True)
        f3 = []
        for v in V3D:
            x = st.at_time(v, ti)                                 # [lev, lon, lat]
            x = np.transpose(x, (0, 2, 1))[:, keep, :]
            if v == "geopotential":
                x = x / G
            f3.append(x)
        sst = st.at_time("sea_surface_temperature", ti).T[keep]
        t2m = st.at_time("2m_temperature", ti).T[keep]
        ice = st.at_time("sea_ice_cover", ti).T[keep]
        ice = np.where(np.isfinite(ice), ice, 0.0)
        # the water's temperature on open water only: ERA5 has one under sea ice too, and on land with some water nearby
        tsfc = np.where(np.isfinite(sst) & (lsm < 0.5) & (ice < 0.5), sst, t2m)
        name = "analysis_%03d.ngma" % h
        ground = []
        if h == 0:                          # only a start needs it
            try:
                ground = snow_and_soil(when, lat_k, lon, tsfc, cache, st.codec)
            except OSError as e:
                print("  no snow and soil (%s).  The model will go by the temperature and the humidity of the air." % e, flush=True)
        write_ngma(os.path.join(a.out, name), when, lat_k, lon, lev, f3, [zs, lsm, tsfc, ice] + ground)
        files.append({"hour": h, "file": name, "valid": when.strftime("%Y-%m-%dT%H:00Z")})

    meta = {
        "name": a.name or ("ERA5 " + start.strftime("%Y-%m-%d %H UTC")),
        "start": start.strftime("%Y-%m-%dT%H:00Z"),
        "hours": a.hours,
        "source": "ERA5 reanalysis (ECMWF / Copernicus C3S) via the WeatherBench 2 archive, 1.5 degree",
        "analyses": files,
    }
    with open(os.path.join(a.out, "case.json"), "w") as f:
        json.dump(meta, f, indent=1)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
