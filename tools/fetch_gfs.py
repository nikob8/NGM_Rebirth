#!/usr/bin/env python3
"""
fetch_gfs.py - get a current starting analysis for an NGM run from NOAA's GFS.

The GFS (Global Forecast System) analysis is published every six hours, about
three and a half hours after its nominal time, and is free to use.  This reads
the one degree analysis on pressure levels and writes the same small binary file
that tools/fetch_era5.py writes, so the model starts from it in the same way.

    python3 tools/fetch_gfs.py latest --out cases/today
    python3 tools/fetch_gfs.py 2026-12-01T12 --hours 48 --out cases/dec1

With --hours the analyses for the following hours are fetched as well, to score
a forecast against once those times have passed.

Only the fields the model needs are downloaded (about 9 MB per time), using the
index file that sits beside each GFS file.  Among them are the snow on the ground and
the temperature and moisture of the soil, which only the modern mode reads.  The data comes from NOAA's open data
bucket on Amazon S3, with NOAA's own NOMADS server as the fallback.

Needs: numpy, eccodes  (pip install numpy eccodes)
"""
import argparse
import concurrent.futures
import datetime as dt
import http.client
import json
import os
import struct
import sys
import threading
import time
import urllib.error
import urllib.request

try:
    import numpy as np
except ImportError:      # numpy is needed to decode the data, not to look for it (tools/live_check.py)
    np = None

SOURCES = [
    ("NOAA open data on AWS", "https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.{ymd}/{hh}/atmos/gfs.t{hh}z.pgrb2.1p00.f{lead:03d}"),
    ("NOAA NOMADS", "https://nomads.ncep.noaa.gov/pub/data/nccf/com/gfs/prod/gfs.{ymd}/{hh}/atmos/gfs.t{hh}z.pgrb2.1p00.f{lead:03d}"),
]
# the thirteen levels of the ERA5 cases and ten more in between, which only the modern mode reads
LEVELS = [50, 70, 100, 150, 200, 250, 300, 350, 400, 450, 500, 550, 600, 650, 700, 750, 800, 850, 900, 925, 950, 975, 1000]
V3D = ["HGT", "TMP", "UGRD", "VGRD", "SPFH"]          # the order the model reads them in
V2D = [("HGT", "surface"), ("LAND", "surface"), ("TMP", "surface"), ("ICEC", "surface"), ("TMP", "2 m above ground")]
# snow and soil: these come last in the file, and files without them are read as well
DEPTHS = ["0-0.1 m below ground", "0.1-0.4 m below ground", "0.4-1 m below ground"]
GROUND = [("WEASD", "surface"), ("WILT", "surface"), ("FLDCP", "surface")] + [(v, d) for v in ("TSOIL", "SOILW") for d in DEPTHS]
ROOTS = [0.35, 0.40, 0.25]              # the share of each depth in what plants can draw on
LAT_SOUTH = -30.0     # the modern mode goes on to 18S, and needs what lies beyond that edge too
SOURCE_TEXT = "GFS analysis (NOAA / NCEP), 1 degree"
AGENT = "ngm-fetch"
DECODING = threading.Lock()     # eccodes is not made for use by several threads at once


class NotAvailable(Exception):
    """The analysis for that time is not on the servers (yet, or any more)."""


def file_url(pattern, start, lead=0):
    return pattern.format(ymd=start.strftime("%Y%m%d"), hh=start.strftime("%H"), lead=lead)


def http_get(url, byte_range=None, timeout=60, tries=4):
    headers = {"User-Agent": AGENT}
    if byte_range:
        headers["Range"] = "bytes=%d-%s" % (byte_range[0], "" if byte_range[1] is None else byte_range[1])
    last = None
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                raise NotAvailable(url) from e
            last = e
        except (OSError, http.client.HTTPException) as e:      # the second when an answer is cut off
            last = e
        time.sleep(2.0 * (attempt + 1))
    raise OSError("could not download %s: %s" % (url, last))


def read_index(url, **kw):
    """The .idx file lists every field in the GRIB file with its byte offset."""
    rows = []
    for line in http_get(url + ".idx", **kw).decode("ascii", "replace").splitlines():
        p = line.split(":")
        if len(p) >= 6 and p[1].isdigit():
            rows.append({"start": int(p[1]), "var": p[3], "level": p[4]})
    for a, b in zip(rows, rows[1:]):
        a["end"] = b["start"] - 1
    if rows:
        rows[-1]["end"] = None
    return rows


def decode(message):
    """One GRIB2 message -> 2-D array [lat, lon] with latitude running south to north."""
    import eccodes
    gid = eccodes.codes_new_from_message(message)
    try:
        ni, nj = eccodes.codes_get(gid, "Ni"), eccodes.codes_get(gid, "Nj")
        eccodes.codes_set(gid, "missingValue", 9.999e20)
        a = eccodes.codes_get_values(gid).reshape(nj, ni)
        lat0 = eccodes.codes_get(gid, "latitudeOfFirstGridPointInDegrees")
        lat1 = eccodes.codes_get(gid, "latitudeOfLastGridPointInDegrees")
        lon0 = eccodes.codes_get(gid, "longitudeOfFirstGridPointInDegrees")
        dlon = eccodes.codes_get(gid, "iDirectionIncrementInDegrees")
    finally:
        eccodes.codes_release(gid)
    a = np.where(a > 9.0e20, np.nan, a)
    if lat0 > lat1:
        a, lat0, lat1 = a[::-1], lat1, lat0
    lat = np.linspace(lat0, lat1, nj)
    lon = lon0 + dlon * np.arange(ni)
    return a, lat, lon


def fetch_fields(when, quiet=False, lead=0):
    """Download and decode the fields of the analysis for one time, or with `lead` those of the
    GFS's own forecast for it from that many hours before.  Returns (lat, lon, {key: array}, source name)."""
    what = "%s%s" % (when.strftime("%Y-%m-%d %H UTC"), ", the %d h forecast," % lead if lead else "")
    needed = {(v, "%d mb" % p) for v in V3D for p in LEVELS} | set(V2D)
    wanted = needed | set(GROUND)
    problem = None
    for name, pattern in SOURCES:
        url = file_url(pattern, when - dt.timedelta(hours=lead), lead)
        try:
            rows = [r for r in read_index(url) if (r["var"], r["level"]) in wanted]
            found = {(r["var"], r["level"]) for r in rows}
            if needed - found:
                raise OSError("the GFS file lacks " + ", ".join(sorted("%s %s" % k for k in needed - found)))
            # neighbouring fields are fetched in one request
            groups = []
            for r in sorted(rows, key=lambda r: r["start"]):
                if groups and groups[-1][-1]["end"] is not None and groups[-1][-1]["end"] + 1 == r["start"]:
                    groups[-1].append(r)
                else:
                    groups.append([r])

            def pull(group):
                raw = http_get(url, (group[0]["start"], group[-1]["end"]))
                out = []
                for r in group:
                    o = r["start"] - group[0]["start"]
                    if raw[o:o + 4] != b"GRIB":
                        raise OSError("unexpected data in " + url)
                    size = struct.unpack(">Q", raw[o + 8:o + 16])[0]
                    out.append(((r["var"], r["level"]), raw[o:o + size]))
                return out

            fields, lat, lon = {}, None, None
            with concurrent.futures.ThreadPoolExecutor(6) as pool:
                for part in pool.map(pull, groups):
                    for key, message in part:
                        with DECODING:
                            fields[key], lat, lon = decode(message)
            if not quiet:
                print("  %s from %s" % (what, name), flush=True)
            return lat, lon, fields, name
        except NotAvailable as e:
            problem = e
        except OSError as e:
            problem = e
            if not quiet:
                print("  %s: %s" % (name, e), flush=True)
    if isinstance(problem, NotAvailable):
        raise NotAvailable("no GFS %s for %s on the servers"
                           % ("%d h forecast" % lead if lead else "analysis", when.strftime("%Y-%m-%d %H UTC")))
    raise problem


def available(when, lead=0):
    """True if the analysis for that time can be downloaded now, or with `lead` the GFS's own forecast
    for it from that many hours before."""
    for _, pattern in SOURCES:
        url = file_url(pattern, when - dt.timedelta(hours=lead), lead)
        try:
            rows = read_index(url, timeout=15, tries=2)       # a server that hangs must not hold up the look
            if any(r["var"] == "TMP" and r["level"] == "2 m above ground" for r in rows):
                return True
        except (NotAvailable, OSError):
            continue
    return False


def latest_cycle(every=6, now=None):
    """The newest analysis time (a multiple of `every` hours UTC) that is on the servers."""
    now = now or dt.datetime.now(dt.timezone.utc).replace(tzinfo=None)
    t = now.replace(minute=0, second=0, microsecond=0)
    t -= dt.timedelta(hours=t.hour % every)
    for _ in range(8):
        if available(t):
            return t
        t -= dt.timedelta(hours=every)
    raise NotAvailable("no recent GFS analysis could be found; the servers may be down")


def start_lead(when):
    """The newest GFS data that a forecast can start from at that time, as the number of hours since the
    analysis behind them: 0 for the analysis itself, 3 or 6 for the GFS's own forecast from the one
    before.  None if there are none yet."""
    for lead in (0, 6) if when.hour % 6 == 0 else (when.hour % 6,):
        if available(when, lead):
            return lead
    return None


def due(now, hours, stored):
    """The live forecasts to make now, the newest first, as pairs (start, lead) with the lead of start_lead().
    There is one start every three hours, and those of the past `hours` that are missing are made up for,
    beyond the past 12 only those from 00 and 12 UTC, which go into the track record.
    `stored` holds the forecasts there are: {start as 2026120112: lead}.  One from 00 or 12 UTC that began
    from a GFS forecast is made again once the analysis is out."""
    newest, out = now.replace(minute=0, second=0, microsecond=0) - dt.timedelta(hours=now.hour % 3), []
    for back in range(0, hours + 1, 3):
        when = newest - dt.timedelta(hours=back)
        have, scored = stored.get(when.strftime("%Y%m%d%H")), when.hour % 12 == 0
        if (have is not None and not (scored and have)) or (back > 12 and not scored):
            continue
        lead = start_lead(when)
        if lead is not None and (have is None or lead < have):
            out.append((when, lead))
    return out


def snow_and_soil(fld, land, air):
    """The state of the ground on land: water in the snow (kg/m2), the temperature of the soil at three depths (K; that of
    the air where there is none) and how wet it is, from 0 (plants can draw no more) to 1 (all that it can hold).
    Nothing if the file has not got all of it."""
    if not all(k in fld for k in GROUND):
        return []
    root = sum(w * fld[("SOILW", d)] for w, d in zip(ROOTS, DEPTHS))
    dry, full = fld[("WILT", "surface")], fld[("FLDCP", "surface")]
    with np.errstate(invalid="ignore"):
        wet = np.clip((root - dry) / np.maximum(full - dry, 0.02), 0, 1)
    fields = [fld[("WEASD", "surface")]] + [fld[("TSOIL", d)] for d in DEPTHS] + [wet]
    return [np.where((land > 0.5) & np.isfinite(x), x, other) for x, other in zip(fields, (0, air, air, air, 0.5))]


def write_ngma(path, when, lat, lon, plev, f3, f2):
    """f3: z,t,u,v,q as [lev,lat,lon]; f2: zs,lsm,tsfc,ice as [lat,lon], and the five of snow_and_soil() if there are any.
    Same layout as fetch_era5.py."""
    tmp = path + ".part"
    with open(tmp, "wb") as f:
        f.write(b"NGMA1\n")
        f.write(struct.pack("<3i", len(lat), len(lon), len(plev)))
        f.write(struct.pack("<4d", float(lat[0]), float(lat[1] - lat[0]), float(lon[0]), float(lon[1] - lon[0])))
        f.write(struct.pack("<4i", when.year, when.month, when.day, when.hour))
        f.write(np.asarray(plev, "<f4").tobytes())
        for a in f3:
            f.write(np.ascontiguousarray(a, "<f4").tobytes())
        for a in f2:
            f.write(np.ascontiguousarray(a, "<f4").tobytes())
    os.replace(tmp, path)


def fetch_analysis(when, path, quiet=False, lead=0):
    """Fetch the analysis for one time and write it as an .ngma file.  Returns the source name.
    With `lead` it is the GFS's own forecast for that time, made that many hours before, in the same form."""
    lat, lon, fld, source = fetch_fields(when, quiet, lead)
    keep = lat >= LAT_SOUTH - 1e-6
    f3 = []
    for v in V3D:
        x = np.stack([fld[(v, "%d mb" % p)][keep] for p in LEVELS])
        if not np.isfinite(x).all():
            raise OSError("the GFS field %s has missing values" % v)
        if v == "SPFH":
            x = np.maximum(x, 0.0)
        f3.append(x)
    zs = fld[("HGT", "surface")][keep]
    land = np.nan_to_num(fld[("LAND", "surface")][keep], nan=0.0)
    skin = fld[("TMP", "surface")][keep]
    t2m = fld[("TMP", "2 m above ground")][keep]
    ice = np.clip(np.nan_to_num(fld[("ICEC", "surface")][keep], nan=0.0), 0.0, 1.0)
    # sea points get the water (or ice) surface temperature, land points the air temperature,
    # which is how the ERA5 cases are built
    tsfc = np.where((land < 0.5) & np.isfinite(skin), skin, t2m)
    ground = snow_and_soil({k: fld[k][keep] for k in GROUND if k in fld}, land, tsfc)
    write_ngma(path, when, lat[keep], lon, LEVELS, f3, [zs, land, tsfc, ice] + ground)
    return source


def parse_time(text, every=6):
    try:
        when = dt.datetime.strptime(text, "%Y-%m-%dT%H")
    except ValueError:
        sys.exit("the time must look like 2026-12-01T12, or be the word latest")
    if when.hour % every:
        sys.exit("GFS analyses exist at 00, 06, 12 and 18 UTC only" if every == 6 else "the start must be at a multiple of %d hours UTC" % every)
    return when


def main():
    ap = argparse.ArgumentParser(description="Fetch GFS analyses for an NGM run")
    ap.add_argument("start", help="start time such as 2026-12-01T12 (00, 06, 12 or 18 UTC), or latest")
    ap.add_argument("--hours", type=int, default=0, help="also fetch the analyses for this many hours after the start, where they exist")
    ap.add_argument("--step", type=int, default=12, help="hours between those later analyses")
    ap.add_argument("--out", required=True, help="case directory to write")
    ap.add_argument("--name", default=None, help="a title for the case")
    a = ap.parse_args()
    if a.step % 6 or a.step <= 0:
        sys.exit("--step must be a multiple of 6 hours")

    try:
        start = latest_cycle() if a.start == "latest" else parse_time(a.start)
    except NotAvailable as e:
        sys.exit(str(e))
    os.makedirs(a.out, exist_ok=True)
    files = []
    for h in range(0, a.hours + 1, a.step):
        when = start + dt.timedelta(hours=h)
        name = "analysis_%03d.ngma" % h
        try:
            fetch_analysis(when, os.path.join(a.out, name))
        except NotAvailable as e:
            if h == 0:
                sys.exit("%s. Analyses appear about three and a half hours after their time, and "
                         "the archive on AWS goes back to 2021." % e)
            print("  %s is not available yet; stopping there" % when.strftime("%Y-%m-%d %H UTC"))
            break
        files.append({"hour": h, "file": name, "valid": when.strftime("%Y-%m-%dT%H:00Z")})

    meta = {
        "name": a.name or ("GFS " + start.strftime("%Y-%m-%d %H UTC")),
        "start": start.strftime("%Y-%m-%dT%H:00Z"),
        "hours": files[-1]["hour"],
        "source": SOURCE_TEXT,
        "analyses": files,
    }
    with open(os.path.join(a.out, "case.json"), "w") as f:
        json.dump(meta, f, indent=1)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
