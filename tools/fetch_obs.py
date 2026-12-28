#!/usr/bin/env python3
"""
fetch_obs.py - get the pressure that airports measured, for the model to assimilate.

Airports report their weather at least once an hour (METAR).  Among it is the altimeter
setting, from which the pressure at the station follows.  This reads the reports nearest to
a given time from the archive of the Iowa Environmental Mesonet, which has them within
minutes and back for decades, and writes them as obs.csv into a case directory:

    python3 tools/fetch_gfs.py 2026-12-20T00 --out cases/dec20
    python3 tools/fetch_obs.py cases/dec20
    ./ngm --case cases/dec20 --out runs/dec20 --obs cases/dec20/obs.csv

One line per station: hour of the forecast, name, latitude, longitude, height (m), pressure at
that height (hPa) and 1, or 0 for a station that is only compared with and not used.

Many a station is always a little higher or lower than the model, because its height is not
known exactly, because the altimeter setting is rounded down, or because the GFS that the model
starts from is a little low itself.  That says nothing about today's weather, so it is taken off
here: station_offsets.csv has the usual difference of each station, and stations that are not in
it, or were too erratic to have one, are left out.  --as-measured gives the plain reports of all
stations instead; for those the errors to expect are larger, about --errors 0.4,0.5.

Needs nothing beyond Python's standard library.
"""
import argparse
import csv
import datetime as dt
import http.client
import io
import json
import os
import sys
import time
import urllib.error
import urllib.request
import zlib

URL = ("https://mesonet.agron.iastate.edu/cgi-bin/request/asos.py?data=alti&sts={a}&ets={b}"
       "&tz=Etc/UTC&format=onlycomma&latlon=yes&elev=yes&report_type=3&report_type=4")
AREA = (10.0, 78.0, -178.0, -45.0)        # south, north, west, east: North America and the waters around it
BEFORE, AFTER = 20, 10                    # minutes; most airports report 5 to 10 minutes before the hour
AGENT = "ngm-fetch"
INHG = 33.8639                            # hPa in an inch of mercury
OFFSETS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "station_offsets.csv")


def station_pressure(altimeter, height):
    """Pressure (hPa) at a station from its altimeter setting (inches of mercury) and its height (m).
    The setting is defined by the standard atmosphere, so its definition is simply turned around."""
    n = 0.0065 * 287.04 / 9.80665
    a = altimeter * INHG
    return (a ** n - 1013.25 ** n * 0.0065 / 288.15 * height) ** (1.0 / n)


def held_back(name, share):
    """Whether a station belongs to the share that is kept for checking.  It goes by the name alone,
    so that a station that is held back once is held back always."""
    return zlib.crc32(("keep " + name).encode()) % 1000 < 1000 * share


def offsets(path=OFFSETS):
    """The usual difference between station and model, in thousandths of the pressure: {name: offset}.
    Made by tools/station_offsets.py."""
    with open(path) as f:
        return {r["station"]: float(r["offset"]) for r in csv.DictReader(f)}


def download(url, tries=5):
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": AGENT}), timeout=90) as r:
                return r.read().decode("ascii", "replace")
        except (OSError, http.client.HTTPException) as e:      # the second when an answer is cut off
            problem = e
            time.sleep(4.0 * (attempt + 1))       # it asks for patience when it is busy
    raise OSError("could not download the station reports: %s" % problem)


def reports(when, area=AREA):
    """The report nearest to that time of every airport in the area: {name: (lat, lon, height, pressure)}."""
    stamp = lambda m: (when + dt.timedelta(minutes=m)).strftime("%Y-%m-%dT%H:%MZ")
    best = {}
    for r in csv.DictReader(io.StringIO(download(URL.format(a=stamp(-BEFORE), b=stamp(AFTER))))):
        try:
            lat, lon, height, alti = float(r["lat"]), float(r["lon"]), float(r["elevation"]), float(r["alti"])
            off = abs((dt.datetime.strptime(r["valid"], "%Y-%m-%d %H:%M") - when).total_seconds())
        except (KeyError, TypeError, ValueError):
            continue                              # M stands for missing
        if not (area[0] <= lat <= area[1] and area[2] <= lon <= area[3] and 27.0 < alti < 32.0 and -100 < height < 4500):
            continue
        if r["station"] not in best or off < best[r["station"]][0]:
            best[r["station"]] = (off, lat, lon, height, station_pressure(alti, height))
    return {name: v[1:] for name, v in best.items()}


def main():
    ap = argparse.ArgumentParser(description="Fetch airport pressure reports for an NGM run")
    ap.add_argument("case", help="case directory, with the case.json that fetch_gfs.py or fetch_era5.py wrote")
    ap.add_argument("--at", type=int, nargs="*", default=[0], help="hours after the start to fetch reports for (default 0)")
    ap.add_argument("--hold-back", type=float, default=0.0, metavar="SHARE", help="share of the stations that the model only compares with")
    ap.add_argument("--as-measured", action="store_true", help="all stations, without taking off their usual difference from the model")
    ap.add_argument("--out", default=None, help="file to write (default: obs.csv in the case directory)")
    a = ap.parse_args()
    try:
        with open(os.path.join(a.case, "case.json")) as f:
            start = dt.datetime.strptime(json.load(f)["start"], "%Y-%m-%dT%H:00Z")
    except (OSError, KeyError, ValueError) as e:
        sys.exit("cannot read the start time of %s: %s" % (a.case, e))
    path = a.out or os.path.join(a.case, "obs.csv")
    usual, lines = None if a.as_measured else offsets(), []
    for hour in sorted(set(a.at)):
        try:
            found = reports(start + dt.timedelta(hours=hour))
        except OSError as e:
            sys.exit(str(e))
        if usual is not None:
            found = {name: (lat, lon, height, p * (1.0 - 0.001 * usual[name])) for name, (lat, lon, height, p) in found.items() if name in usual}
        if not found:
            sys.exit("no reports for hour %d (yet?); %s is left as it was" % (hour, path))
        for name in sorted(found):
            lines.append("%d,%s,%.4f,%.4f,%.1f,%.2f,%d\n" % ((hour, name) + found[name] + (not held_back(name, a.hold_back),)))
    with open(path + ".part", "w") as f:
        f.write("hour,station,lat,lon,height_m,pressure_hpa,use\n")
        f.writelines(lines)
    os.replace(path + ".part", path)
    print("wrote", path, "with", len(lines), "reports")


if __name__ == "__main__":
    main()
