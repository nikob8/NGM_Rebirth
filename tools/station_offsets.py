#!/usr/bin/env python3
"""
station_offsets.py - find out by how much each airport usually differs from the model.

    python3 tools/station_offsets.py runs/nov*/obs_fit.csv > tools/station_offsets.csv

Each of the files comes from a run that compared the reports as they were measured with its start:

    python3 tools/fetch_gfs.py 2026-11-01T00 --out cases/nov01
    python3 tools/fetch_obs.py cases/nov01 --as-measured --hold-back 1
    ./ngm --case cases/nov01 --out runs/nov01 --obs cases/nov01/obs.csv --hours 0

The offset is the median of station minus model over these starts, in thousandths of the pressure,
which is about hPa.  Stations are left out that are there in less than half of them, that vary by
more than 1.5 about their median, or whose median is above 12, which means a wrong height.

The table in this directory comes from 48 starts in November 2026, 15 hours apart.  They began from
the GFS's own forecasts for 3 or 6 hours, as the live runs between the analyses do.  Its median
is +0.36: the GFS is a little low.
"""
import csv
import math
import statistics
import sys


def main(paths):
    seen = {}
    for path in paths:
        with open(path) as f:
            for r in csv.DictReader(f):
                if r["hour"] == "0" and r["use"] != "3":
                    seen.setdefault(r["station"], []).append(1000.0 * math.log(float(r["pressure_hpa"]) / float(r["guess_hpa"])))
    print("station,offset")
    for name, d in sorted(seen.items()):
        usual = statistics.median(d)
        scatter = 1.4826 * statistics.median(abs(x - usual) for x in d)
        if 2 * len(d) >= len(paths) and scatter < 1.5 and abs(usual) < 12:
            print("%s,%.2f" % (name, usual))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__.strip())
    main(sys.argv[1:])
