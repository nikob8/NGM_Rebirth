#!/usr/bin/env python3
"""
learn_airports.py - find out how best to correct the temperatures at the airports (tools/airports.py).

    pip install numpy eccodes
    make && python3 tools/learn_airports.py --work airports --period 2026-06-22T00 2026-07-29T12 --period 2026-12-06T12 2026-12-28T12 --write

This makes the forecasts from every 00 and 12 UTC start of a period again with the model as it is now, reads them off at the
airports, and goes through them in their order as the live job does: each is corrected with the errors that were known when it
would have been made.  A regression then says how much each of the predictors is worth, by the hours since the newest report and
by the hour of the day at the airport.  The scores that it prints are for forecasts that the regression has not seen: those of
one block of days are corrected with weights from the others, without the two days on either side.

--write puts the weights from all of them into tools/airport_weights.json, and what the model has got wrong at each airport until
the end of the period into tools/airport_past.npz, with which the live job begins when it has nothing of its own yet.

Everything is kept in the work directory, some 5 MB for each start, and a second call goes on where the first one stopped, as
long as the list of airports has not changed.  A start takes about two minutes on four processor cores.  The live job goes on
learning what is usual at each airport after a change of the model, and has forgotten most of the old errors after a month, so
this need not be run again for every change.
"""
import argparse
import concurrent.futures
import datetime as dt
import json
import os
import shutil
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import airports                                     # noqa: E402
import fetch_gfs                                    # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HOURS = np.arange(airports.HOURS + 1)
PREDICTORS = ["own", "around", "now", "now_around"]
AFTER = [1, 2, 3, 4, 6, 8, 11, 15, 20, 26, 33, 41, 48]      # hours since the newest report
SUN = [1.5, 4.5, 7.5, 10.5, 13.5, 16.5, 19.5, 22.5]         # hours of the day at the airport, by the sun
AGES = [0, 3, 6, 9]         # hours after the start with the newest report; with these the starts from 00 and 12 UTC stand for all eight of a day
WARM = 6                    # days of errors before a forecast counts
BLOCK, APART = 5, 2         # days that are corrected with weights from the others, and days left out beside them
LEADS = [(4, 12), (13, 24), (25, 36), (37, 48)]


def name(start):
    return start.strftime("%Y%m%d%H")


def now():
    return dt.datetime.now(dt.timezone.utc).replace(tzinfo=None, minute=0, second=0, microsecond=0)


def rerun(start, work, exe):
    """What the model says at the airports in a forecast from that start, kept in the work directory."""
    path = os.path.join(work, name(start) + ".npz")
    if not os.path.exists(path):
        case, out = os.path.join(work, "case_" + name(start)), os.path.join(work, "run_" + name(start))
        for d in (case, out):
            shutil.rmtree(d, ignore_errors=True)
            os.makedirs(d)
        fetch_gfs.fetch_analysis(start, os.path.join(case, "analysis_000.ngma"), quiet=True)
        with open(os.path.join(case, "case.json"), "w") as f:
            json.dump({"name": name(start), "start": start.strftime("%Y-%m-%dT%H:00Z"), "hours": 0, "analyses": [{"hour": 0, "file": "analysis_000.ngma"}]}, f)
        subprocess.run([exe, "--case", case, "--out", out, "--hours", str(airports.HOURS), "--every", "1", "--quiet"], check=True, stdout=subprocess.DEVNULL)
        with open(os.path.join(out, "meta.json")) as f:
            rows = airports.read_off(out, json.load(f), airports.Airports())
        with open(path + ".part", "wb") as f:
            np.savez_compressed(f, **{k: v.astype(np.float32) for k, v in rows.items()})
        os.replace(path + ".part", path)
        for d in (case, out):
            shutil.rmtree(d)
        print("made", name(start), flush=True)
    with np.load(path) as f:
        return {k: f[k].astype(float) for k in f}


def reports(when, work, a):
    """The temperatures that the airports measured, kept in the work directory once they are all in."""
    path = os.path.join(work, "measured_%s.npy" % name(when))
    if not os.path.exists(path):
        if when > now():
            return np.full(len(a), np.nan)
        row = airports.measured(when, a, tries=5).astype(np.float32)
        if when > now() - dt.timedelta(minutes=airports.LATE) or np.isfinite(row).sum() < 0.3 * len(a):
            return row.astype(float)
        with open(path + ".part", "wb") as f:
            np.save(f, row)
        os.replace(path + ".part", path)
    return np.load(path).astype(float)


def cells(start, hours, age, a):
    """The cell of the weights, [airport, hour], nearest to each of these hours."""
    after = np.abs(np.subtract.outer(hours - age, AFTER)).argmin(1)
    sun = (((start.hour + hours)[None, :] + a.lon[:, None] / 15) % 24 // (24 / len(SUN))).astype(int)
    return after[None, :] * len(SUN) + sun


def sums(start, p, error, age, a):
    """The normal equations of the regression in every cell."""
    n, q = len(AFTER) * len(SUN), len(PREDICTORS)
    hours = HOURS[HOURS > age]
    x = np.stack([p[k][:, hours] for k in PREDICTORS], -1).reshape(-1, q)
    y, c = error[:, hours].ravel(), cells(start, hours, age, a).ravel()
    ok = np.isfinite(y)
    order = np.argsort(c[ok], kind="stable")
    x, y, c = x[ok][order], y[ok][order], c[ok][order]
    ends = np.searchsorted(c, np.arange(n + 1))
    return np.array([np.column_stack([x[i:j].T @ x[i:j], x[i:j].T @ y[i:j]]) for i, j in zip(ends, ends[1:])])


def solve(total, some=0.05):
    """The weights, [after, sun, predictor].  Those for each hour of the day are drawn a little to the ones for all."""
    q = len(PREDICTORS)
    total = total.reshape(len(AFTER), len(SUN), q, q + 1)
    out = np.zeros((len(AFTER), len(SUN), q))
    for i, group in enumerate(total):
        both = group.sum(0)
        size = np.diag(np.diag(both[:, :q])) + 1e-6 * np.eye(q)
        mean = np.linalg.solve(both[:, :q] + 1e-3 * size, both[:, q])
        for j, one in enumerate(group):
            pull = some * size / len(SUN)
            out[i, j] = np.linalg.solve(one[:, :q] + pull, one[:, q] + pull @ mean)
    return out


def correction(weights):
    c = airports.Correction.__new__(airports.Correction)
    c.names, c.after, c.sun, c.weights = PREDICTORS, np.array(AFTER, float), np.array(SUN, float), weights
    return c


def go_through(first, last, o, a):
    """The forecasts of one period in their order.  Returns for each that counts its start, its errors, its predictors and its
    normal equations, and what has been learned at the end."""
    starts = [first + dt.timedelta(hours=12 * k) for k in range(int((last - first).total_seconds()) // 43200 + 1)]
    if o.have:
        starts = [s for s in starts if os.path.exists(os.path.join(o.work, name(s) + ".npz"))]
    with concurrent.futures.ThreadPoolExecutor(o.jobs) as pool:
        list(pool.map(lambda s: rerun(s, o.work, o.exe) and None, starts))
    times = sorted({s + dt.timedelta(hours=int(h)) for s in starts for h in HOURS})
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        seen = dict(zip(times, pool.map(lambda t: reports(t, o.work, a), times)))

    past, known, out = airports.Past(a), {}, []

    def learn(until_then):
        past.fade(until_then)
        for s, (e, x) in known.items():
            done, until = past.learned.get(name(s), 0), min(airports.HOURS, int((until_then - s).total_seconds()) // 3600)
            if until > done:
                hours = range(done + 1, until + 1)
                past.learn(s, hours, e[:, hours], x[:, hours])
                past.learned[name(s)] = until

    for s in starts:
        learn(s)
        rows = rerun(s, o.work, o.exe)
        e, x = airports.errors(rows["t"], np.array([seen[s + dt.timedelta(hours=int(h))] for h in HOURS]).T), airports.weather(rows)
        if s >= first + dt.timedelta(days=WARM):
            own = past.expect(s, HOURS, x)
            p = {age: airports.predictors(a, own, HOURS, age, e[:, age]) for age in AGES}
            best = {k: v.astype(np.float32) for k, v in p[airports.KNOWN].items()}
            out.append((s, e, best, sum(sums(s, p[age], e, age, a) for age in AGES)))
        known = {t: v for t, v in known.items() if s - t < dt.timedelta(days=4)}
        known[s] = e, x
    learn(min(starts[-1] + dt.timedelta(hours=airports.HOURS), now()))
    return out, past


def main():
    ap = argparse.ArgumentParser(description="Learn how to correct the temperatures at the airports from forecasts of past periods")
    ap.add_argument("--work", required=True, help="directory for the forecasts and the reports")
    ap.add_argument("--period", required=True, nargs=2, action="append", metavar=("FIRST", "LAST"),
                    help="first and last start of a period, such as 2026-11-18T00; may be given more than once, the newest last")
    ap.add_argument("--have", action="store_true", help="make no forecasts, and do with those that are in the work directory")
    ap.add_argument("--jobs", type=int, default=1, help="forecasts to make at a time")
    ap.add_argument("--exe", default=os.path.join(ROOT, "ngm"))
    ap.add_argument("--write", action="store_true", help="write the files that the live job uses")
    o = ap.parse_args()
    os.makedirs(o.work, exist_ok=True)
    a, kept = airports.Airports(), []
    # the files in the work directory have the airports by their place in the list, and the temperatures for their height
    listed, path = "\n".join(" ".join(r[k] for k in ("station", "lat", "lon", "height_m")) for r in a.rows), os.path.join(o.work, "airports.txt")
    if os.path.exists(path):
        with open(path) as f:
            if f.read() != listed:
                sys.exit("airports.csv has changed since the files in %s were made. Begin again with an empty work directory." % o.work)
    else:
        with open(path, "w") as f:
            f.write(listed)
    for period in o.period:
        some, past = go_through(*(fetch_gfs.parse_time(t, 12) for t in period), o, a)
        kept.append(some)

    for some, period in zip(kept, o.period):
        score = np.zeros((2, len(LEADS), 2))
        for s, e, p, _ in some:
            block, t0 = (s - some[0][0]).days // BLOCK, some[0][0]
            begin, end = t0 + dt.timedelta(days=BLOCK * block - APART - 2), t0 + dt.timedelta(days=BLOCK * (block + 1) + APART + 2)
            others = [x for part in kept for t, _, _, x in part if not begin < t < end]
            if not others:
                sys.exit("the period is too short to test anything")
            left = e - correction(solve(sum(others))).put_together(p, a, s, HOURS, airports.KNOWN)
            for k, x in enumerate((e, left)):
                for i, (u, v) in enumerate(LEADS):
                    part = x[:, u:v + 1]
                    score[k, i] += np.nansum(part ** 2), np.isfinite(part).sum()
        print("\n%s to %s: %d forecasts, typical error (root mean square) in K" % (*period, len(some)))
        for (u, v), n, c in zip(LEADS, score[0], score[1]):
            x, y = np.sqrt(n[0] / n[1]), np.sqrt(c[0] / c[1])
            print("%-14s uncorrected %.2f, corrected %.2f (%+.0f%%)" % ("+%d to +%d h" % (u, v), x, y, 100 * (y / x - 1)))

    if o.write:
        w = solve(sum(x for part in kept for _, _, _, x in part))
        with open(airports.WEIGHTS, "w") as f:
            f.write(json.dumps({"periods": o.period, "predictors": PREDICTORS, "after": AFTER, "sun": SUN})[:-1] + ',\n "weights": [\n'
                    + ",\n".join("  " + json.dumps(np.round(x, 3).tolist()) for x in w) + "\n]}\n")
        past.save(airports.START)
        print("wrote", airports.WEIGHTS, "and", airports.START)


if __name__ == "__main__":
    main()
