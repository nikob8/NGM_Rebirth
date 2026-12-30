#!/usr/bin/env python3
"""
airports.py - temperature forecasts for airports, corrected by what the model got wrong there before.

A grid point stands for a square of 45 km (180 km in Hawaii), and an airport is one place in it: in a valley, by the water,
in a city.  Much of what the model gets wrong at one airport it gets wrong there every day, so it can be taken off the next
forecast.  The Weather Service has done so since 1969 and calls it model output statistics, or MOS.  The NGM's own came in 1989.

For the live job (tools/live_forecast.py) this

  1. reads the forecast off the model's grids at some 2,800 airports and takes it to their height (read_off());
  2. gets what the airports measured, from the archive of the Iowa Environmental Mesonet (Reports);
  3. keeps account of what the forecasts from 00 and 12 UTC got wrong at each airport, by the time of the day and by the
     weather that they had there: the wind, the moisture, the temperature and how it changes with height (Past);
  4. works out from this, from the airports around and from the newest reports what a new forecast will get wrong, and
     takes it off (Correction).

How much weight each part of 4 has is in airport_weights.json, which tools/learn_airports.py makes.

airports.csv is the list of the airports: those of the United States and Canada, and some of Mexico, Central America, the
Caribbean, northern South America and Greenland, that reported in at least half of the hours of a test in December 2026,
and a few other weather stations of the United States, such as the one on Mount Washington.  The large ones come first, then
the others that have an aviation forecast (TAF), and then the rest, by the length of their record.  The page shows them on
the map in this order for as long as there is room.
"""
import concurrent.futures
import csv
import datetime as dt
import io
import json
import os
import sys
import time
import zipfile
import zlib

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fetch_obs                                        # noqa: E402
from pack_web import pack_fields, unpack_fields         # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
LIST = os.path.join(HERE, "airports.csv")
HOURS = 48                  # length of a forecast
LAPSE = 0.0065              # K per metre, from the height of the model's ground to that of the airport
STEP = 0.1                  # what stored temperatures are rounded to
MISSING = -99.9             # stands for "no report" in stored temperatures; no airport here gets as cold
FORMAT = "ngm-airports-d8"
WEIGHTS = os.path.join(HERE, "airport_weights.json")
START = os.path.join(HERE, "airport_past.npz")          # what Past.save() wrote when the correction was made, to begin with
KNOWN = 3                   # hours after its start up to which a forecast is corrected by its own errors
DAYS = 30.0                 # the memory of Past
PARTS, WEATHER = 8, 8       # parts of a day in it, and numbers that weather() gives
UPPER = np.triu_indices(WEATHER, 0, WEATHER + 1)        # the part of the sums that says it all, the rest being the same again
INNER = UPPER[1] < WEATHER
FINE = 0.05                 # what weather() is rounded to when it is stored
URL = fetch_obs.URL.replace("data=alti", "data=tmpf")
READ = ["t2m", "zs", "u10", "v10", "rh", "t850", "tsfc"]
EARLY, LATE = 8, 30         # minutes after an hour from which its reports are asked for, and from which they are all in
ABSURD = 25.0               # K; a report further than this from the forecast is left out as a broken thermometer.  In the cold air of a
                            # valley the model can be 20 K off, so that a closer limit would hide some of its worst errors
PATIENCE = 300              # seconds after which no more reports are asked for in one pass, so that a slow archive does not hold up the forecast


class Airports:
    """The airports of airports.csv, in its order."""

    def __init__(self, path=LIST):
        with open(path, newline="") as f:
            self.rows = list(csv.DictReader(f))
        self.ids = [r["station"] for r in self.rows]
        self.number = {name: i for i, name in enumerate(self.ids)}
        self.lat, self.lon, self.height = (np.array([float(r[k]) for r in self.rows]) for k in ("lat", "lon", "height_m"))
        self.near = None            # see around()

    def __len__(self):
        return len(self.ids)

    def around(self, values):
        """The mean of the airports around each one, [airport, ...], closer to nothing where there are few.  It counts most within
        150 km and 150 m of height."""
        if self.near is None:
            a, b = np.radians(self.lat), np.radians(self.lon)
            p = np.stack([np.cos(a) * np.cos(b), np.cos(a) * np.sin(b), np.sin(a)], 1)
            km = 6371 * np.arccos(np.clip(p @ p.T, -1, 1))
            w = np.exp(-0.5 * (km / 150) ** 2 - 0.5 * ((self.height[:, None] - self.height) / 150) ** 2) * (km < 500)
            np.fill_diagonal(w, 0)
            self.near = w.astype(np.float32)
        ok = np.isfinite(values)
        return (self.near @ np.where(ok, values, 0).astype(np.float32)) / (self.near @ ok.astype(np.float32) + 1)

    def listing(self):
        """What the page needs to know of them."""
        return {"airports": [[r["station"], r["name"], r["place"], float(r["lat"]), float(r["lon"]), int(r["height_m"]), r["zone"]] for r in self.rows]}


# -- what the model says ----------------------------------------------------
def read_off(folder, meta, airports, hours=range(HOURS + 1)):
    """What a run says at every airport, {name: [airport, hour]}, from the frames that ./ngm wrote: between the four points
    around the airport of the finest grid that has it.  `t` is the temperature 2 m above the ground, at the airport's height;
    READ has the rest, for the correction."""
    r = meta["re"] * np.cos(np.radians(airports.lat)) / (1 + np.sin(np.radians(airports.lat)))
    a = np.radians(airports.lon - meta["lonc"] - 90)
    x, y = r * np.cos(a), r * np.sin(a)
    names = meta["fields"]
    out = {name: np.full((len(airports), len(hours)), np.nan) for name in READ}
    places, pos = [], 0
    for g in meta["grids"]:
        i, j = (x - g["x0"]) / g["dx"], (y - g["y0"]) / g["dx"]
        ok = np.flatnonzero((i >= 3) & (i <= g["nx"] - 4) & (j >= 3) & (j <= g["ny"] - 4))      # clear of the edge, where the grids are joined
        i0, j0 = i[ok].astype(int), j[ok].astype(int)
        u, v = i[ok] - i0, j[ok] - j0
        corner = pos + j0 * g["nx"] + i0
        places.append((ok, g["nx"] * g["ny"], corner[None] + np.array([[0], [1], [g["nx"]], [g["nx"] + 1]]),
                       np.array([(1 - v) * (1 - u), (1 - v) * u, v * (1 - u), v * u])))
        pos += len(names) * g["nx"] * g["ny"]
    for k, hour in enumerate(hours):
        data = np.memmap(os.path.join(folder, "f_%03d.bin" % hour), "<f4", "r")
        if data.size != pos:
            raise ValueError("the frames in %s do not fit their description" % folder)
        for ok, size, at, weight in places:
            for name in READ:
                out[name][ok, k] = (data[at + names.index(name) * size] * weight).sum(0)
    out["t"] = out["t2m"] + LAPSE * (out["zs"] - airports.height[:, None])
    return out


# -- what was measured ------------------------------------------------------
def measured(when, airports, tries=3):
    """The temperature that each airport reported nearest to that time (deg C), or nan."""
    stamp = lambda m: (when + dt.timedelta(minutes=m)).strftime("%Y-%m-%dT%H:%MZ")
    out, best = np.full(len(airports), np.nan), {}
    try:
        answer = list(csv.DictReader(io.StringIO(fetch_obs.download(URL.format(a=stamp(-fetch_obs.BEFORE), b=stamp(fetch_obs.AFTER)), tries))))
    except csv.Error as e:
        raise ValueError("the archive's answer is no table: %s" % e)
    for r in answer:
        i = airports.number.get(r.get("station"))
        try:
            t = (float(r["tmpf"]) - 32) / 1.8
            off = abs((dt.datetime.strptime(r["valid"], "%Y-%m-%d %H:%M") - when).total_seconds())
        except (KeyError, TypeError, ValueError):
            continue                              # M stands for missing
        if i is not None and -65 < t < 55 and off < best.get(i, 1e9):
            best[i], out[i] = off, t
    return out


class Reports:
    """What the airports measured in the past days, hour by hour, kept in a file for the page and for the next time."""

    def __init__(self, airports, path):
        self.airports, self.path = airports, path
        self.first, self.hours = None, {}           # {time: (temperatures, whether they are all in)}
        old = read_rows(path, airports)
        if old and "measured" in old[0]:
            first = dt.datetime.strptime(old[1]["first"], "%Y-%m-%dT%H:%M:%SZ")
            for k, (row, state) in enumerate(zip(old[0]["measured"].T, old[1]["state"])):
                if state != "0":
                    self.hours[first + dt.timedelta(hours=k)] = (row, state == "2")

    def update(self, first, now):
        """Get the hours from `first` on that are not there yet, and forget those before.  Returns how many are new, and what
        went wrong if some could not be had, which a later pass makes up for."""
        want, t = [], first
        while t + dt.timedelta(minutes=EARLY) <= now:
            if not self.hours.get(t, (None, False))[1]:
                want.append(t)
            t += dt.timedelta(hours=1)
        self.hours = {t: v for t, v in self.hours.items() if t >= first}
        new, problem, begun = 0, None, time.monotonic()
        with concurrent.futures.ThreadPoolExecutor(3) as pool:          # the newest first: a new forecast needs them most
            for k in range(0, len(want), 3):
                if time.monotonic() - begun > PATIENCE:
                    problem = "the rest have to wait, after %d of %d hours" % (k, len(want))
                    break
                batch = want[::-1][k:k + 3]
                for t, job in [(t, pool.submit(measured, t, self.airports)) for t in batch]:
                    try:
                        row = job.result()
                    except (OSError, ValueError) as e:
                        problem = e
                        continue
                    if np.isfinite(row).sum() > 0.3 * len(row):         # otherwise most are still to come, or were lost
                        self.hours[t] = (row, t + dt.timedelta(minutes=LATE) <= now)
                        new += 1
                if problem:
                    break
        return new, problem

    def at(self, when):
        return self.hours.get(when, (np.full(len(self.airports), np.nan), False))[0]

    def complete(self, when):
        return self.hours.get(when, (None, False))[1]

    def save(self):
        if not self.hours:
            return
        first, last = min(self.hours), max(self.hours)
        times = [first + dt.timedelta(hours=h) for h in range(int((last - first).total_seconds() // 3600) + 1)]
        write_rows(self.path, self.airports, {"measured": np.array([self.at(t) for t in times]).T}, first=first.strftime("%Y-%m-%dT%H:00:00Z"),
                   state="".join("0" if t not in self.hours else "2" if self.complete(t) else "1" for t in times))


# -- what the model gets wrong ----------------------------------------------
def weather(rows):
    """What the errors at an airport may go by, [airport, hour, WEATHER], each about 0 on average and 1 in size: beside a
    constant the wind near the ground, the moisture of the air, how much warmer it is there than at 850 hPa, where the wind
    is from, the temperature itself, and how much warmer the lowest layer of the model is."""
    wind = np.hypot(rows["u10"], rows["v10"])
    return np.stack([np.ones_like(wind), wind / 3 - 1, (rows["rh"] - 60) / 25, (rows["t"] - rows["t850"] - 2) / 7,
                     rows["u10"] / 4, rows["v10"] / 4, (rows["t"] - 5) / 10, (rows["tsfc"] - rows["t2m"]) / 2], -1)


def errors(model, seen):
    """Forecast minus measured, without what is too far off to be anything but a broken thermometer."""
    e = model - seen
    return np.where(np.abs(e) <= ABSURD, e, np.nan)


class Past:
    """What the model gets wrong at every airport: a regression of its errors on the weather that it forecast, for each part of
    the day.  It is kept as sums, to which new errors are added, and in which an error counts for less the older it is, by a
    factor e in DAYS days."""

    def __init__(self, airports):
        self.airports = airports
        self.sums = np.zeros((len(airports), PARTS, WEATHER, WEATHER + 1), np.float32)      # of the products of weather() with itself and the error
        self.until = None           # the time that the sums are for
        self.learned = {}           # {start of a forecast as 2026123000: the hours of it that have been learned from}

    @classmethod
    def load(cls, path, airports):
        """What save() wrote, for the airports of today's list, or None."""
        p = cls(airports)
        try:
            with np.load(path) as f:
                at = np.array([airports.number.get(name, -1) for name in str(f["airports"]).split(" ")])
                upper = f["sums"].astype(np.float32)
                if upper.shape != (len(at), PARTS, len(UPPER[0])) or not np.isfinite(upper).all():
                    return None
                both = np.zeros((len(at),) + p.sums.shape[1:], np.float32)
                both[:, :, UPPER[0], UPPER[1]] = upper
                both[:, :, UPPER[1][INNER], UPPER[0][INNER]] = upper[:, :, INNER]
                p.sums[at[at >= 0]] = both[at >= 0]
                p.until = dt.datetime.strptime(str(f["until"]), "%Y%m%d%H")
                p.learned = {k: int(v) for k, v in json.loads(str(f["learned"])).items()}
        except (OSError, EOFError, ValueError, KeyError, zipfile.BadZipFile, zlib.error):
            return None
        return p

    def save(self, path):
        with open(path + ".part", "wb") as f:
            np.savez_compressed(f, airports=" ".join(self.airports.ids), until=self.until.strftime("%Y%m%d%H"), learned=json.dumps(self.learned),
                                sums=self.sums[:, :, UPPER[0], UPPER[1]].astype(np.float16))
        os.replace(path + ".part", path)

    def fade(self, now):
        """Let the errors grow old until `now`."""
        if self.until and now > self.until:
            self.sums *= np.exp((self.until - now).total_seconds() / 86400 / DAYS)
        self.until = max(now, self.until or now)

    def learn(self, start, hours, error, x):
        """Add the errors [airport, hour] of the forecast from `start` at some of its hours, whose weather() is x."""
        for k, h in enumerate(hours):
            valid = start + dt.timedelta(hours=int(h))
            f = np.exp((valid - self.until).total_seconds() / 86400 / DAYS)
            ok = (np.isfinite(error[:, k]) & np.isfinite(x[:, k]).all(1))[:, None]
            one, y = np.where(ok, x[:, k], 0), np.where(ok, error[:, k, None], 0)
            self.sums[:, valid.hour * PARTS // 24] += f * one[:, :, None] * np.concatenate([one, y], 1)[:, None, :]

    def expect(self, start, hours, x):
        """The errors to expect in a forecast by its weather, [airport, hour].  They are drawn to 0 where there is little to go by."""
        apart = np.arange(PARTS) * 24 / PARTS
        apart = np.minimum(apart, 24 - apart)
        near = np.exp(-0.5 * (apart / 2) ** 2)            # the parts of the day next to each one count too
        sums = np.einsum("npij,pk->nkij", self.sums, np.array([np.roll(near, k) for k in range(PARTS)]))
        b = np.linalg.solve(sums[..., :-1] + np.diag([8.0] + [40.0] * (WEATHER - 1)), sums[..., -1:])[..., 0]
        z = (((start.hour + np.asarray(hours)) % 24) + 0.5) * PARTS / 24 - 0.5         # from the middle of one part to that of the next
        k = np.floor(z).astype(int)
        u = (z - k)[None, :, None]
        return np.sum(((1 - u) * b[:, k % PARTS] + u * b[:, (k + 1) % PARTS]) * x, -1)


def write_weather(path, x, airports):
    """weather() of a forecast, for learning from it when its hours have passed"""
    with open(path + ".part", "wb") as f:
        np.savez_compressed(f, airports=" ".join(airports.ids), x=np.rint(np.clip(x[..., 1:] / FINE, -127, 127)).astype(np.int8))
    os.replace(path + ".part", path)


def read_weather(path, airports):
    """What write_weather() wrote, for the airports of today's list, with nan for those that were not on it; or None"""
    try:
        with np.load(path) as f:
            ids, x = str(f["airports"]).split(" "), f["x"] * FINE
    except (OSError, EOFError, ValueError, KeyError, zipfile.BadZipFile, zlib.error):
        return None
    if x.shape != (len(ids), HOURS + 1, WEATHER - 1):
        return None
    out = np.full((len(airports), HOURS + 1, WEATHER), np.nan)
    for name, one in zip(ids, x):
        if name in airports.number:
            out[airports.number[name], :, 0], out[airports.number[name], :, 1:] = 1, one
    return out


def predictors(airports, own, hours, age, latest):
    """What a correction is put together from, {name: [airport, hour]}: the errors to expect at each airport (`own`) and at those around
    it, and what the forecast has got wrong beyond that `age` hours after its start, by the newest reports, there and around."""
    now = latest - own[:, list(hours).index(age)]
    near, one = airports.around(now), np.ones(own.shape)
    return {"own": own, "around": airports.around(own), "now": np.where(np.isfinite(now), now, near)[:, None] * one, "now_around": near[:, None] * one}


class Correction:
    """The weights of the predictors, by the hours since the newest report and by the hour of the day at the airport."""

    def __init__(self, path=WEIGHTS):
        with open(path) as f:
            j = json.load(f)
        self.names, self.after, self.sun, self.weights = j["predictors"], np.array(j["after"], float), np.array(j["sun"], float), np.array(j["weights"])

    def error(self, past, rows, start, age, latest):
        """The error to expect in a forecast, [airport, hour].  `latest` is what it got wrong `age` hours after its start."""
        hours = np.arange(HOURS + 1)
        return self.put_together(predictors(past.airports, past.expect(start, hours, weather(rows)), hours, age, latest), past.airports, start, hours, age)

    def put_together(self, p, airports, start, hours, age):
        i = np.interp(np.asarray(hours) - age, self.after, np.arange(len(self.after)))[None, :]
        step = 24 / len(self.sun)
        j = (((start.hour + np.asarray(hours))[None, :] + airports.lon[:, None] / 15 - self.sun[0]) % 24) / step
        i, j = np.broadcast_arrays(i, j)
        i0, j0 = np.minimum(i.astype(int), len(self.after) - 2), j.astype(int) % len(self.sun)
        u, v, j1 = i - i0, j - np.floor(j), (j0 + 1) % len(self.sun)
        out = np.zeros(i.shape)
        for k, name in enumerate(self.names):
            w = self.weights[:, :, k]
            out += p[name] * ((1 - u) * ((1 - v) * w[i0, j0] + v * w[i0, j1]) + u * ((1 - v) * w[i0 + 1, j0] + v * w[i0 + 1, j1]))
        return np.clip(out, -ABSURD, ABSURD)


# -- files ------------------------------------------------------------------
def write_rows(path, airports, rows, **more):
    """rows: {name: [airport, hour]}, in deg C, as packed JSON like a chart"""
    out = dict(more, format=FORMAT, airports=" ".join(airports.ids), fields=list(rows))
    out.update(pack_fields([np.where(np.isfinite(a), a, MISSING) for a in rows.values()], [STEP] * len(rows)))
    with open(path + ".part", "w") as f:
        json.dump(out, f, separators=(",", ":"))
    os.replace(path + ".part", path)


def read_rows(path, airports):
    """What write_rows() wrote, for the airports of today's list: ({name: [airport, hour]}, the rest of the file), or None"""
    try:
        with open(path) as f:
            j = json.load(f)
        if j["format"] != FORMAT:
            return None
        ids, arrays = j.pop("airports").split(" "), unpack_fields(j)
    except (OSError, ValueError, KeyError, TypeError):
        return None
    out = {}
    for name, a in zip(j["fields"], arrays):
        out[name] = np.full((len(airports), a.shape[1]), np.nan)
        for k, row in zip(ids, np.where(a < MISSING + STEP / 2, np.nan, a)):
            if k in airports.number:
                out[name][airports.number[k]] = row
    return out, j
