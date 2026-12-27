#!/usr/bin/env python3
"""
live_check.py - is there a live forecast to make now?

There is one start every three hours.  The scheduled job asks this before doing anything
else, so that a look with nothing to do costs a few seconds.  It needs only Python's
standard library.

    python3 tools/live_check.py --repo nikob8/NGM_Rebirth --branch forecast-data

Prints the answer, and under GitHub Actions writes go=true or go=false for the next job.
It answers true when it cannot read the list of stored forecasts (the full job then
sorts that out), and false, with a warning, when the GFS servers cannot be reached.
"""
import argparse
import datetime as dt
import http.client
import json
import os
import sys
import urllib.error
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fetch_gfs      # noqa: E402


def stored_starts(repo, branch, token):
    """The forecasts stored on the data branch, {start: hours from the GFS analysis to the start}; None if
    the list cannot be read."""
    url = "https://api.github.com/repos/%s/contents/index.json?ref=%s" % (repo, branch)
    headers = {"Accept": "application/vnd.github.raw", "User-Agent": "ngm-live-check"}
    if token:
        headers["Authorization"] = "Bearer " + token
    try:
        with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=30) as r:
            return {run["id"]: run.get("lead", 0) for run in json.load(r).get("runs", [])}
    except urllib.error.HTTPError as e:
        return {} if e.code == 404 else None
    except (OSError, ValueError, http.client.HTTPException):
        return None


def main():
    ap = argparse.ArgumentParser(description="Is there a new GFS analysis to forecast from?")
    ap.add_argument("--repo", required=True, help="the GitHub repository, as owner/name")
    ap.add_argument("--branch", default="forecast-data", help="the branch that holds the stored forecasts")
    ap.add_argument("--hours", type=int, default=24, help="look for missing starts this far back (default 24)")
    a = ap.parse_args()

    stored = stored_starts(a.repo, a.branch, os.environ.get("GH_TOKEN") or os.environ.get("GITHUB_TOKEN"))
    now = dt.datetime.now(dt.timezone.utc).replace(tzinfo=None)
    text = lambda when: when.strftime("%H UTC %d %b %Y")
    if stored is None:
        go, why = True, "The list of stored forecasts could not be read, so the full job will look."
    elif not stored:
        go, why = True, "No forecasts are stored yet."
    else:
        todo, newest = fetch_gfs.due(now, a.hours, stored), dt.datetime.strptime(max(stored), "%Y%m%d%H")
        go = bool(todo)
        why = "To do: the forecast%s from %s." % ("" if len(todo) == 1 else "s", ", ".join(text(when) for when, _ in todo)) if todo \
            else "Nothing to do: the newest forecast starts at %s." % text(newest)
        if not todo and now - newest > dt.timedelta(hours=7):
            why += " No newer GFS data could be found."
            if os.environ.get("GITHUB_ACTIONS"):
                print("::warning title=No new GFS data::The GFS servers cannot be reached, or the GFS is late.")
    print(why)
    out = os.environ.get("GITHUB_OUTPUT")
    if out:
        with open(out, "a") as f:
            f.write("go=%s\n" % ("true" if go else "false"))
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a") as f:
            f.write(why + "\n")


if __name__ == "__main__":
    main()
