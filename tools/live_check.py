#!/usr/bin/env python3
"""
live_check.py - is there a GFS analysis that no stored forecast starts from yet?

The scheduled job asks this every hour before doing anything else, so that an hour with
nothing new costs a few seconds.  It needs only Python's standard library.

    python3 tools/live_check.py --repo nikob8/NGM_Rebirth --branch forecast-data

Prints the answer, and under GitHub Actions writes go=true or go=false for the next job.
It answers true when it cannot read the list of stored forecasts (the full job then
sorts that out), and false, with a warning, when the GFS servers cannot be reached.
"""
import argparse
import json
import os
import sys
import urllib.error
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fetch_gfs      # noqa: E402


def stored_ids(repo, branch, token):
    """Start times of the forecasts stored on the data branch; None if the list cannot be read."""
    url = "https://api.github.com/repos/%s/contents/index.json?ref=%s" % (repo, branch)
    headers = {"Accept": "application/vnd.github.raw", "User-Agent": "ngm-live-check"}
    if token:
        headers["Authorization"] = "Bearer " + token
    try:
        with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=30) as r:
            return [run["id"] for run in json.load(r).get("runs", [])]
    except urllib.error.HTTPError as e:
        return [] if e.code == 404 else None
    except (OSError, ValueError):
        return None


def main():
    ap = argparse.ArgumentParser(description="Is there a new GFS analysis to forecast from?")
    ap.add_argument("--repo", required=True, help="the GitHub repository, as owner/name")
    ap.add_argument("--branch", default="forecast-data", help="the branch that holds the stored forecasts")
    ap.add_argument("--every", type=int, default=12, help="hours between forecasts (default 12)")
    a = ap.parse_args()

    ids = stored_ids(a.repo, a.branch, os.environ.get("GH_TOKEN") or os.environ.get("GITHUB_TOKEN"))
    if ids is None:
        go, why = True, "The list of stored forecasts could not be read, so the full job will look."
    elif not ids:
        go, why = True, "No forecasts are stored yet."
    else:
        try:
            newest = fetch_gfs.latest_cycle(a.every)
            name = newest.strftime("%H UTC %d %b %Y")
            if newest.strftime("%Y%m%d%H") in ids:
                go, why = False, "Nothing new: the forecast from the %s analysis is already stored." % name
            else:
                go, why = True, "The %s analysis is out and has no forecast yet." % name
        except (fetch_gfs.NotAvailable, OSError) as e:
            go, why = False, "Could not look for a new GFS analysis: %s" % e
            if os.environ.get("GITHUB_ACTIONS"):
                print("::warning title=GFS data could not be reached::%s" % e)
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
