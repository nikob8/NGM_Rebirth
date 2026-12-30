# NGM re-creation

A working re-creation of the Nested Grid Model (NGM), the regional forecast model the
U.S. National Weather Service ran from 1985 into the 2000s. It is a new, compact
implementation of the same kind of model, written from the published descriptions. It is
not a port of the original Fortran, apart from the radiation codes that NASA published,
and it will not reproduce the original's numbers.

* about 7,800 lines of C, and tables of mountains, coasts, plants and what the
  modern mode has learned, with no dependencies beyond the C library
* two modes to choose between: a modern one, which is the default and what the live
  forecasts use, and the original, with the NGM's own numerics and its own physics,
  written from the reports that describe them and set up like the operational model of
  1988
* a 48-hour forecast of the modern mode, with grid points 45 km apart over North America,
  takes about five minutes on one 2.3 GHz core and two on four, and inside a web browser, as
  WebAssembly, about nine minutes on one core and three on four;
  the original mode, on the NGM's own grids of 1985, takes 69 s on one core
* a small website that starts runs and draws the charts, with or without a server
* tells rain, snow, sleet and freezing rain apart
* starts from real weather: any date from 1959 to 2021, taken from the ERA5 reanalysis,
  or today's weather, taken from NOAA's GFS analysis
* makes a live 48-hour forecast every three hours on GitHub Actions, with a chart for every
  hour, and publishes it with GitHub Pages
* keeps a track record of how the forecasts from 00 and 12 UTC turned out, with the errors of
  the original mode and of the GFS itself from the same start beside it

## Quick start

    make                    # builds ./ngm  (any C compiler)
    python3 server.py       # then open http://127.0.0.1:8080

The package ships with one case, the "Storm of the Century" of 12 to 14 March 1993, so
this works with no downloads and nothing beyond Python's standard library.

`make omp` builds the same program using all cores.

## The website

`server.py` serves the page in `web/`, runs the model on your machine when you press
Run, and streams the charts back as the forecast advances. "Another date" downloads the
analyses for a new start time (about 10 s) and adds it to the list.

The chart called **Temperature** shows it 2 m above the ground, where thermometers stand, in steps of
10 °C with the freezing line drawn in. Forecasts that were stored before it came, at the end of December
2026, have the temperature of the model's lowest layer in its place, whose middle was some 90 m up.

On a live forecast the numbers on this chart are the temperatures at airports, corrected by what the model
got wrong there in the past weeks (see "Temperature at the airports"). The panel under the map has the 48 hours
at one airport of some 2,800: type its name or code, or click near it on the map. It shows the corrected
and the uncorrected forecast, what the airport has measured since the start, and the highs and lows. The page
remembers the airport and whether you want °C or °F, in your browser only.

The chart called **Precip type** shows what the precipitation falls as: rain, snow, sleet
or freezing rain. Each type has its own colour and the symbol that weather maps use for it.
The colour is the type that most of the precipitation since the chart before fell as, and
the shade is the amount. Where the charts are an hour apart, that is the past hour, and the
shades begin at smaller amounts. Pointing at a place lists the amount of each type there.

The page calls the two modes of the model **Updated NGM** (the modern mode) and **Original
NGM** (the original mode). "Model version" chooses the one for the next run, and the label
above the map names the one that made the forecast on screen. Each runs on its own grids
unless "Grids" says otherwise. A coarser set makes a quicker forecast.

The dark bar under the map is the player. Play runs through the forecast, and Earlier and
Later, or the left and right arrow keys, go one chart back or on; holding a key down runs
through it too. The bar stays at the bottom of the window while the map is on screen, and
its time axis covers the whole forecast: a white mark is a chart you can look at now. There
is a chart for every hour. Each is what the model had computed at that hour, and nothing is
interpolated between charts further apart.

    python3 server.py --host 0.0.0.0 --port 8080     # reachable from other machines

Anyone who can reach the server can start runs and trigger downloads. It allows two runs
at a time, validates every input and never passes text to a shell, but it has no login.
Keep it on localhost, or put it behind your own reverse proxy and login before exposing
it to the internet.

The same `web/` folder also works as a plain static site with no server at all: the page
then runs the model inside the browser tab from `web/ngm.wasm`, using the cases packed in
`web/demo/`. For that the browser has to know WebAssembly's vector instructions, which Chrome
does since version 91, Firefox since 89 and Safari since 16.4; an older one gets a message that
says so. Copy the folder to any static host.

There the model runs on as many processor cores as the browser offers, up to eight, and gives the
same forecast to the last digit whatever their number. Browsers let the threads of a page share
their memory only if the page comes with two special headers, which GitHub Pages cannot send. So
the page adds them itself, through a small service worker (`web/sw.js`): on the first visit it
sets that up and loads once more. That needs https or localhost. Elsewhere, or if it fails, the
model runs on one core.

To add a case to the static copy:

    python3 tools/pack_web.py cases/superstorm93 --id superstorm93 \
        --name "Storm of the Century" --watch=24,48,-98,-62

`pack_web.py` packs the verifying analyses twice, once as each set of numerics holds
them, because the original numerics have their own layers and grids. For a case
without the second set, the page compares an original-numerics forecast with the modern
set and says so under the scores: its 500 mb error can then be off by up to about 4 m.

## Other dates

    pip install numpy numcodecs
    python3 tools/fetch_era5.py 1996-01-06T12 --hours 48 --out cases/blizzard96 \
        --name "Blizzard of 1996"

This reads ERA5 on a 1.5 degree grid and 13 pressure levels from the public WeatherBench 2
archive (Google Cloud Storage, no account needed) and writes the starting analysis, with the
snow on the ground and the state of the soil, plus the analyses the forecast is later scored
against. Dates run from 2 January 1959 to the
end of 2021, at 00, 06, 12 and 18 UTC.

## Today's weather

    pip install numpy eccodes
    python3 tools/fetch_gfs.py latest --out cases/today --name "Today"
    ./ngm --case cases/today --out runs/today --hours 48

This reads the newest GFS analysis, which NOAA publishes every six hours about three and
a half hours after its nominal time, on a 1 degree grid and 23 pressure levels. The original
mode reads 13 of these, the ones that the ERA5 cases have. Only the fields the model needs are
downloaded, about 9 MB. A time such as `2026-12-01T12` works in place of `latest` (the archive
goes back to 2021), and `--hours 48` also fetches the later analyses to score a past forecast
against. The case shows up in the website's list like any other.

The model covers the whole northern hemisphere, with a wall at the equator in the original mode and
an edge at 18°S in the modern one, where the weather stays as it was at the start. So it needs nothing
from outside during the run. Only the starting state comes from GFS; the forecast after that is the
model's own.

## Live forecasts

`.github/workflows/live-forecast.yml` runs the model on GitHub's machines every three hours
and stores a chart for every hour of the 48. None of it costs anything for a public
repository.

NOAA makes a GFS analysis only every six hours, for 00, 06, 12 and 18 UTC, and it is out three
and a half hours later, together with the first hours of the GFS's own forecast. Each start
takes the newest of these that there is:

| start | begins from | made at about |
|------|------|------|
| 03, 09, 15 and 21 UTC | the GFS's forecast for 3 hours after its last analysis | half an hour to an hour after the start |
| 06 and 18 UTC | the GFS's forecast for 6 hours after its last analysis | up to half an hour after the start |
| 00 and 12 UTC | the same, and once more from the analysis when that is out | up to half an hour after the start, and again three and a half to four hours after it |

So there is a newer forecast every three hours, but new observations come in only every six.
"What a start between two analyses is worth", below, has the numbers.

A pass of the job

1. fetches the GFS data and runs the 48-hour forecasts that are due;
2. runs the original mode from the 00 and 12 UTC analyses, so that the two can be compared;
3. scores the stored forecasts from the 00 and 12 UTC analyses whose hours have passed against
   the GFS analyses for those times, and adds the scores to the track record, with those of the
   GFS's own forecasts from the same starts;
4. corrects the temperatures of the new forecasts at the airports by what earlier ones got wrong there, and
   scores the corrected and the uncorrected ones against the airports' reports (see "Temperature at the
   airports");
5. keeps the eight newest forecasts (one day) and the six newest from the 00 and 12 UTC analyses
   (three days), and drops older ones, whose scores stay in the record. The newest four keep
   their hourly charts, the others one for every third hour;
6. publishes the page with the forecasts to GitHub Pages.

The page then opens on the latest forecast, at the chart nearest to the present. Earlier
forecasts stay in the list with their scores and error maps. "Live track record" shows the
average error at each lead time over every forecast scored so far. Only those from the 00 and 12
UTC analyses count there and in the plot, so that the record goes on as it began, and all three
models in it start from the same data. Such a forecast is stored once and never recomputed: the
record shows what the model said at the time, whatever is changed in the model later. The modern
mode got higher mountains, finer grids, a new way of making rain and snow, more layers, a closer and
quieter start, a cure for its steady errors, a larger 45 km grid, a ground with snow and soil, an outer
grid without a wall at the equator, a correction of what it gets wrong every time, and then heavier
showers over land, all at the end of December 2026 (see "Upgrades to the modern mode"), so its errors
from before and after that do not come from the same model.

The plot under the map follows the error of both modes over time, with that of the GFS for
comparison. The page calls the modes Original NGM and Updated NGM; the second is the modern
mode, which makes the forecasts on the page. A thin line joins the single forecasts, each
averaged over its four lead times, and a thick line is their average over the past seven
days. A dashed line marks where the modern mode's finer grids begin. Buttons switch to one
lead time, and from sea-level pressure to 500 mb height or 850 mb temperature.

All three start at the same times and are scored against the same analyses and over the
same area, on a grid of 91 km: the 1985 grid C, whatever grids a forecast was made on. The
GFS's forecasts come from NOAA's archive. They are taken onto the modern mode's grids and
layers, as the analyses are, and scored there. The analyses are the GFS's own, which favours
it a little.

The original mode joined the job at the end of December 2026. Its forecasts from the starts
before that, back to 1 December, were computed afterwards from the same GFS analyses, which
NOAA's archive still holds, and `record.json` marks them as `hindcast`. Scores that the
original mode or the GFS lacks are filled in in the same way by the next pass, which spends
up to 20 minutes on it.

To switch it on, once: in the repository on GitHub open **Settings**, then **Pages** in
the left-hand list, and under "Build and deployment" set **Source** to **GitHub
Actions**. The next run publishes the site at `https://<user>.github.io/<repository>/`.
To start a run by hand, open the **Actions** tab, choose **Live forecast** and press
**Run workflow**.

**The clock.** GitHub leaves out most runs of a schedule. Of the hourly ones of this job it
started about three a day in December 2026, on average eight hours apart, which is not
enough for a forecast every three hours. `.github/workflows/clock.yml` keeps time instead. Each
of its runs waits for half an hour, looks whether a forecast is due, starts the job above if one
is, and starts the next run of itself. GitHub does the waiting, and no machine is kept busy. It
takes one more setting, which only the owner of the repository can make:

1. Open **Settings**, then **Environments**, and click **clock**. GitHub adds it to the list when
   the clock first runs. If it is not there yet, press **New environment**, name it `clock` and
   press **Configure environment**.
2. Tick **Wait timer**, enter 30 minutes and press **Save protection rules**.
3. Open the **Actions** tab, choose **Forecast clock** and press **Run workflow**.

Without the wait timer the clock does not go on by itself, and the forecasts come when GitHub
happens to start the schedule. To stop the clock, choose **Forecast clock** on the Actions tab
and disable the workflow in the menu with the three dots.

Things to know:

* The track record and the forecasts that go into it live on a branch called `forecast-data`,
  as a single commit that is replaced with every forecast. Deleting that branch erases the track
  record. What the page shows for a day at most, the hourly charts and the forecasts from the
  other starts, is kept in the cache of GitHub Actions instead, because GitHub may never clear
  away what has been replaced on a branch. If the cache is lost, the forecasts of the past 12
  hours from the other starts are made again, and those from 00 and 12 UTC keep a chart for
  every third hour.
* A start that was missed is filled in by the next pass, if it is no more than 12 hours back,
  or a day for 00 and 12 UTC. For a forecast right away, use **Run workflow**.
* A [globe](https://github.com/nikob8/atmospheric-website) on another site shows the live forecasts too. For it the
  newest forecast has more files, for every hour: `w_000.json` and so on, beside its charts and packed like them.
  They hold the wind 10 m above the ground (`u10` and `v10`, towards the east and the north) and at 850, 700, 500,
  300 and 200 mb (`u850` and so on), and the height and the absolute vorticity at 850, 700 and 300 mb (`z850`,
  `avor850`). `winds` in `live/index.json` says which forecast has these files. For the globe's skew-T diagrams it also has
  the air above every point, for every third hour: `s_000.json` and so on, on all grids but the finest, with the
  temperature, how far the dew point is below it, and the wind, near the ground (`t@0`, `dew@0`, `u@0`, `v@0`) and in the
  layers up to about 100 mb (`t@1` and up). `sigma` in the forecast's `meta.json` says how high each is, as a part of the
  pressure at the ground, `psfc`. `soundings` in `live/index.json` lists their hours. The model has no humidity
  of its own 2 m above the ground, so there the dew point is worked out from that of its lowest layer.
* GitHub pauses the schedule of a repository that sees no activity for 60 days. The jobs
  renew themselves to prevent that. If one is ever paused all the same, GitHub
  sends an email, and the **Enable workflow** button on the Actions tab restarts it.
* Scores are against the GFS analysis, on a 1 degree grid, over the area of the 1985 grid C
  north of 20N. That is a fair test of the large-scale pattern, not of local weather.

The same thing runs on any machine, and the result is a folder any static host can serve:

    python3 tools/live_forecast.py --data live-data --site site
    python3 -m http.server -d site 8080

### What a start between two analyses is worth

I ran the modern mode, as it was before its new way of making rain and snow, for 20 GFS cycles
from 1 to 24 December 2026, five for each time of day, and compared the starts that follow each
other. All errors in a row are for the same moment, so many hours after the cycle, against the
GFS analyses and over the same area as in the track record. They are sea-level pressure in hPa / 500 mb height in m:

| hours after the cycle | from its analysis | 3 h later, from the GFS's 3 h forecast | 6 h later, from its 6 h forecast | 6 h later, from the next analysis |
|------|------|------|------|------|
| 12 | 1.92 / 14.2 | 1.74 / 11.7 | 1.63 / 11.5 | 1.62 / 11.3 |
| 24 | 2.37 / 16.5 | 2.34 / 17.2 | 2.27 / 16.5 | 2.26 / 16.3 |
| 36 | 3.05 / 22.2 | 3.05 / 21.7 | 2.86 / 20.5 | 2.86 / 20.4 |
| 48 | 3.70 / 28.5 | 3.60 / 26.6 | 3.43 / 25.6 | 3.42 / 25.4 |

* Each step of three hours helps a little. Averaged over the four times, the start 3 hours later
  has 3% less error in pressure and 5% less in 500 mb height, and is better in 14 and 16 of the
  20 cases. The start 6 hours later has another 5% and 4% less, and is better than the one
  before it in 15 and 16.
* A start from the GFS's 6 hour forecast is nearly as good as one from the analysis for the same
  time, which is out three and a half hours later: 0.2% more error in pressure and 1% more in
  500 mb height. That is why a forecast does not wait for the analysis.
* The Rapid Refresh (RAP), another model of the National Weather Service, has a new analysis with
  new observations every hour. In eight of the cases I laid its analysis over the GFS's 3 hour
  forecast, where it covers North America. The errors grew in all eight, by 8% in pressure and
  10% in 500 mb height. The two do not fit together without a step that balances them, so the
  starts in between use the GFS alone. The model has such a step since then (see "A quieter
  start"), but I have not tried the RAP again with it.

## Command line

    ./ngm --case cases/superstorm93 --out runs/demo --hours 48
    ./ngm --case cases/superstorm93 --out runs/orig --hours 48 --numerics original
    ./ngm --ideal wave --out runs/wave --hours 240 --every 6     # dry baroclinic wave test
    ./ngm --ideal moist --out runs/moist --hours 240             # the same on a water planet
    ./ngm --help

`--layout` chooses the grids. 6 is the modern mode's own set, with 182, 91 and 45 km between points,
the outermost of them from the pole to 18°S. 7 is the same without the 45 km grid, for a quick trial. 5
has a wall at the equator, as the modern mode had it until the end of December 2026, and 4 the smaller
45 km grid from before that as well. 2 is the 1985 set-up with grids A, B and C of 363,
182 and 91 km, which the original mode runs on. 0 and 1 are the outermost and the outer two of those
three. 3 is the two-grid set-up used from August 1991, 182 and 91 km (about a minute for 48 h on one
core in the modern mode).

`--quiet-start 0` switches off the digital filter that calms the modern mode's start. Any other number
up to 24 is the span of the filter in hours (see "A quieter start"); less than 20 minutes is too short
to filter anything.

`--layers 24` gives the modern mode the 24 layers that it had in the last days of December 2026, with
one in place of the lowest two of now. `--layers 16` gives it the 16 that it had before that, and lets it
read its starting data as it did then.

`--learned 0` leaves in what the modern mode has learned to take out (see "No wall at the equator, and what
the model has learned"). It needs 25 layers and an outermost grid to 18°S: with `--layout` 0 to 5, `--layers` 24 or
16, or `--package original` the model runs without it, so compare such runs with `--learned 0`. `--follow 6` is for
learning it anew, by way of `tools/learn.py`.

`--hold-mean 0` lets the mean state of the tropics drift in the modern mode (see "Steady errors"), and
the mean temperature of the hemisphere in the original.

`--numerics original` runs the NGM's own numerics and physics in place of the modern ones
(see "The two modes" below); the website has the same choice under "Model version".
`--package modern` or `--package original` chooses the physics by itself, which shows how much
of a difference between the modes comes from the physics. `--terrain mean` or
`--terrain smooth` does the same for the mountains (see "Upgrades to the modern mode").

`--obs FILE` lets the modern mode assimilate the pressure that airports measured (see "Pressure from
the airports"). `tools/fetch_obs.py` gets the reports for a case:

    python3 tools/fetch_gfs.py 2026-12-20T00 --out cases/dec20
    python3 tools/fetch_obs.py cases/dec20 --hold-back 0.2       # keep a fifth of the airports for checking
    ./ngm --case cases/dec20 --out runs/dec20 --obs cases/dec20/obs.csv

`--spread`, `--insert`, `--errors`, `--obs-wind` and `--fade` change how it is done. The fit to every
airport before and after goes to `obs_fit.csv`. Before is the first guess, which counts what is still
to be fed in of an earlier correction, and after counts all of the new one.

The output directory must exist. Output is `meta.json`, one `f_HHH.bin` frame per output
time (22 chart fields on every grid, float32; the last six are the parts of the
precipitation that fell as snow, sleet and freezing rain, the temperature 2 m above the ground and
the wind 10 m above it), `a_HHH.bin` with the verifying
analysis on the same grids, and `scores.csv`. `tools/ngmrun.py` reads these in Python and
`tools/track.py runs/demo` prints the track of the deepest low against the analysis.

## What is the same as the NGM

* hydrostatic primitive equations in sigma coordinates, with surface pressure,
  potential temperature, wind and specific humidity as the forecast variables
* layers that follow the ground, thin near it and near the top: with the original numerics the
  operational model's own sixteen, in the modern mode 25
* polar stereographic grids true at 60N with 105W pointing down; a hemispheric grid A
  (363 km), grid B (182 km) and grid C (91 km) over North America, each nested 2:1 with
  the time step halved, and with two-way interaction (the fine grid gets its boundary from
  the coarse one and overwrites the coarse grid's interior); the modern mode's own grids are
  built in the same way, but twice as fine
* a symmetry wall at the equator, with the starting data made symmetric in the tropics; the modern
  mode's outermost grid goes on to 18°S instead
* physics for the processes that the NGM had: radiation with a daily cycle, bulk surface
  fluxes, vertical mixing, dry convective adjustment, convection, and grid-scale rain that
  starts before the air is saturated and evaporates on its way down
* the 1991 change to two grids (hemispheric 182 km plus a large 91 km grid) is available
* with `--numerics original`, the NGM's own numerics as it ran from 1985 to late 1990: the
  two-step Lax-Wendroff scheme on the Eliassen staggered grid, time steps of 300, 150 and
  75 s on grids A, B and C, the NGM's way of joining the grids and of closing the
  equator, and its smoothing of the nested grids every half hour
* with `--numerics original`, also the NGM's own physics as it ran in 1988: NASA's
  radiation codes, the surface and the mixed layer above it, convection driven by gathering
  moisture (Kuo's scheme), grid-scale rain, and the hourly correction of the mean temperature

## What is different

* Numerics and physics, unless you ask for the original. By default the model uses
  fourth-order centred differences on an unstaggered grid with three-stage Runge-Kutta
  time stepping and a fourth-order filter, and a physics package of this project's own.
  That package has a simple radiation scheme, fitted to ERA5's: sunlight by sun angle, vapour, cloud and the
  brightness of the ground, and a loss of heat that depends on the temperature of the ground and the air, on vapour and
  on cloud. It also takes out, as it goes, what it has learned to get wrong every time. It makes rain and snow in ways that
  the NGM did not know, has a ground with snow, soil and plants, and slows the wind down by mountains that
  the grid is too coarse to show and by a map of forests and fields (see "Upgrades to the modern mode"). The NGM's own numerics and
  physics are the other choice. The next section describes both, says what in the original
  mode follows the NGM's documents and what is still this project's own, and compares
  them.
* Starting data. The NGM started from the Regional Analysis and Forecast System. This
  code starts from ERA5, a modern reanalysis, or from today's GFS analysis, so it begins
  from a better picture of the atmosphere than the operational model had. The original mode has
  no initialization (balancing) step. The modern mode has a digital filter over its first hours
  (see "A quieter start"). The NGM's own analysis was a regional optimum interpolation of
  the observations. This code can do that for the pressure at airports, if you ask for it (see
  "Pressure from the airports").
* The modern mode's grids are twice as fine as those of 1985, with points 45 km apart over
  North America and far out over the oceans on both sides of it, and it has 25 layers where the NGM had
  16. Its outermost grid goes on to 18°S, where the NGM's ended at the equator (see "Upgrades to the modern mode").
* Grid sizes and positions are approximate, because I could not find the exact
  operational grid corners. The nested grids sit 726 km east of a placement centred on
  105W, so that East Coast storms stay inside the fine grid.
* Terrain. I have not found the NGM's own. A Weather Service note of 1994 says that it was
  "representative of the mean ground height surrounding each grid point, but is very
  smoothed". The original mode takes the terrain of the starting analysis (1.5 degree for
  ERA5, 1 degree for GFS), which is coarse for a 91 km grid, and smooths it. The modern mode
  has its own, with higher mountains (see "Upgrades to the modern mode").
* The type of precipitation comes from a rule that NMC wrote in 1993 and 1994 for a later
  model. In the modern mode the model's own snow has a say too (see "Precipitation type").

## The two modes

The modes differ in their numerics, which is how the equations are stepped forward on the
grid, and in their physics: radiation, the exchange with the ground, mixing, convection
and rain. The modern mode also has finer grids, more layers and higher mountains. The starting
data are the same. The website calls the modern mode "Updated NGM" and the original mode "Original NGM".

**Modern** (`--numerics modern`, the default, and what the live forecasts use): all
variables at the same points, fourth-order centred differences, three-stage Runge-Kutta
time stepping with steps of 200 s on the grids of 182 and 91 km and of 100 s on the one of 45 km, and a
fourth-order filter at every step. The physics is this project's own. This is the mode that gets improved,
and "Upgrades to the modern mode" keeps account of it.

**Original** (`--numerics original`): the NGM's own scheme, written from the
finite-difference equations in Phillips (1979) and set up the way Hoke et al. (1989)
describe the operational model of 1988. Winds and mass variables sit at different points
(the Eliassen staggered grid), each step is a two-step Lax-Wendroff "double step" with
300, 150 and 75 s steps, and a smoothing pass on the nested grids every half hour takes
the place of diffusion. The original mode also has the NGM's own sixteen layers and its
own way of joining the grids, which puts its nests a little to one side of the modern
mode's, as described below. The physics is the package the NGM was given in July 1986, as
the same paper describes it, with the corrections made up to 1988.

### The original numerics, from the two documents

The first version of this mode was written from the opening chapters of the 1979 report
alone, with eleven details filled in by judgment. The whole report and the 1989 paper
have since been read, and those details now follow the documents. Appendix and equation
numbers are the report's.

* **The staggered grid and the forecast variables** (chapter II). Surface pressure,
  potential temperature and moisture share one set of points, the two wind components
  sit at the midpoints of the sides between them, and the half-step values sit at the
  box centres and at the opposite wind points. The model forecasts surface pressure and
  the products of surface pressure with temperature, moisture and the two winds.
* **The half step** (appendices B to E). Plain four-point averages, plus half a time step
  of advection differenced across the box (table E.1), with vertical differences taken
  between layer centres, the pressure force in its simple form, and the Coriolis term
  worked out at the pressure points from the values at the start of the step.
* **The full step** (appendices B, C, D and F). Flux form, with the mass fluxes, the
  pressure force and the wind in the Coriolis term taken from the half-step values. The
  momentum fluxes are the averages of products the report specifies, and the pressure
  force is in the form that conserves momentum, (B.9) to (B.14).
* **The hydrostatic relation** (appendix A). Layer-mean pressure function, and Arakawa's
  rule for the lowest layer, which makes the pressure force exert no net push on a
  mountain. The code satisfies that condition to rounding error. Virtual temperature is
  used, as the 1989 paper says the operational model did. The original mode no longer
  uses a reference atmosphere.
* **The map factor** is worked out at the pressure points and averaged elsewhere
  (appendix B).
* **Smoothing** (chapter V, and section 4b of the paper). The operator of (5.1) to (5.8)
  on wind, potential temperature and moisture along the sigma surfaces, with its special
  treatment of the two points at each end of a row. Not on surface pressure, and not on
  the hemispheric grid. Every half hour, as in 1988; `--smooth 3` gives the three hours
  of 1979. Six half-hourly passes take 82% off a wave four grid lengths long and 12% off
  one eight grid lengths long.
* **Joining the grids** (appendix H). Each coarse point lies at the centre of a square of
  four fine points, where the modern mode puts every second fine point on a coarse one.
  That moves grid B by 91 km and grid C by 136 km in each grid direction. Values pass
  both ways by bilinear interpolation of the forecast variables. A nest takes its three outermost rows of pressure points and four outermost
  rows of wind points from the coarse grid and steps twice from them, with no
  interpolation in time. The coarse grid takes one ring of pressure points and two of
  wind points back from the nest. The order is the report's figure 1.3 and the paper's
  description: C, C, B, exchange, C, C, B, exchange, A, exchange, equator, twelve times
  an hour.
* **The equator** (appendix I). The forecast points of each kind are the corners of the
  grid squares that just cover the northern hemisphere. Every point beyond them takes
  its value from its mirror point at the same longitude, by bilinear interpolation, with
  the wind rule (I.1) and (I.2). There is no extra smoothing near the equator.
* **Layers and time steps** (figure 2 and section 4b of the paper). The operational
  sixteen layers, from 35 hPa thick at the ground to 75 hPa near 450 hPa and 54 hPa at
  the top, and steps of 300, 150 and 75 s.
* **Starting winds** are worked out at the wind points, with the surface pressure there
  the mean of the two pressure points beside it (chapter VI). This is the one detail of
  the first version that was already right.
* **Friction** (appendix G). Surface drag and the vertical mixing of momentum are worked
  out at the wind points from the values at the start of the step. Half of their effect
  goes into the half step and all of it into the full step.

Two checks against the report's own numbers, both run by `python3 tools/lw_table82.py`:
the scheme reproduces all eighteen entries of table 8.2 (the speed of advected waves and
of gravity waves, by wavelength) to three decimals, and it goes unstable where the report
says it should, at a gravity-wave Courant number of 0.71.

### The original physics, and where each part comes from

Hoke et al. (1989) describe the physics in words, in section 4d, and name the reports that
hold the equations. I read those reports as well. They are listed under "Sources and
credits".

* **Radiation.** The codes of NASA's Goddard Space Flight Center, rewritten in C from the
  Fortran printed in their reports: Harshvardhan and Corsetti (1984) for longwave
  radiation and Davies (1982) for sunlight, with water vapour, carbon dioxide, ozone and
  cloud. Cloud follows from humidity alone: none below 80%, overcast at 100%.
* **The ground.** Heat, moisture and momentum are exchanged through a drag coefficient that
  grows with the wind, with the roughness (3.3) and, over land, as the air becomes less
  stable. Over land the ground temperature is forecast from sunlight, longwave radiation,
  heat, evaporation and the exchange with the soil below. The sea keeps its temperature,
  and frozen sea does not evaporate.
* **The mixed layer** (Phillips 1986). Heat and moisture from below and stirring by the
  wind mix the air upward from the ground, layer by layer, as far as their energy reaches.
* **Convection** (chapter IV of the 1979 report, with the changes the paper describes). It
  rains where enough moisture gathers in the lowest six layers and air from one of the
  lowest four would rise by itself. Of the moisture that gathers, 80% falls as rain and
  20% moistens the layers of the cloud. The rain evaporates in the layers below until they
  reach 48% humidity.
* **Grid-scale rain** (Phillips 1981, Hoke 1982). It starts at 95% humidity and evaporates
  in the layers below until they reach 95%.
* **Dry adjustment** (3.10) and the **mixing of momentum** at all heights, stronger where
  the air is less stable or the wind shear larger (3.5, 3.6).
* **The hourly correction of the mean temperature.** The physics of July 1986 made the NGM
  cool by about 1.5 °C in 48 hours at almost all levels, and NMC could not find the
  reason. From 21 October 1987 it worked out the mean potential temperature of each layer
  over the hemisphere once an hour, and moved every point by the difference from the mean
  at the start. The original mode does the same. `--hold-mean 0` turns it off.

`make check` compares the parts with the numbers printed in those reports:

| part | result |
|------|------|
| longwave cooling in three of NASA's test atmospheres | 0.1 °C a day off on average, 0.3 °C a day in the worst layer |
| longwave radiation leaving at the top, arriving at the ground | within 1 W/m² of 204 to 301; within 2.2 W/m² of 161 to 392 |
| sunlight absorbed by the air | within 0.5 W/m² of 82 to 249, clear and cloudy |
| sunlight absorbed by the ground | within 3.2 W/m² of 190 and 769 in clear air; 13 W/m² more than 449 under cloud |
| hours until the mixed layer reaches its second, third and fourth layer, in the four examples of Phillips (1986) | within 2% in ten of twelve, 7% late in the other two |
| water and energy in convection, rain, dry adjustment and the mixed layer | kept to rounding error |

### What is still mine and not the NGM's

The documents settle the numerics and most of the physics. These things remain my own
choices or this project's own parts, and the original mode should be read with them in
mind:

1. **Numbers in the physics that the reports leave open.** The source marks each of them
   with "own:".
   * *How much moisture starts convection.* The paper says "sufficient". The 1979 report
     has 5 × 10⁻⁶ cb/s in the lowest four layers, as much as 44 mm of rain a day. With
     that the tropics stayed quiet until single grid points broke out in storms that left
     420 to 560 mm in 48 hours. The model uses a tenth of it, 5 × 10⁻⁷ cb/s, which is what
     the documentation of NMC's global model of 1992 amounts to. That model had taken over
     the NGM's convection in August 1987. Over North America the choice hardly matters:
     sea-level pressure errors in the two storms change by about 0.2 hPa at most.
   * *Roughness of the land.* The NGM had a map by Cressman (1960). The report gives only
     its two ends, 1.296 × 10⁻³ over the sea and 8.5 × 10⁻³ over the central Rockies and
     Tibet. Here land starts at 2.0 × 10⁻³ at sea level and reaches the upper end at
     2,500 m. The dependence on stability is that of Louis (1979).
   * *Moisture of the ground.* The NGM had a map of climatological values from 0 to 1. Here
     it is 0.35 over land, 0.8 over snow and 1 over open water.
   * *Warmth of the ground.* The ground holds 2 × 10⁵ J/m² per degree and exchanges heat
     with a deep layer that keeps the first temperature of the forecast. Snow and ice
     warm no further than 0 °C.
   * *Cloud.* Cover grows with the square of the humidity between 80% and 100%. Clouds in
     different layers overlap at random for longwave radiation. For sunlight the cloudy
     part of a grid square is as large as its cloudiest layer, with the cloud thicknesses
     of Davies (1982).
   * *How often.* Radiation is worked out once an hour and convection at every step. The NGM
     did both at every step, and from December 1987 every 15 minutes on grid C. Radiation
     every 15 minutes (`--radiation 15`) changes the scores by no more than 0.02 hPa and
     0.2 m and takes 1.4 times as long.
   * *Mixing.* The limit of 50 m²/s in the mixing of momentum is the 1979 one, for thicker
     layers. The mixed layer takes in the next layer up unless that would stay 0.1 °C
     lighter, the value that reproduces the table in Phillips (1986).
   * *Lifting.* Air is lifted dry until it condenses, and may pass a layer that holds it
     back on the way to where it rises by itself.
   * *Order.* Radiation, ground, mixed layer, dry adjustment, convection, grid-scale rain,
     all after the step. Momentum is mixed inside the step, implicitly where the report
     has it explicit.
   * *Two repairs to NASA's printed code for sunlight.* It counts the light absorbed by
     ozone twice, and it forgets what the air above a cloud has already taken from the
     light the cloud reflects. NASA's own tables of 1986 agree with the repaired version.
2. **When the smoothing is done, and how far it reaches.** The report gives the operator
   and says it covers "the range of meaningful values", without saying when in the cycle
   it runs. Here it runs at the end of a cycle, straight after the exchange between
   grids, over whole rows of a nest, including the rows taken from the parent. I first
   limited it to the points a nest forecasts for itself, and the outermost of those went
   unstable after five days of the wave test, so that reading is unlikely to be the
   NGM's.
3. **Under a nest.** The NGM did not compute or store coarse values under a finer grid.
   Here those points are filled from the nest, with the same averaging as the ring, so
   that charts of the coarse grids are complete. The forecast outside does not use them,
   apart from the smoothing of grid B next to grid C.
4. **Terrain where grids meet.** A nest's terrain follows the parent's over its outer
   eight rows and is blended into its own over the next four. The paper says only that
   grid C used finer terrain than grids A and B. Here all three take it from the starting
   analysis.
5. **Starting data are not prepared the NGM's way.** No normal-mode initialisation
   (section 3 of the paper) and no special start over the Himalayas (chapter VII). The
   input is eased towards symmetry between the equator and 20N as in (6.1) to (6.6), but
   the rebalancing of the tropical winds and heights that followed it, (6.7) to (6.13),
   is not done.
6. **Negative moisture** is set to zero. The documents do not say what the NGM did.
7. **This is the second-order model of 1985 to 1990.** The fourth-order differencing of
   late 1990 is not in either document.
8. **Charts** are worked out from the model's variables by this project's own
   post-processing, the same for both modes.

Two weaknesses of the faithful numerics, measured:

* **Air mass with nests.** Exchanging values by interpolation does not conserve mass. In
  the ten-day wave test the hemisphere gains 1.0 hPa of mean surface pressure, and
  pressure near the pole on the nests rises by 2 hPa in five days. Grid A run by itself
  conserves mass to 0.01 hPa in ten days. In the 48-hour forecasts the hemisphere loses
  about 0.1 hPa or less. (The modern mode lost 0.4 and 0.3 hPa, and is now held to the mean of its start.)
* **Grid A is not smoothed at all**, as in the NGM. Forty-eight-hour forecasts are clean.
  With this project's own physics a grid-scale tropical vortex of 947 hPa formed on grid A
  by day 5 of the ten-day run. With the NGM's physics none does: the deepest low south of
  32N in the ten days is 994 hPa. `--smooth-outer 1` smooths grid A like the nests, which
  is far too much for long runs (see the wave test below).

### What the comparison shows

Both modes were run on two winter storms, on a summer case and on the standard idealised
wave. The tables are in the next section. In short:

* **The original mode is behind the modern one, more so in the winter storms than in July.**
  Its sea-level pressure errors are 0.7 to 4.0 hPa larger in the storms, and up to 0.8 hPa in
  July. Its 500 mb height errors are 1 to 16 m larger. The two were even in July until
  the modern mode got its new rain and snow.
* **Over December 2026 the modern mode was well ahead of the original, and the GFS far ahead
  of both.** Both modes were run from the same 50 GFS analyses, 00 UTC 1 December to 12 UTC
  25 December. Average errors over the same area, modern / original / the GFS's own forecasts,
  with "no change" in brackets:

  | lead | sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C |
  |------|------|------|------|
  | 12 h | 1.93 / 2.44 / 0.45 (5.9) | 14 / 20 / 3 (59) | 1.28 / 1.55 / 0.35 (3.2) |
  | 24 h | 2.42 / 3.05 / 0.88 (9.3) | 17 / 24 / 6 (93) | 1.52 / 1.96 / 0.60 (4.6) |
  | 36 h | 3.12 / 4.14 / 1.25 (10.8) | 23 / 33 / 10 (109) | 1.85 / 2.36 / 0.81 (5.6) |
  | 48 h | 3.73 / 4.81 / 1.62 (11.5) | 30 / 43 / 14 (119) | 2.09 / 2.71 / 1.02 (6.0) |

  Averaged over the four lead times, the original mode's errors are 29% larger in pressure,
  42% in 500 mb height and 27% in 850 mb temperature, and the modern mode had the smaller
  pressure error in all 50 forecasts. On the coarser grids it had been ahead by 7%, and in three
  forecasts of four. The GFS had the smallest error of the three every time. On average it is
  about two fifths of the modern mode's, and at 48 h it is still smaller than either mode's at
  12 h. The plot on the site carries this on. It shows what the model said at the time, so until
  the end of December the modern mode's errors there are larger than here, where it has its new
  mountains and finer grids throughout. The later changes are not in this table. Over 12 of these
  starts the new rain and snow made its errors smaller by another 2% in pressure, 3% in 500 mb
  height and 6% in 850 mb temperature, and the 24 layers with the closer start by 3% in pressure
  and 9% in 500 mb height, but not in 850 mb temperature.
  The quieter start takes off 3% in both, most of it in the first 24 hours. The mended steady errors
  and the larger 45 km grid take off another 21% in pressure, 18% in 500 mb height and 14% in 850 mb
  temperature. The ground with snow and soil takes off 4, 2 and 6%, and 36% of the error in the temperature
  at the airports. The outermost grid without a wall, the new radiation and what the model has learned
  take off another 7, 8 and 1%. The heavier showers over land, which came last, change these errors by 1% at most.
* **The NGM's physics does worse than the modern one in the winter storms**, and a little worse in July.
  Sea-level pressure error averaged over the four lead times, hPa:

  | numerics | physics | March 1993 | January 1996 | July 1993 |
  |------|------|------|------|------|
  | modern | modern | 2.7 | 1.8 | 1.6 |
  | modern | the NGM's | 3.7 | 3.6 | 1.7 |
  | original | modern | 3.0 | 3.5 | 2.0 |
  | original | the NGM's | 4.0 | 4.5 | 2.1 |

  The second and third rows are from before the outermost grid went beyond the equator and the
  modern radiation was fitted anew.

* **It makes weaker storms and lighter rain.** With the original numerics and this
  project's physics the 1996 storm reaches 981 hPa at 48 h. With the NGM's physics it
  reaches 987, against 990 analysed. The heaviest rain drops from 111 to 87 mm in 1993 and
  from 70 to 60 mm around the 1996 storm.
* **It does not cure the 1993 storm**, which still comes out 4 and 10 hPa too deep at 36 and
  48 h. The modern mode makes both storms 2 to 12 hPa too deep. So numerical damping is not
  what makes mature storms too deep, and physics is only part of it. The terrain and the grids
  are not the reason either: the modern mode's new mountains changed the centres of the two
  storms by about 1 hPa at most, and its finer grids only that of 1993 at 48 h by more, by 5 hPa
  towards the analysis. Its new rain and snow changed them by 4 hPa at most, in either direction,
  with its 24 layers that of 1993 is 3 to 4 hPa deeper still, the mended steady errors and the larger
  grid brought it back by 2 hPa at 36 h and by 4 hPa at 48 h, and with its new ground it was 2 to 3 hPa
  deeper again. Without the wall at the equator, and with what the model has learned, that of 1993 is
  another 1 to 2 hPa deeper, and that of 1996 is 2 hPa less deep at 36 h.
  The rest lies in something the modes share, such as the starting data or the coarse analysis
  the storms are measured against.
* **The NGM's cold bias shows up, more weakly than NMC reported it.** Without the hourly
  correction the lowest six layers cool by 0.2 to 1.6 °C in 48 hours, averaged over the
  hemisphere, and the layers above them by 0.9 °C at most. With it the 500 mb height error
  at 36 h drops from 39 to 27 m in the 1996 case and from 24 to 16 m in July, and changes by
  3 m or less in 1993. The correction also takes away 5 to 11% of the hemisphere's rain.
  NMC expected the area of rain to shrink by 5 to 10%.
* **The two modes damp short waves about equally on a 91 km grid.** Per three hours, the modern
  filter takes 73% off a wave four grid lengths long and 11% off one eight grid lengths long,
  and more where the wind changes quickly from point to point; the half-hourly smoothing of 1988
  takes 82% and 12%. On its 45 km grid the modern mode takes 20% and 1% off these two waves. The
  three-hourly smoothing of 1979 took 25% and 2% (`tools/lw_table82.py` prints the full
  table). With the 1979 schedule the 1993 forecast scores the same to within 0.1 hPa and
  1 m.
* **On a coarse hemispheric grid, the amount of smoothing decides how fast a wave
  grows.** In the dry baroclinic wave test (`--ideal wave`), lowest surface pressure on
  grid A, hPa. The first row is from before the outermost grid went beyond the equator
  (`--layout 5` now):

  | run | day 8 | day 9 | day 10 |
  |------|------|------|------|
  | modern | 975.8 | 949.7 | 934.2 |
  | original | 980.9 | 959.5 | 944.6 |
  | original, grid A smoothed too (`--smooth-outer 1`) | 999.2 | 998.8 | 997.8 |
  | original, grid A alone (`--layout 0`) | 986.8 | 971.3 | 947.6 |
  | modern, on the grids of 1985 (`--layout 2`) | 988.1 | 983.6 | 971.1 |
  | modern, grid A of 1985 alone (`--layout 0`) | 989.5 | 980.4 | 967.9 |
  | the same, filter a quarter as strong (`--k4 0.001`) | 981.1 | 967.1 | 947.9 |

  The published solutions on fine grids deepen fast (Jablonowski and Williamson, 2006, draw
  their day-9 chart on a scale that starts at 940 hPa, and note that coarse grids miss the
  strength of the lows). The modern mode comes closest to them now that its hemisphere is twice
  as fine. On the grids of 1985 its filter holds the wave back, and the original mode, whose grid
  A has no smoothing, does better. Smoothing grid A every half hour all but stops the wave, a
  likely reason the NGM kept its smoothing to the nests.

On the grids of 1985 the original mode takes about four times as long as the modern one: its
time steps are shorter, its radiation codes take their time, and only the modern one has been
written anew for speed. Left without its smoothing (`--smooth 0`) it stays stable in the
48-hour storm forecasts and in the ten-day wave test, and the 1993 case scores the same, but
the nests grow rough: two-grid-length ripples in sea-level pressure on grid C are ten times as
large at 48 h in the 1993 case (0.35 against 0.03 hPa).

## Precipitation type

What falls in the original physics is an amount of water. At every step, wherever something
falls, `src/ngm_ptype.c` works out what it falls as from the temperature and humidity of the air
above the ground, and adds it to the total of that type. It only watches: the forecast does not
depend on it. The modern physics makes snow and melts it, and knows what arrives. There the rule
decides in the same way, with one addition that comes after it.

The rule is the one that NMC wrote for its mesoscale Eta model in 1993 and revised in 1994,
with its numbers unchanged. I found nothing that says it was ever applied to the NGM. It
follows the precipitation on its way down:

1. Where no moist layer is colder than -4 °C, no ice forms. What falls is liquid: freezing
   rain if the lowest layer is at 0 °C or below, rain if it is not.
2. Everywhere else it starts as snow, and it is still snow at the ground unless enough warm
   air below melts it: 3,000 degree metres of wet-bulb temperature above -4 °C.
3. What has melted freezes again, to sleet, where the cold air near the ground is deep
   enough: 3,000 degree metres below 0 °C.
4. Otherwise it arrives as water: freezing rain if the lowest layer is below 0 °C, rain if it
   is not.

**In the modern mode** what arrives as snow in the model itself has started as snow, whatever
step 1 says, and it has not melted, so it is never called rain or freezing rain. Only the call of
sleet goes for it too. I tried five ways of sharing the decision between the rule and the model,
from the rule alone to the model alone, on the 15 storms described below. This one came closest
to the depths of new snow that were measured, and to the GFS's snow in the storm of December
2026. The model alone is right about the type a little more often, but it finds only 29% of the
sleet and freezing rain, because water does not freeze again in it on its way down.

**Why this rule.** I tried five published methods, in my own versions of them, on the ERA5
analyses of 15 winter storms from 1993 to 2021 as grid C and its layers hold them. They
were checked against 6,977 reports of precipitation from weather stations in the United
States and Canada. Most precipitation is plainly rain or plainly snow, and every method gets
nine in ten reports right. They differ in the narrow band between the two. Sleet or freezing
rain was in 469 of the reports:

| method | type right | sleet or freezing rain: reports it found | sleet or freezing rain: calls that were right |
|------|------|------|------|
| **NMC, 1993-94** | 92.3% | 53% | 57% |
| NCEP's later revision of it | 92.3% | 32% | 56% |
| Ramer, 1993 | 91.5% | 37% | 45% |
| Bourgouin, 2000 | 92.5% | 26% | 65% |
| Birk and others, 2021 | 90.4% | 25% | 34% |
| no method, only the 0 °C lines of the lowest layer and at 850 mb | 93.0% | 34% | 62% |

This says which rule suits this model, not which is the best. The others were made for
soundings and finer models. They probably do worse here because a 1.5 degree analysis on 16
layers smooths out the shallow warm layers they look for. NMC's rule asks for less warmth.
In 172 of its 434 calls of sleet or freezing rain the wet-bulb temperature was nowhere above
0 °C, and 82 of those calls were right.

**In the forecasts.** I also checked the map itself, over 48-hour forecasts of the same
storms: every three hours, wherever the model had at least 0.25 mm and a station reported
what fell.

| | modern | original |
|------|------|------|
| type right, first 12 hours | 92% | 88% |
| type right, last 12 hours | 87% | 81% |
| sleet or freezing rain: reports it found | 50% | 53% |
| sleet or freezing rain: calls that were right | 54% | 40% |

The rule leans towards ice, and the same comparison on the air of these forecasts, every six
hours, shows what that costs. (It was made before the modern mode got its higher mountains, finer
grids and new rain and snow.) In the modern mode it finds 48% of the sleet and freezing rain,
where the other methods find 29 to 36%, and it is right overall for 86% of the reports, where
they are for 86 to 88%. In the original mode it finds 58%, against 41 to 47%, and is right for
82%, against 85 to 86%, because it calls sleet where snow fell. The map is there for the rarer
types, so I took that trade. Both modes have the same rule so that they can be compared.

## How well it does

Tested on two real storms, on a summer case and on the standard idealised test, in both
modes. Errors are root-mean-square against ERA5 over the 1985 grid C, on a 91 km grid, given as
modern / original. "No change" is the error of assuming the starting weather stays put.
The original mode is scored on its own grid C, which is shifted by 136 km in each grid
direction from the area the modern mode is scored on. There the no-change errors are up to
0.2 hPa and 4 m smaller than the ones shown. The storm centres are those on each mode's finest
grid, and ERA5's is the one on the modern mode's 45 km grid.

Storm of the Century, from 12 UTC 12 March 1993:

| lead | sea-level pressure error, hPa (no change) | 500 mb height error, m (no change) | storm centre, modern | storm centre, original | storm centre, ERA5 1.5 degree |
|------|------|------|------|------|------|
| 12 h | 1.2 / 2.1 (5.5) | 5 / 11 (40) | 995.0 hPa, 28.2N 90.6W | 993.6 hPa, 27.8N 90.7W | 993.6 hPa, 27.8N 89.2W |
| 24 h | 2.3 / 3.9 (11.6) | 11 / 27 (90) | 977.7 hPa, 31.9N 83.2W | 983.2 hPa, 33.7N 81.9W | 975.9 hPa, 32.9N 82.8W |
| 36 h | 2.7 / 4.6 (16.1) | 16 / 25 (127) | 952.8 hPa, 38.4N 77.2W | 962.0 hPa, 37.8N 76.6W | 965.1 hPa, 39.0N 75.8W |
| 48 h | 4.6 / 5.3 (17.2) | 30 / 31 (152) | 954.9 hPa, 42.4N 73.1W | 958.4 hPa, 42.0N 71.2W | 966.8 hPa, 43.4N 70.5W |

Blizzard of 1996, from 12 UTC 6 January 1996:

| lead | sea-level pressure error, hPa (no change) | 500 mb height error, m (no change) | storm centre, modern | storm centre, original | storm centre, ERA5 1.5 degree |
|------|------|------|------|------|------|
| 12 h | 1.1 / 2.4 (5.1) | 5 / 13 (57) | 1011.1 hPa, 31.3N 86.8W | 1013.1 hPa, 32.3N 86.8W | 1011.6 hPa, 29.8N 87.8W |
| 24 h | 1.7 / 4.0 (9.9) | 9 / 16 (96) | 1003.5 hPa, 33.9N 78.6W | 1004.9 hPa, 35.2N 82.0W | 1004.3 hPa, 32.6N 82.0W |
| 36 h | 1.8 / 5.8 (13.4) | 13 / 27 (120) | 991.1 hPa, 37.7N 75.6W | 992.4 hPa, 36.5N 75.5W | 992.9 hPa, 36.9N 74.7W |
| 48 h | 2.6 / 5.8 (15.8) | 20 / 32 (125) | 984.2 hPa, 39.1N 74.1W | 987.2 hPa, 38.3N 74.2W | 989.2 hPa, 39.0N 73.1W |

A summer case, from 12 UTC 10 July 1993, during the Midwest floods. There is no single
storm to follow:

| lead | sea-level pressure error, hPa (no change) | 500 mb height error, m (no change) |
|------|------|------|
| 12 h | 1.9 / 1.9 (2.5) | 8 / 11 (23) |
| 24 h | 1.2 / 2.0 (3.2) | 8 / 14 (35) |
| 36 h | 1.8 / 2.3 (4.1) | 10 / 16 (40) |
| 48 h | 1.5 / 2.1 (3.8) | 14 / 18 (49) |

Forecasts from GFS analyses are scored the same way against later GFS analyses. In a
rehearsal of the live system, seven forecasts started between 12 UTC 30 November and
12 UTC 3 December 2026 averaged a sea-level pressure error of 2.4 hPa at 12 h (no
change: 5.1) and, for the four that had reached it, 3.6 hPa at 48 h (no change: 9.3).
Those were quiet early-winter days, not storms. The running average of the live
forecasts is on the site under "Live track record".

The Jablonowski-Williamson baroclinic wave test develops in both modes (`--ideal wave`),
more slowly than in the published fine-grid solutions (see the table in the section
above). With the modern numerics an unperturbed jet stays within 1.3 hPa of its start for six
days. Such a jet is unstable, so after that small errors begin to grow in it. Ten-day runs with
all physics stay stable in both modes (in the modern one that was tried with `--layout 5`, whose
outermost grid ends at the equator), an atmosphere at rest over a 3000 m mountain stays at
rest in both (surface winds under 0.2 m/s after 48 h),
and the WebAssembly build agrees with the native one in both, with storm centres within
0.1 hPa after 48 hours. In the original mode, builds with different compiler options differ by
up to 0.1 hPa at single points after six hours, because its convection is either on or off.

## Upgrades to the modern mode

The original mode stays as close to the NGM as its documents allow. The modern mode is the one
that is meant to get better, one change at a time, each measured against the version before it.

### Higher mountains, end of December 2026

The forecast from 12 UTC 27 December 2026 had hardly any snow in West Virginia, where the GFS
expected about a foot of it in the mountains. One reason was the ground. Until then both modes
took their terrain from the starting analysis, on a grid of 1 or 1.5 degrees, and smoothed it.
The highest grid point in West Virginia stood at 559 m.

**The new terrain.** On grids B and C each point now has the mean height of the land in the
grid box around it, worked out from the GFS's quarter-degree heights. A filter takes out the
waves too short for the grid, and leaves one of four grid lengths 75% of its height, where the
old smoothing left 25%. `tools/make_terrain.py` makes the table, `src/ngm_terrain.c`.

| height of the ground, m | before (GFS start) | now | GFS, 0.25 degree |
|------|------|------|------|
| highest point in West Virginia | 559 | 725 | 1,059 |
| highest point in Colorado | 2,789 | 2,987 | 3,600 |
| highest point in the Sierra Nevada | 1,669 | 2,178 | 3,245 |
| Sacramento, in a valley | 521 | 281 | 6 |

A 91 km grid cannot show much more: West Virginia's highest mountain is 1,482 m high. There are
two exceptions. Grid A keeps its old terrain, because raising it made the 500 mb heights worse.
And south of 32N neighbouring points may differ by 400 m at most, because Mexico's western
escarpment otherwise got up to 127 mm of rain in the July case above, against 71 mm now.

**A flaw it brought to light.** The filter that keeps the modern numerics smooth works along
the model's layers, and these rise and fall with the ground. On a slope it mixed the moist air
of the valley with the drier air above the mountain, at every step, and so carried moisture up
to the summits. Over the low old mountains that did little harm. Over the new ones, in an
atmosphere at rest, the moisture at the summits grew by 8% in six hours, and in the forecast of
27 December the mountains of West Virginia got twice as much rain and snow as without it. The
filter now allows for the change of pressure along a layer, and the 8% are gone. Temperature
already had a correction of its own, and the wind did not gain from one.

**What it brings.** Errors before / now, averaged over the 15 winter storms of the section on
precipitation types (against ERA5) and over the 52 starts of December 2026 (against the GFS
analyses):

| lead | storms: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C | December: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C |
|------|------|------|------|------|------|------|
| 12 h | 2.49 / 2.36 | 16.7 / 16.7 | 1.51 / 1.42 | 2.53 / 2.45 | 18.3 / 18.4 | 1.46 / 1.38 |
| 24 h | 3.21 / 3.03 | 21.2 / 21.1 | 2.01 / 1.88 | 2.86 / 2.75 | 21.3 / 21.1 | 1.77 / 1.68 |
| 36 h | 4.43 / 4.29 | 29.9 / 29.8 | 2.55 / 2.41 | 4.00 / 3.90 | 31.4 / 31.2 | 2.19 / 2.10 |
| 48 h | 5.01 / 4.85 | 37.0 / 36.8 | 2.85 / 2.73 | 4.53 / 4.42 | 39.2 / 39.2 | 2.54 / 2.46 |

* It is a small gain, but a steady one. Averaged over the four lead times, 46 of the 49
  December forecasts that could be scored in full have a smaller pressure error than before.
  The errors in 500 mb height stay the same to within about 1% over North America, and over
  the whole hemisphere they grow by up to 1%.
* The gain is over high ground. Above 500 m the pressure errors in the storms are 5 to 8%
  smaller and those of 850 mb temperature 8 to 10%. Below 300 m the pressure errors are 1 to
  2% smaller, and the others the same to within 1%. Part of the gain is in values worked out
  for a level below the ground, such as sea-level pressure in the Rockies. None of it comes
  from the analyses, which are held on the new terrain too: the old forecasts do no better
  against those.
* Near the ground, the error of the air temperature at stations within 80 km of the crest of
  the Appalachians falls from 3.4 to 3.3 °C in the first 24 hours of the storms and from 3.8
  to 3.6 °C in the second. Elsewhere it stays the same.
* The storms of 1993 and 1996 keep their tracks to within a grid length, and their depths to
  within about 1 hPa.
* Precipitation is about as good as it was. Set against ERA5's, the correlation of the 48-hour
  totals in the storms stays at 0.86 between 25 and 55N. It rises from 0.82 to 0.84 west of
  104W and falls from 0.80 to 0.79 in the Appalachians. The type is right as often as before.
* The snow of 27 and 28 December in West Virginia goes from 0.3 to 2.7 mm of water at the
  snowiest point, which is about an inch of snow. The GFS had up to 42 mm there. The rest is
  not the ground but the storm. On the morning of the 28th the model has it 8 hPa weaker than
  the GFS and 100 miles farther out at sea.

`--terrain smooth` gives the modern mode its old mountains back, and `--terrain mean` gives the
new ones to the original mode, whose own stay as they are: the NGM's were smooth too.

### Finer grids, end of December 2026

After the mountains came the resolution. All grids of the modern mode are now twice as fine as
the NGM's of 1985, on which both modes had run until then:

| | before | now |
|------|------|------|
| the hemisphere | 363 km, 73 x 73 points | 182 km, 145 x 145 points |
| in between | 182 km, 57 x 63 points | 91 km, 149 x 115 points |
| North America | 91 km, 85 x 83 points | 45 km, 149 x 145 points |
| time steps | 480, 240 and 120 s | 400, 200 and 100 s |

The grid in between is the large inner one that the NGM was given in 1991. The one inside it
covers the 1985 grid C but for its edges, and has a table of mountains of its own, made like
the coarser one. (It has grown since, see "A larger 45 km grid".) The original mode stays on the grids
of 1985.

**What made room for them.** Grids twice as fine have four times the points and need half the
time step. Three changes pay for most of that:

* The modern numerics and physics were written anew (`src/ngm_rk.c`, `src/ngm_phys.c`) so that
  the processor works on many points at a time, in the browser too. They do the same sums about
  three times as fast.
* A step has three stages where it had four. In each, pressure, temperature and moisture go
  first, and the wind follows from their new values. That keeps gravity waves stable with longer
  steps than before (Lilly and others, 2023; the weights are my own). After 12 hours of the 1993
  storm the two schemes are 0.03 hPa apart.
* The physics of the 45 km grid is worked out at every second step.

A 48-hour forecast takes 77 s on one core, where it took 53 s on the coarser grids, and
124 s in a browser, where it took 85 s.

**Two flaws it brought to light.**

* *The start.* The analyses end at 50 mb. In the thin layers above that, the model gave the air
  a temperature that did not go with its wind, and pressure waves of up to 5 hPa ran around the
  hemisphere. They were there on the old grids too. The air up there now starts in balance with
  its wind. The original mode still starts the old way, because the change would alter all its
  forecasts.
* *Ripples in strong jets.* A filter of constant strength could not hold ripples two grid lengths
  long in check everywhere. On trial grids of 121 and 61 km the storm of 1993 broke down after 18
  hours, over Arabia. The filter is now stronger where the wind changes quickly from point to
  point, as in the MM5 (Grell and others, 1994). That leaves the scores as they are.

**What it brings.** Errors before / now, as in the table above, for the 15 storms (against ERA5)
and for the 50 starts of December 2026 whose forecasts could be scored in full (against the GFS
analyses). Both are taken on a 91 km grid over the 1985 grid C:

| lead | storms: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C | December: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C |
|------|------|------|------|------|------|------|
| 12 h | 2.36 / 2.03 | 16.7 / 12.6 | 1.42 / 1.33 | 2.41 / 1.93 | 18.1 / 14.1 | 1.38 / 1.28 |
| 24 h | 3.03 / 2.55 | 21.1 / 16.2 | 1.88 / 1.72 | 2.75 / 2.42 | 21.0 / 16.9 | 1.68 / 1.52 |
| 36 h | 4.29 / 3.39 | 29.8 / 22.0 | 2.41 / 2.22 | 3.90 / 3.12 | 31.2 / 22.8 | 2.10 / 1.85 |
| 48 h | 4.85 / 3.97 | 36.8 / 29.2 | 2.72 / 2.54 | 4.41 / 3.73 | 39.3 / 29.7 | 2.46 / 2.09 |

* The forecasts get better throughout. At 48 h the pressure errors of the storms are 18%
  smaller, in all 15 of them, and those of 500 mb height 21%. In December the pressure errors,
  averaged over the four lead times, are smaller in 49 of the 50 forecasts, by 17% on average,
  and those of 500 mb height are 24% smaller.
* In eight of the storms I also ran the mended start on the old grids. It accounts for about
  three quarters of the gain in pressure at 12 h, but for only a fifth of it at 48 h. The rest
  comes from the finer grids.
* A still finer hemisphere, 91 km, takes twice the time and brought nothing more in four of the
  storms.
* The highest ground in West Virginia rises from 725 to 914 m, in Colorado from 2,987 to 3,310 m
  and in the Sierra Nevada from 2,178 to 2,578 m. Sacramento, in its valley, comes down from 281
  to 53 m.
* Precipitation in the storms is closer to ERA5's. The correlation of the 48-hour totals between
  25 and 55N rises from 0.87 to 0.89, and in the Appalachians from 0.81 to 0.87, where the error
  falls from 13.3 to 11.0 mm. The type agrees with 88.2% of the station reports, 87.2% before.
* In four cases from July and August the errors are 7 to 20% smaller in pressure and up to 29%
  smaller in 500 mb height. But it rains even more than before where it already rained too much,
  on the slopes of northern Mexico (see "Known weaknesses").
* The storm of 27 and 28 December 2026 comes out better, but its snow does not come far enough
  inland yet. In the forecast from 12 UTC on the 27th the low stands 24 hours later 39 km from
  where the GFS had it, 140 km before, and is still 5 hPa weaker. The snowiest point of West
  Virginia gets 5.2 mm of water, about two inches of snow, where it got 2.7 mm. The GFS had up to
  42 mm there. Starting data twice as fine, half a degree in place of one, made it 6.6 mm, so
  the reason had to be sought elsewhere, in how the model makes rain and snow (see the next
  section). Averaged over the state it had 4.9 mm in all and 0.8 mm of that as snow, the GFS 16.8
  and 13.4 mm. Its air at 850 mb was up to 1.3 °C warmer there, and it knew no ice, so snow that
  melted on its way down did not cool the air as it should.

### Rain and snow, end of December 2026

With the new mountains and the finer grids, West Virginia still got only two inches of snow from
the storm of 27 and 28 December, where the GFS had more than a foot. What was left was how the
model makes rain and snow. It knew two ways: Kuo's scheme turned a share of the moisture that
gathered in a column into showers, and elsewhere whatever went beyond 90% humidity fell out. All
of it was water, and it was on the ground in the same instant. Four things are new, most of them
in `src/ngm_moist.c`:

* **Showers** follow the scheme of Betts, Miller and Janjic, which NMC gave to the Eta model, the
  NGM's successor. Where air from near the ground would rise by itself through a cloud 200 mb deep
  or deeper, the scheme draws the column, over about 40 minutes, towards the temperatures and
  humidities that are observed around such clouds. The water this sets free is the rain. A
  shallower cloud only mixes the air. How much moisture gathers no longer matters.
* **Ice.** Below -5 °C cloud water turns to snow, and so it does in warmer cloud that snow falls
  through. The colder it is, down to -20 °C, the drier the air in which that happens. Freezing
  gives off heat, melting takes it back: snow melts where the wet bulb is above freezing, half of
  it within 300 m at 1 °C, and cools the air there. In dry air it evaporates. Clouds now form at
  95% humidity.
* **Snow takes its time.** It falls at 1 m/s, so from 3 km up it is on its way for 50 minutes, and
  a wind of 20 m/s carries it 60 km in that time. Snow in the air is a sixth quantity that the
  model forecasts. The wind moves it from point to point and from grid to grid, and rising air
  holds it up. Rain falls five to ten times as fast and still arrives at once.
* **Dry ground.** Land was equally moist everywhere, and July afternoons were up to 5 °C too cool
  where the air above it was dry. The analyses do not say how moist it is, so its wetness now
  follows from the humidity of the air 50 to 150 mb above it at the start. Dry convection mixes
  moisture as well as heat.

**What it brings to West Virginia.** The forecast from 12 UTC 27 December 2026, 48 hours, mm of
water averaged over the state, with the snowiest point last:

| | rain and snow | snow | snowiest point |
|------|------|------|------|
| before | 5.8 | 0.9 | 5 |
| with the new showers alone (an early version of them) | 8.6 | 1.3 | 8 |
| with all of it, but for the drift | 7.2 | 5.0 | 27 |
| **with all of it** | **13.3** | **10.5** | **50** |
| the GFS | 16.6 | 13.0 | 42 |

The drift doubles the snow. Much of the gain falls after 18 hours, when the air above the state no
longer rises: the wind brings the snow from where it still does. The low itself is as before, 4 hPa
weaker than the GFS's.

**What it brings elsewhere.** This time the rain was measured against gauges as well: 600,000
readings, each morning, of the Global Historical Climatology Network in the United States and
Canada. The 15 storms and the four summer cases are the ones the changes were tried on. The other
cases, 12 from all seasons but summer and four from summer, I chose beforehand and ran only once,
with the finished version. Before / now:

| | 15 storms | 4 summer cases | 12 other cases | 4 other summer cases |
|------|------|------|------|------|
| rain at the gauges: error, mm a day | 9.2 / 8.2 | 8.8 / 8.1 | 8.8 / 8.1 | 11.7 / 9.8 |
| the same: correlation | 0.71 / 0.75 | 0.38 / 0.46 | 0.65 / 0.68 | 0.32 / 0.44 |
| the same: average, mm a day (gauges) | 6.5 / 6.2 (5.6) | 3.3 / 2.9 (2.6) | 4.6 / 3.9 (4.0) | 4.9 / 4.1 (4.2) |
| rain in ERA5, 48 h: error, mm | 6.2 / 5.0 | 6.9 / 5.4 | 6.0 / 4.9 | 7.6 / 5.5 |
| the same: correlation | 0.89 / 0.91 | 0.71 / 0.80 | 0.82 / 0.87 | 0.69 / 0.78 |
| the same: wettest box, mm (ERA5) | 151 / 104 (93) | 139 / 124 (92) | 130 / 109 (112) | 142 / 85 (60) |
| depth of new snow: correlation | 0.65 / 0.67 | | 0.46 / 0.55 | |
| sea-level pressure error, hPa | 2.98 / 2.90 | 2.41 / 2.08 | 3.13 / 2.92 | 2.68 / 2.18 |
| 500 mb height error, m | 20.0 / 19.2 | 13.1 / 12.7 | 19.3 / 18.5 | 13.8 / 12.5 |
| 850 mb temperature error, °C | 1.95 / 1.86 | 1.94 / 1.50 | 1.98 / 1.75 | 2.22 / 1.58 |

The last three rows are averages over the four lead times.

* The rain comes closer to the gauges in 34 of the 35 cases, in the untouched ones in all 16, and
  the pressure in 32. The exception is the storm of March 1993, where the model has more rain and
  snow in the east than the gauges. Gauges miss part of the snow in a gale, and against ERA5's
  rain this forecast gains the most of the 15.
* Twelve starts from December 2026, every other day from the 2nd, gain less: 2.83 / 2.77 hPa,
  20.1 / 19.5 m and 1.75 / 1.65 °C against the GFS analyses, and 6.9 / 6.3 mm a day at the gauges.
* The type of precipitation is right in 89.9% of the station reports of the 15 storms, 88.2%
  before. There is more new snow than was measured, by 12% in the storms and by more in the
  milder cases.
* It is not better everywhere. In mild storms with heavy rain in the Appalachians it now gives too
  little: in the floods of February 2020 it has 14 mm a day there, where the gauges have 25 and the
  version before had 20, and early in December 2026 it was too dry there too. In northern Mexico
  there is as much rain as before (see "Known weaknesses").
* In the ten-day idealised run over water, single points had collected up to 1,220 mm of rain and
  a tropical low had deepened to 962 hPa. Now it is 257 mm, and no low there falls below 995 hPa.

A 48-hour forecast takes about 14% longer: 98 s on one core, against 86 s for the version before on
the same machine, and 153 s against 135 s in a browser.

`tests/check_physics.c` now also checks that the new physics loses no water and no energy, and that
snow falls, drifts and melts as it should.

### More layers and a closer start, end of December 2026

After the new rain and snow came another step in resolution. Before building it I looked for the
place where it pays. Each of these was run by itself on the version before, in six of the storms and
two of the summer cases. The table has the change of the errors, averaged over the four lead times
(sea-level pressure / 500 mb height / 850 mb temperature), and of the time that a forecast takes:

| | storms | summer | time |
|------|------|------|------|
| a fourth grid over the East, 23 km | -0.5 / +0.2 / +0.2% | +0.2 / -1.0 / -0.5% | +120% |
| the 45 km grid carried far out over the Pacific | 0 / -0.1 / -0.3% | +0.2 / -0.4 / -0.4% | +15% |
| **24 layers in place of 16** | -2.8 / -5.2 / -4.1% | +3.2 / +2.4 / +1.5% | +42% |
| 32 layers | -3.5 / -6.4 / -5.2% | +4.7 / +2.0 / +2.5% | +85% |
| **coasts as sharp as the grid** | -0.7 / -0.2 / -0.4% | -0.5 / 0 / 0% | none |

Points closer together than 45 km did not make the forecasts better. I tried the 23 km grid once
more at the end, with all that follows here, in four of the storms and, with starting data at half a
degree, in four starts from December 2026. The errors changed by 0.7% at most, up or down, and
neither rain nor snow came out better at the gauges. West Virginia did get more snow from the storm
of 27 December, 12 mm of water in place of 10, but in the northeast of the state, which already had as
much as in the GFS. (I first gave the time of this grid as 55% more, which was wrong. What held the
forecasts back is the subject of "Steady errors" below.) Thinner layers do help, in winter. Four things
are new:

* **24 layers.** They are 23 hPa thick at the ground and at the top and 69 hPa in the middle, where
  the 16 were 35 and 101 hPa thick.
* **A closer reading of the starting data.** The analyses have their values on pressure levels up to
  150 mb apart, and at points 1 or 1.5 degrees apart. The model drew straight lines from one to the
  next. That cuts the top off every ridge, and between two levels it misses how warm the air is. The
  model's 500 mb heights were off by 10 to 12 m at the start of the storms of 1993 and 1996. Now it
  draws curves, and between two levels it takes the temperature that goes with their heights, by the
  hydrostatic equation. That leaves 1.5 m. Part of the gain comes from the charts, which read the
  heights between two layers in the same way. With the 24 layers this takes another 2% off the errors
  of the storms, and of the summer cases too.
* **More levels to start from.** A forecast from the GFS starts from 23 of its levels, where it had
  13. That is worth 1%. Levels above 50 mb made the forecasts worse, and points half a degree apart
  in place of one made no difference.
* **Coasts of its own.** What is land and what is water came from the analysis, on its coarse grid.
  The model now has it from the GFS's quarter-degree mask, in the same table as the mountains. Land
  takes its first temperature from the analysis's points on land, and water from those on water.

**What it brings.** Errors before / now, for the 15 storms (against ERA5) and for twelve starts from
December 2026, every other day from the 2nd (against the GFS analyses). This time they are taken
against the analyses themselves, not against what the model's own layers hold of them, because it is
just this that has changed:

| lead | storms: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C | December: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C |
|------|------|------|------|------|------|------|
| 12 h | 1.75 / 1.63 | 11.1 / 10.6 | 1.28 / 1.15 | 1.49 / 1.33 | 10.8 / 10.2 | 1.30 / 1.16 |
| 24 h | 2.26 / 2.15 | 16.4 / 13.9 | 1.72 / 1.58 | 2.08 / 1.92 | 16.0 / 14.7 | 1.64 / 1.54 |
| 36 h | 3.11 / 3.01 | 23.0 / 19.9 | 2.15 / 2.03 | 2.74 / 2.61 | 22.3 / 21.2 | 1.91 / 1.82 |
| 48 h | 3.82 / 3.69 | 28.7 / 26.4 | 2.52 / 2.40 | 3.39 / 3.21 | 28.2 / 25.9 | 2.28 / 2.18 |

* Averaged over the four lead times the errors of the storms are 4% smaller in pressure, 11% in
  500 mb height and 7% in 850 mb temperature, and better in 14, 13 and 15 of the 15. December gains 7,
  7 and 6%, in 10, 11 and 12 of the 12 starts.
* The 16 cases kept aside, from all seasons, which I ran only once, with the finished version, gain
  less. Their 500 mb heights are 13% better, in 15 of the 16, and the temperatures at 850 mb 2.5%, in
  12. But the pressure is only 1% better, in 8 of the 16: 3% in winter and autumn, and 1% worse in
  spring and summer. Pressure is also 1% worse in the four summer cases that these changes were tried
  on, where the 500 mb heights are 14% better.
* The live track record shows less of it. It compares a forecast with what the model's own layers hold
  of the analysis, so what is lost in reading an analysis is lost on both sides and does not count,
  and the version before lost more. By that measure the December starts gain 3% in pressure and 9% in
  500 mb height, and nothing in 850 mb temperature.
* New snow lies in better places. Its correlation with the depths measured in the storms rises from
  0.67 to 0.72, and within 100 km of the Appalachians from 0.84 to 0.91. But there is 19% more of it
  than was measured, where it was 12%. In the milder cases kept aside it lies no better than before,
  and there is 81% too much of it, where it was 66%.
* Rain at the gauges is as good as before (0.75), and 44% of the reports of sleet and freezing rain
  in the storms are found, 40% before.
* The storms are no closer to where they should be, and their lows up to 1 hPa deeper after two
  days, though they were too deep already (see "Known weaknesses").
* West Virginia gets about as much snow from the storm of 27 December 2026 as before, 9 mm of water
  where it got 10 and the GFS had 13. The band of snow fits the GFS's better, though it still lies too
  far east: the correlation over the Middle Atlantic states rises from 0.65 to 0.72.

A 48-hour forecast takes about 38% longer: 114 s on one 2.1 GHz core, against 82 s for the version
before on the same machine, and 35 s against 31 s on four. In a browser it is 177 s against 129 s on
one core. But the page used to run the model on one core only, and on four it now takes 63 s.

`tests/check_physics.c` now also checks that the model reads back an atmosphere that is known exactly,
that the original mode makes the same start whatever levels an analysis has, and the coasts.

### A quieter start, end of December 2026

An analysis that another model has made, at other points, does not quite balance on this one's grids
and layers. The winds gather a little too much air in one place and too little in the next, and the
difference runs off as gravity waves. In five starts from December 2026 the pressure at the ground
changed at first by 6.4 hPa an hour from one time step to the next (root-mean-square over the 45 km
grid). After nine hours it was still 1.9, where the weather alone makes about 0.6. The barometer of
the model's Chicago jumped up and down by one or two hPa. It is the same over the sea as over land, and
with the physics switched off, so neither mountains nor rain are behind it.

The modern mode now starts with a digital filter (`src/ngm_quiet.c`; Lynch and Huang, 1992 and 1994).
It runs for six hours, takes a weighted mean of the states it went through, and goes on from there.
The mean belongs to the middle of the six hours, so the forecast starts again at hour 3:

    x(3 h) = sum of w_n x_n / sum of w_n       w_n = sin(a)/a sin(b)/b,   a = 2 pi t_n / 6 h,   b = pi n / (N + 1)

t_n is the time from hour 3 and N the number of steps from there to either end. A swing of two hours is
gone afterwards, and one of three hours is down to 4%. Of one of six hours 55% is left, of twelve hours
86% and of a day 96%. So the gravity waves go and the weather stays.

* The averaging is done for pressure, wind, temperature, moisture and the snow in the air. The ground,
  and the rain and snow that have fallen, go on as they were at hour 3.
* The charts before hour 3 come from the run before the filter, so they are as rough as ever.
* The span was chosen with ten starts from November 2026, by the pressure at airports. From 6 to 24
  hours after the start the errors were 5% smaller with a span of 2 hours, 8.5% with 4, 10.6% with 6 and
  11.6% with 8. I took 6 all the same, because with 8 hours the forecast starts again only at hour 4, and
  at hour 3 the gain is the largest: 28% with 6 hours, and nothing with 8.
* It costs three more hours of the model, which is 6% of the time of a 48-hour forecast.
* The original mode does not have it, and `--quiet-start 0` switches it off.

**What it brings.** Errors before / now against the analyses themselves, for the 15 storms (ERA5) and for
the twelve starts from December 2026 (GFS):

| lead | storms: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C | December: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C |
|------|------|------|------|------|------|------|
| 12 h | 1.63 / 1.50 | 10.6 / 9.2 | 1.15 / 1.15 | 1.33 / 1.20 | 10.2 / 8.9 | 1.16 / 1.15 |
| 24 h | 2.15 / 2.09 | 13.9 / 13.5 | 1.58 / 1.57 | 1.92 / 1.87 | 14.7 / 14.4 | 1.54 / 1.54 |
| 36 h | 3.01 / 2.98 | 19.9 / 19.9 | 2.03 / 2.03 | 2.61 / 2.56 | 21.2 / 21.0 | 1.82 / 1.82 |
| 48 h | 3.69 / 3.68 | 26.4 / 26.2 | 2.40 / 2.40 | 3.20 / 3.16 | 25.9 / 25.7 | 2.18 / 2.18 |

* It is a gain for the first day. After 12 hours the pressure is 8 and 10% better and the 500 mb heights
  13%, after 24 hours both are 2 to 3% better, and after two days 1% or less. The temperature at 850 mb
  does not change.
* The 16 cases kept aside, which I ran only once with the filter, say the same: 7% in pressure and 15%
  in 500 mb height after 12 hours, 4 and 5% after 24, 1% after 36 and next to nothing after 48. Averaged
  over the four lead times the pressure is better in 15 of the 16, and the heights in all of them.
* The four summer cases gain the most: 17% in pressure and 24% in 500 mb height after 12 hours, and 12
  and 15% after 24.
* The starts between two analyses, 20 of them from December, against the GFS analyses on the 45 km
  grid: the pressure is 22% better after 3 hours, 9% after 9, 4% after 15 and 2% after 21, and the 500 mb
  heights 34, 18, 6 and 4%. At the airports the pressure is 23% better after 3 hours, 11% after 6 and 5%
  after 12.
* Rain and snow gain nothing. There is as much of them as before, but the errors of the rain, at the
  gauges and against ERA5, are up to 1% larger in the storms and in the cases kept aside, and 1.6%
  against ERA5 in the four summer cases. The storms' errors in new snow within 100 km of the Appalachians
  are 6% larger: 8.9 mm fall there in a day on average, where it was 8.5 mm, and 6.8 mm were measured.
* The lows of the storms are as deep as before, which is too deep.

### Steady errors, end of December 2026

Would points closer together than 45 km help after all? The fourth grid over the East, with points 23
km apart, had not made the forecasts better (see "More layers and a closer start"). But those errors
were taken against analyses whose own points are 110 to 170 km apart, and these cannot tell whether
finer detail is right. So I judged it once more by what the airports reported, inside the 23 km grid:

| change of the errors at the stations | pressure | temperature | wind |
|------|------|------|------|
| four storms | -0.7% | -0.6% | -0.2% |
| four starts from December 2026 | +0.2% | +0.5% | -0.8% |

The verdict stands: next to nothing, for 2.2 times the run time. To see what does limit the
forecasts I compared them with the analyses layer by layer. Much of the error is the same in every
forecast. After two days the westerlies between 30 and 60N were 1 to 1.5 m/s too strong, the
pressure north of 50N 2 to 3.5 hPa too low, the air over snow 4 to 6 °C too cold near the ground,
and the air high up over the tropics 2 °C too cold. No grid is fine enough to cure that. This does:

* **The drag of mountains that the grid is too coarse to show** (`src/ngm_drag.c`, after Lott and
  Miller, 1997). A grid point has the mean height of the land around it, but the peaks and valleys
  within the square slow the wind down as well. Stable air climbs only as far as its speed allows and is
  held back below that. What does get over the tops raises waves, which take momentum from the wind.
  `tools/make_terrain.py` works out how rough the land in each square is from the GFS's own heights,
  which are 13 km apart.
* **Forests and fields.** The model used to make up for the missing drag with a roughness of 1 to 3 m
  for all land, as if the Great Plains were a forest. Now it has a map from the GFS: about 1 m in
  forests, 0.13 m in fields and a few millimetres in the desert, and to that comes a tenth of a metre
  for every 100 m of mountains within the square. For heat and moisture the roughness is a tenth of
  this. The map also tells where snow is bright, on open land, and where it lies under trees.
* **A steady state of the tropics.** No air crosses the model's wall at the equator, but much of the
  heat of the real tropics does. Without it the air high up cooled there, more air flowed in above it,
  and the pressure rose near the equator and fell farther north. Now the mean pressure of the tropics,
  and the mean temperature and moisture of each of their layers, go back once an hour by a sixth of the
  way to what they were at the start. Every place south of 15N gets the same correction, and it fades
  out by 30N, so the weather of the tropics goes on as before. NMC did the like from October 1987, with
  the temperature of the whole hemisphere. `--hold-mean 0` turns it off.
* **Sharper steps between the layers.** Vertical advection is third-order now, where it had smoothed
  the top layers and the jet stream away. And it no longer smooths out what every atmosphere has, the
  change of temperature with height.
* **Wind in stable air.** Layers that no longer exchange heat still exchange some of their wind, and
  still air near the ground keeps some of its drag.
* **Radiation.** In cold, dry air the formula for the heat that a clear sky sends down gave 30 to 40
  W/m² too little. The model now has Prata's (1996). The air takes up 18% of the sunlight, where it was
  11%, and radiates more of it away in turn.
* **No more lost air.** The modern numerics lost 0.35 hPa of the hemisphere's air in two days. What is
  missing after a step is now put back, evenly.
* **Frozen ground.** The ERA5 files have the temperature of the water under sea ice, and also on land
  next to it. The model takes that of the air there. `tools/fetch_era5.py` now does so too.

With the grids as they were, this alone made the errors of eight storms 34% smaller in pressure, 15% in
500 mb height and 25% in 850 mb temperature, averaged over the four lead times. For eight starts from
December 2026 it was 21, 12 and 11%, and for the four summer cases 9, 4 and 12%.

**What did not help**, so that nobody has to try it again: the longwave formulas of the original mode in
place of the simple cooling rate (pressure 9% and 500 mb heights 29% worse, in four storms on the two
outer grids), the exchange of heat and moisture with the sea as it has been measured there (2 to 3%
worse), and a sharper filter, which leaves the short waves alone more (no difference).

### A larger 45 km grid, end of December 2026

With the steady errors out of the way I tried once more what a finer grid can do. The changes of the
errors in four storms, averaged over the four lead times:

| | pressure, 500 mb height, 850 mb temperature | at the airports: pressure, temperature, wind | time on one core |
|------|------|------|------|
| a fourth grid over the East, 23 km | -0.5 / -0.1 / +0.1% | -0.3 / -0.5 / -0.2% | 2.2 times |
| the hemisphere at 91 km in place of 182 | -0.4 / -1.5 / -0.6% | -1.8 / +0.1 / +0.3% | 2 times |
| every grid twice as fine: 91, 45 and 23 km | -5.1 / -3.3 / -2.2% | -1.7 / -0.5 / -2.1% | 7 times |
| a 45 km grid that reaches farther, 233 x 185 points in place of 149 x 145 | -5.6 / -4.9 / -1.3% | -1.3 / +0.2 / -0.1% | 1.5 times |
| **one of 273 x 205 points, and a 91 km grid that ends farther out** | -5.4 / -10.2 / -2.4% | -0.6 / +0.1 / 0% | 1.7 times |

Now a finer grid does help, but it matters more how far it reaches than how fine it is. Grids twice as
fine everywhere gained the most in the west, the north and the east of North America, where the weather
comes in from outside the old 45 km grid. So the 45 km grid itself now reaches farther out. By the
analyses that gains more in these storms than all the finer grids do, in a quarter of their time. At the
airports, most of which are in the United States, neither gains much. The old grid ended at 132W off
California, at 67W off the Carolinas and in the north of Canada. The new one goes on to 155W and 49W
there, across the date line and to the Canaries at its northern corners, and up to the North Pole. Its
mountains and coasts come from the same table as before, which is larger now. `--layout 4` has the old
grid.

At first the 91 km grid stayed as it was. The two then ended four of its rows apart, both on the steep
coast of northern Greenland, and the boundary rows of the one lay in the boundary zone of the other. The
pressure there fell by 5 to 10 hPa too much in two days. The scores over North America were better all
the same, and only a map of the errors showed it. Now the 91 km grid goes on beyond the pole, with 131
rows in place of 115, and the fault is gone. So two edges must not lie close together on land that is
both high and steep. Over the oceans to the west and east the two grids still end six rows apart, and
there it does no harm.

What the larger grids by themselves bring in all the cases that ran with both, first against the
analyses, then at the airports:

| | pressure, 500 mb height, 850 mb temperature | better in | at the airports: pressure, temperature, wind |
|------|------|------|------|
| eight storms | -1.3 / -5.9 / -1.5% | 6, 7 and 7 of 8 | +1.1 / +0.1 / +0.1% |
| eight starts from December 2026 | -1.8 / -6.9 / -1.8% | 6, 7 and 8 of 8 | +0.6 / +0.1 / -0.1% |
| four summer cases | -5.1 / -5.9 / -1.4% | 4, 4 and 3 of 4 | -0.6 / +0.1 / -0.3% |

The storm of March 1993 is the exception, with errors 11% larger in pressure and in 500 mb height. For a day
and a half the heights over Greenland are closer to the analysis there. But they come out higher than with
the old grid, and so does the ridge ahead of the storm, which was too strong already.

At the airports the larger grid by itself brings nothing. The pressure there even gets 1.1% worse in the
storms and 0.6% in December. After two days it is too low on average with either grid, by 1.4 hPa in
these eight storms and 0.3 hPa in the eight starts from December (see "Known weaknesses"), and with the
larger one it is another 0.1 hPa lower. Without this mean error the two are even.

The live site keeps of each chart only the part of the 45 km grid that its map of North America shows,
and draws the rest of the hemisphere from the other two grids. So a chart takes a seventh more room, and
not three fifths more, and the site stays well within the 1 GB that GitHub Pages allows.

Before the steady errors were mended this had brought nothing: the 45 km grid carried far out over the
Pacific changed the errors by 0.4% at most (see "More layers and a closer start").

**What both steps bring.** Errors before / now against the analyses themselves, for the 15 storms (ERA5)
and for the twelve starts from December 2026 (GFS):

| lead | storms: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C | December: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C |
|------|------|------|------|------|------|------|
| 12 h | 1.50 / 1.06 | 9.2 / 7.8 | 1.15 / 0.93 | 1.20 / 1.00 | 8.9 / 8.0 | 1.15 / 1.01 |
| 24 h | 2.09 / 1.46 | 13.5 / 10.5 | 1.57 / 1.20 | 1.87 / 1.54 | 14.4 / 11.4 | 1.54 / 1.36 |
| 36 h | 2.98 / 1.98 | 19.9 / 15.8 | 2.03 / 1.48 | 2.56 / 2.00 | 21.0 / 16.8 | 1.82 / 1.53 |
| 48 h | 3.68 / 2.54 | 26.2 / 21.4 | 2.40 / 1.82 | 3.17 / 2.44 | 25.7 / 20.8 | 2.18 / 1.85 |

* Averaged over the four lead times the errors of the storms are 31% smaller in pressure, 19% in 500 mb
  height and 24% in 850 mb temperature, and better in 15, 14 and 15 of the 15. December gains
  21, 18 and 14%, in 12, 11 and 12 of the 12 starts, and the four summer cases 14, 10 and 14%.
* Sixteen cases, four from each season, were kept aside and run only once, after all of this was settled.
  Their errors are 28% smaller in pressure, 19% in 500 mb height and 19% in 850 mb temperature, in 16, 15
  and 16 of the 16. By season: winter 31 / 18 / 29%, spring 28 / 14 / 18%, summer 19 / 10 / 12%, autumn 29
  / 29 / 18%.
* At the airports, from 6 to 48 hours after the start, the pressure is 15% better in the storms and 19% in
  December, and the wind 5 and 3%. The temperature is 5% better in the storms, but 8% worse in
  December and 3% in summer: see "Known weaknesses".
* At the gauges the rain and snow of the 15 storms is as well placed as before or slightly better
  (correlation 0.753, was 0.750), and light amounts are less overdone: 2.5 mm or more in a day comes 1.23
  times as often as measured, where it was 1.32 times. New snow is 13% too much, where it was 19% too
  much, and better placed (0.743, was 0.713). One storm stands out, that of December 2008: the
  Appalachians get four times the snow that was measured, where it was twice as much before. In summer
  northern Mexico gets 8.3 mm in place of 11.1 (ERA5 has 5.6), but the thunderstorms of the central and
  eastern United States are placed a little worse (correlation with ERA5 0.79, was 0.84).
* By the live site's own measure, over the same twelve starts from December, the errors are now 47, 51 and
  35% smaller than those of the original mode. The GFS is still far ahead: its errors are 54, 59 and 49%
  of this model's, where they were 39, 48 and 41% of the version before's.

A 48-hour forecast takes more than twice as long: 272 s on one 2.3 GHz core, against 123 s for the
version before on the same machine, and 154 s against 64 s in a browser on four. The larger grid makes
up most of it: with `--layout 4` it is 156 s on one core and 78 s in the browser.

`tests/check_physics.c` now also checks the drag of the mountains, that the mean state of the tropics goes
back as it should while the weather there does not change, and that no air is lost.

### A ground with snow and soil, end of December 2026

With the steady errors mended, the temperature near the ground was the weakest spot. At the airports it
had got 8% worse in December, and 3% in summer. A part of that was only the chart: it showed the lowest
layer, some 90 m up, and thermometers stand at 2 m. Read at 2 m, four forecasts from December were 22%
closer to them (2.9 °C off in place of 3.7), and four from summer 24%, on the two outer grids alone. The rest
was the model's own. So I set what its ground takes up and gives off beside ERA5's, on land from 25 to 60N,
averaged over 48 hours. Before / now, with ERA5's in brackets, and then the typical error, before / now:

| | four winter storms | typical error | four summer cases | typical error |
|------|------|------|------|------|
| sunlight that reaches the ground, W/m² | 109 / 107 (109) | 38 / 31 | 281 / 257 (254) | 80 / 71 |
| radiation from the sky, W/m² | 211 / 219 (219) | 29 / 20 | 356 / 352 (354) | 19 / 16 |
| heat given to the air, W/m² | 11 / 10 (16) | 42 / 31 | 34 / 47 (54) | 58 / 43 |
| evaporation, W/m² | 22 / 12 (11) | 24 / 15 | 89 / 82 (83) | 64 / 42 |
| temperature of the ground, °C | -10.8 / -10.1 (-11.1) | 5.0 / 3.6 | 20.1 / 21.9 (21.4) | 4.7 / 2.7 |

In winter twice as much water evaporated as should. The sky sent down too little heat, because the model
saw hardly a cloud in cold air. Under snow the ground was up to 20 °C too cold, and where snow lay was a
guess. In summer the sun was too strong and the ground much too cool at noon. What is new:

* **Snow, soil and plants** (`src/ngm_ground.c`). The ground had one temperature, above a deeper one that
  stayed as it was. Now the surface, the snow and two layers of soil down to 28 cm have a temperature each,
  above a third layer that stays as it is. Snow keeps the heat of the soil in. It falls, melts and
  evaporates, and as long as it melts, its surface stays at 0 °C. Water in the soil gives off heat when it
  freezes, which holds the frost up. Plants take water from the soil by daylight, as in ERA5's land scheme,
  and less in the cold season (Noilhan and Planton, 1989). Sea ice is a metre thick, with snow on it.
* **The snow and the soil of the day.** Snow used to lie wherever the air was colder than -2 °C at the start,
  and the soil was as warm as the air. Both download tools now fetch how much snow there is, how warm the
  soil is at three depths and how wet. A case without them still runs. The model then guesses as it did, but
  soil under snow is no colder than -1 °C. The guess costs 0.25 °C at the airports, in winter and in summer.
* **2 m and 10 m.** The charts have the temperature 2 m above the ground and the wind at 10 m now. They come from
  the exchange between the ground and the lowest layer (Geleyn, 1988). The page draws the temperature in a chart
  of its own, for both modes.
* **25 layers.** The lowest one was 180 m thick. On a clear night the air cools from the ground up, and so thick
  a layer does not show it. Now it is split in two, of 125 and 55 m.
* **Ground and air.** Every leaf and every hill holds the wind back, but not the heat. The model took the
  ground to be ten times smoother for heat than for the wind. Now it is a hundred times on open land,
  where the sun heats the ground far above the air, and twice in a forest. In still, cold air the drag on
  the wind lasts longer than the exchange of heat.
* **Hills at night.** The winds that run down the slopes, and waves above them, keep the air among hills
  stirred when it would otherwise come to rest. Without them the nights in the valleys of the West came out
  far too cold. With them the errors there went from 4.4 to 3.6 °C in the four storms.
* **Thermals** draw down warmer and drier air from above the layer that they mix (Tennekes, 1973).
* **Clouds and radiation.** Clouds count by the water in them now. In cold air they begin at a lower humidity
  than before, because air of -20 °C is saturated for ice when it holds 82% of what it could over water. How much
  sunlight they let through, how much heat the sky sends down, and how much of both the air takes up and gives
  off are fitted to ERA5's radiation in the storms and summer cases. Ground that is warmer than the air also
  heats the lowest layers by radiation.
* **Showers.** All their rain used to reach the ground. Now it evaporates in dry air below the cloud (Kessler,
  1969). With the ground as hot as it should be there was too much rain in the West in summer without that. And
  one number in which the showers differed from NCEP's version is as it is there again. (Over low land it no longer
  counts, see "Heavy showers over land in summer".)

**What it brings.** First at the airports, 6 to 48 hours after the start. Before is the temperature that the charts
showed, that of the lowest layer, and now the one at 2 m. The mean errors are in brackets:

| | temperature before | now | change | wind | pressure |
|------|------|------|------|------|------|
| 15 storms | 4.15 °C (+0.5) | 3.20 °C (+0.2) | -23%, better in all | -7% | -4% |
| 12 starts from December 2026 | 3.78 °C (+0.3) | 2.42 °C (+0.3) | -36%, better in all | -11% | -6% |
| 4 summer cases | 3.60 °C (+0.3) | 2.43 °C (+0.4) | -33%, better in all | -10% | -1% |
| 16 cases kept aside | 3.84 °C (+0.3) | 2.71 °C (+0.1) | -30%, better in all | -9% | -6% |

A part of that is only the chart. The measure that had shown the 8% looks at the lowest layer, and takes out its
mean difference from the airports at each hour. By that one the errors in temperature are 20% smaller in the
storms, 24% in December, 16% in the summer cases and 21% in the cases kept aside, again in all 47 of them.

Then against the analyses themselves, before / now, for the 15 storms (ERA5) and for the twelve starts from
December 2026 (GFS):

| lead | storms: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C | December: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C |
|------|------|------|------|------|------|------|
| 12 h | 1.06 / 1.04 | 7.8 / 7.8 | 0.93 / 0.92 | 1.00 / 0.99 | 8.0 / 8.3 | 1.01 / 0.95 |
| 24 h | 1.46 / 1.36 | 10.5 / 10.5 | 1.20 / 1.21 | 1.54 / 1.45 | 11.4 / 10.8 | 1.36 / 1.29 |
| 36 h | 1.98 / 1.87 | 15.8 / 15.7 | 1.48 / 1.46 | 2.00 / 1.93 | 16.8 / 16.6 | 1.53 / 1.42 |
| 48 h | 2.54 / 2.43 | 21.4 / 21.5 | 1.82 / 1.73 | 2.44 / 2.32 | 20.8 / 20.4 | 1.85 / 1.74 |

* Averaged over the four lead times the errors of the storms are 5% smaller in pressure, the same in 500 mb
  height and 2% smaller in 850 mb temperature, and better in 12, 8 and 11 of the 15. December gains 4, 2 and
  6%, in 9, 7 and 11 of the 12 starts. The four summer cases gain 3% in pressure and 9% in 850 mb temperature
  but lose 4% in 500 mb height.
* Sixteen cases, four from each season, were kept aside and run only once, after all of this was settled.
  Their errors are 7% smaller in pressure, in 15 of the 16, and 6% in 850 mb temperature, in 13. But they are
  4% larger in 500 mb height, which is better in only 5 of them. By season (pressure / 500 mb height / 850 mb
  temperature): winter -10 / +2 / -2%, spring -7 / +3 / -9%, summer -11 / +7 / -7%, autumn -1 / +5 / -6%.
* So the heights at 500 mb gain nothing in the storms and lose in the warmer half of the year. Over the twelve
  cases from April to October the errors are 6% larger (11.4 m, where they were 10.8), in 11 of the 12.
* The storm of 27 and 28 December 2026, from the start two days before: at 7 AM Eastern on the 28th the errors
  at 2,500 airports are 3.1 °C, where they were 5.6. Over the Rockies the air near the ground is 1 °C too warm,
  where it was 6, and the high there has 1038 hPa in place of 1033, against 1041 in the GFS's analysis.
* The storm of March 1993 is the exception once more. Its pressure errors are 6% larger, and its centre is 2
  to 3 hPa deeper than before (see "Known weaknesses").
* At the gauges the rain of the storms is as well placed as before (correlation 0.754, was 0.753), and new snow
  a little better (0.750, was 0.741). It is 10% too much, where it was 13%. The ice storm of December 2008 stands
  out again: the Appalachians get five times the snow that was measured, where it was four times. In summer
  the rain is better placed (0.482, was 0.435), and less of it falls on single points: at most 148 mm in two days
  in these four cases, where it was 198. Northern Mexico gets 7.0 mm in place of 8.3 (ERA5 has 5.6).
* By the live site's own measure, over the same twelve starts from December, the errors are now 51, 51 and
  41% smaller than those of the original mode. The GFS's errors are 58, 60 and 54% of this model's, where they
  were 54, 59 and 49% of the version before's. In the storms the same measure shows a gain only after the
  first 24 hours, because of the ground above 1,200 m. ERA5's analyses of these cases have only the levels of 850
  and 700 mb to tell the temperature there, which do not show the cold air next to the ground. In December,
  with a level every 50 mb, the high ground gains the most.

**What it costs.** Run by turns with the version before, the program takes about 15% longer, on one core and on
four. In the browser it takes as long as before: two days in 137 s on four cores. A stored chart takes 6% more
room.

`tests/check_physics.c` now also checks how the ground warms and cools in a day, how much snow a given heat
melts, how the wind and the temperature go on from the lowest layer to 10 and 2 m, that snow and soil are read
as they are in the analysis, and that no water is lost where the rain of showers evaporates.

### No wall at the equator, and what the model has learned, end of December 2026

With the new ground in place, the 500 mb heights were where the model was furthest behind the GFS, by ERA5's
analyses. Over 2026 its errors there after two days were 1.54 times those of the GFS (1.64 times by the GFS's
own analyses, which the comparison further down goes by), and from April to October the ground with snow and
soil had made them 6% larger than before. Twelve trial cases from April to October, of the years 1985 to 2015
(the four summer cases and eight new ones), showed a part of the error to be the same every time: heights too
high off the West Coast and too low over the Arctic. And a part of it does not begin in North America. In these
cases, on the two outer grids, with everything south of 20N held to ERA5 as the forecast went on, the errors
over North America after two days were 12% smaller at 500 mb and 16% in pressure. So what goes wrong in the
tropics reaches us within two days, probably as long waves in the upper air. It should count for more in summer,
when the weather here is weak. So I mended three things:

* **No wall at the equator** (`src/ngm_edge.c`). The outermost grid goes on to 18S. Beyond that the weather
  stays as it was at the start, and over the last 12 degrees the forecast is drawn towards that. Only one thing
  has to change at that edge: the sun raises a tide in the air, twice a day (Chapman and Lindzen, 1970), which
  moves the 500 mb surface in the tropics up and down by 10 m. In three trial cases the errors at 500 mb without
  this tide were 13% smaller than with the wall after 12 hours, but 12% larger after 24 and 3% larger after 48.
  With the tide they were 21, 3 and 4% smaller. Air can now flow from one hemisphere to the other. But the mean
  pressure north of 15N, which in nature changes by only a few tenths of a hPa in two days, is held as it was at
  the start.
* **Radiation.** How much sunlight the air takes up and how much heat it gives off are fitted anew to ERA5's, in
  730,000 columns of air from the pole to the equator, out of ten winter storms and these twelve trial cases.
  The air over the deserts used to take up 34 W/m² too little sunlight and to give off 26 W/m² too much heat,
  and in the Arctic it gave off 24 too little. Now high and middle clouds and dry air high up change how much
  heat leaves, and bright ground sends some of the sunlight through the air once more. The typical error is 24
  W/m² for the heat, where it was 37, and 15 for the sunlight, where it was 19.
* **What the model gets wrong every time** (`src/ngm_learn.c`). `tools/learn.py` let the model follow ERA5's
  analyses for two days on 72 dates between 1981 and 2020, six in every month, none of them within twelve days
  of a test case. The model noted what it took to keep it there. The mean of that over many dates is what it
  lacks: how much each layer of the air in each place has to be warmed, moistened and pushed in a day (Leith,
  1978; Danforth and others, 2007). On dates that were left out of the fit, about half of what the model does
  wrong in a day (counted in mean squares) proved to be the same for the time of the year: six tenths of it for
  temperature and moisture, but only a quarter for the wind. This goes into a table (`src/ngm_learned.c`) and is
  given back as the forecast runs, at seven tenths of its strength. It does not know the weather of the day. For
  a live forecast everything in it lies in the past. For the old storms below it also holds later years.
  `--learned 0` turns it off.

NCEP has tried the like with the GFS itself (Bhargava and others, 2018). The table belongs to the model as it is
now. After a change of its physics or its grids it has to be learned again, which takes about an hour on four
cores.

**Leaving the rain to the model.** Over most of the middle latitudes the table takes vapour out of the air, half
a millimetre to one and a half in a day. Most of that is probably rain that should have fallen, and vapour taken
away like that never falls. With the first version of this table the model rained 16% less at the gauges, in the
cases kept aside, than it had before these changes. So where the table would dry a column, it now only moves
vapour from one layer to another, and the model has to rain out the rest itself. That rain warms the air, and a
part of this warmth is already in the heating that the table gives, so it would count twice. With all of it
taken off the table's heating the upper heights came out too low, and with none of it too high. So three tenths
of it are taken off.

**What it brings.** Ten of the 15 storms and the four summer cases are among those that the radiation was fitted
to, and the strength of the table was settled on four of the storms, four of the starts from December and a few
warm cases. The 16 cases kept aside, and the 14 starts from April to October 2026 further down, had no part in
it. Errors before / now against the analyses themselves, for the 15 storms (ERA5) and for the twelve starts from
December 2026 (GFS):

| lead | storms: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C | December: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C |
|------|------|------|------|------|------|------|
| 12 h | 1.04 / 0.89 | 7.8 / 6.0 | 0.92 / 0.91 | 0.99 / 0.84 | 8.3 / 6.3 | 0.95 / 0.95 |
| 24 h | 1.36 / 1.26 | 10.5 / 9.4 | 1.21 / 1.16 | 1.45 / 1.46 | 10.8 / 11.0 | 1.29 / 1.27 |
| 36 h | 1.87 / 1.65 | 15.7 / 14.0 | 1.46 / 1.37 | 1.93 / 1.73 | 16.6 / 14.8 | 1.42 / 1.41 |
| 48 h | 2.43 / 2.29 | 21.5 / 19.8 | 1.73 / 1.64 | 2.32 / 2.19 | 20.4 / 19.6 | 1.74 / 1.73 |

and for twelve cases from April to October (not the trial cases above, but the four summer cases and the eight
of the cases kept aside that fall in these months) and for all 16 cases kept aside (ERA5):

| lead | April to October: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C | kept aside: sea-level pressure, hPa | 500 mb height, m | 850 mb temperature, °C |
|------|------|------|------|------|------|------|
| 12 h | 0.96 / 0.82 | 7.0 / 5.3 | 0.83 / 0.79 | 0.98 / 0.85 | 7.5 / 5.8 | 0.87 / 0.84 |
| 24 h | 1.07 / 0.97 | 9.4 / 7.9 | 1.10 / 1.00 | 1.22 / 1.20 | 10.1 / 9.6 | 1.14 / 1.08 |
| 36 h | 1.45 / 1.25 | 12.5 / 10.4 | 1.31 / 1.20 | 1.87 / 1.64 | 15.8 / 13.2 | 1.38 / 1.31 |
| 48 h | 1.82 / 1.54 | 16.6 / 14.1 | 1.50 / 1.35 | 2.17 / 2.04 | 19.5 / 17.8 | 1.66 / 1.58 |

* Averaged over the four lead times the errors of the storms are 9% smaller in pressure, 11% in 500 mb height
  and 5% in 850 mb temperature, and better in 11, 12 and 15 of the 15. December gains 7, 8 and 1%, in 10, 9 and
  8 of the 12 starts, and April to October 13, 17 and 8%, in 11, 11 and 11 of the 12 cases. That is more than
  the ground with snow and soil had cost there.
* The sixteen cases kept aside, four from each season, gain 8, 12 and 5%, in 13, 14 and 13 of the 16. By season
  (pressure / 500 mb height / 850 mb temperature): winter +1 / -4 / -3%, spring -12 / -20 / 0%, summer -17 / -20
  / -12%, autumn -7 / -7 / -3%. They were run twice. The first time showed that it rained too little, and what
  mends that was settled on other cases.
* At 500 mb the gain is largest after 12 hours, 23% in the storms, and 8% after two days. At 24 hours it is
  smaller than at 36: the starts from December gain 24% after 12 hours, lose 2% after 24 and gain 11% after 36.
  In 850 mb temperature it is smallest after 12 hours, 2% in the storms, and 4 to 6% later on.
* The GFS stays ahead. After two days the errors at 500 mb are 1.37 times as large as its own in the twelve
  starts from December, where they were 1.42 times, and 1.69 times in 14 starts from April to October 2026,
  where they were 1.83 times. In 850 mb temperature nothing is gained on it in December (1.5 times, as before).
* Over the whole hemisphere, in 28 of the cases, the errors after two days are 27 to 38% smaller at 500 mb and
  33 to 36% in pressure from the equator to 20N, and 9 and 4% between 30 and 60N. North of 60N they are 2 and 4%
  larger.
* At the airports the pressure is 9% better in the summer cases and in those kept aside, 5% in four of the
  storms and 8% in four starts from December. The temperature that the charts show is 4% better in summer and 1
  to 2% in the cases kept aside and in the storms, but 1% worse in December. Winds gain 1% at most, but for 2%
  in summer.
* **It rains less than before.** At the gauges it is 7% less over 28 cases from all seasons, and it now has 11%
  less than was measured, where it was 5%. The four cases from July and August lose the most, 20%. There it now
  rains 27% less than was measured, and 25 mm or more in a day comes only 0.3 times as often as at the gauges,
  where it was 0.45 times. Beside ERA5 the rain is a little better placed than before in summer (correlation
  0.83, was 0.82) and as well as before in the cases kept aside (0.88), and its errors are 10 and 5% smaller. At
  the gauges it is no better placed (0.47, was 0.48, and 0.65 as before), and heavy rain has become rarer in the
  cases kept aside as well: 25 mm or more in a day comes 0.53 times as often as measured, where it was 0.67
  times. The Appalachians lose the most there. They get 4.0 mm a day, where they got 4.9 and 6.5 were measured,
  and the errors are 14% larger. Northern Mexico, where it was too wet, gets 5.0 mm in place of 7.0 (ERA5 has
  5.6). The rain and snow of the 15 storms are as before or better placed (correlation 0.754, was 0.754, and
  0.781, was 0.750), and new snow is 11% too much, where it was 10%.
* The storm of March 1993 gets worse once more. After two days its errors at 500 mb are 30 m, where they were
  23, and its centre is 1.5 hPa deeper still.

**What did not help**: convection that takes longer to act on the coarser grids, other heights near the
tropopause for the level at which the cooling by radiation begins, grid-scale rain that starts at 90% humidity,
the table at its full strength or beyond, fading it out near the ground, and a second table that follows the
hour of the day.

**What it costs.** Run by turns with the version before, the program takes 10 to 20% longer on one core and
about a third longer on four, because the outermost grid has 1.7 times the points, and steps of 200 s in place
of 400. In the browser two days take about 30% longer on one core and 26% longer on four. The model needs 523 MB
of memory there in place of 424, and with its new table it is 1.0 MB to load, where it was 0.7. Stored charts
are as large as before.

`tests/check_physics.c` now also checks that the pressure at the edge beyond the equator goes up and down with
the tide while the air there stays calm, that the table is read as it is written and put in where and when it
should be, that it takes no vapour out of any column, and that a run that follows an analysis does so at the
right pace.

### Heavy showers over land in summer, end of December 2026

After these changes it rained too little in July and August: 27% less than at the gauges in four cases, and a day
with 25 mm or more came only 0.3 times as often as it should.

**Why.** The scheme for showers draws the air towards the temperatures and humidities that are observed around
such clouds, and only what is then left over of the water is rain. In ERA5's analyses of these four cases the
air near the ground could rise 200 mb or more in 80,000 columns over the United States east of 104W. In 84% of
them the scheme gave no rain, because the air that it aims for holds more water than there was. What the model
has learned makes that worse, because it cools and dries the lowest layers there in summer. And the scheme was
harder to satisfy than NCEP's own, in one point by mistake.

**What is different.** Both changes are in `src/ngm_moist.c` and hold where the land is low, because over the high
plains and the mountains there was then too much rain. The first ends where the pressure at the ground is 860 hPa, and
the second fades out between 900 and 820 hPa.

* **The bottom of the cloud.** The cloud began in the first layer above the level at which the rising air is
  saturated. At NCEP it is the layer below that, which is the moistest one of the cloud. Now it is here too.
* **No slow clouds over land.** A cloud that gains little entropy for the heat that it moves works more slowly in
  this scheme, and leaves the air moister (Janjic, 1994). Over India in the monsoon Vaidya and Singh (2000) got better
  rain with the moister air over the sea alone, and with that better heights than with the scheme of 1986. So it is
  here now, and over land every cloud also works at the full pace. NCEP's version does neither.

The table of what the model gets wrong every time belongs to the physics that it was learned with, so it is
learned anew. The changes were chosen by ten summer cases, on the two outer grids: the four, and six from the dates
that the table is learned from.

**What it brings.** Rain at the gauges, in mm a day, and how often it is 25 mm or more in a day, as a multiple of how
often the gauges have that much. "Before the table" is the version with the wall at the equator, and "with it" the one
after that:

| cases | rain measured | before the table | with it | now | 25 mm or more: before the table | with it | now |
|------|------|------|------|------|------|------|------|
| 4 from July and August | 2.6 | 2.4 | 1.9 | 2.4 | 0.45 | 0.30 | 0.58 |
| 16 kept aside | 4.1 | 3.7 | 3.5 | 3.8 | 0.67 | 0.53 | 0.69 |
| 28 from all seasons | 3.9 | 3.8 | 3.5 | 3.8 | | | |

* In July and August it now rains 7% less than was measured, where it was 27%, and over the 28 cases 3% less, where it
  was 11%. The four from July and August are among the ten that the changes were chosen by. The 16 kept aside had no part
  in it.
* The heavy showers in July and August are a little better placed: the threat score for 25 mm or more is 0.131, where it
  was 0.108, and 0.127 before the table.
* All in all the rain is not better placed. Its correlation with the gauges is 0.47 in July and August, as before, 0.63 in
  the cases kept aside, where it was 0.65, and 0.745 in the 15 storms, where it was 0.754. Its typical errors grow by 3 to
  4%, as they do when more showers fall and many of them miss.
* The heights, pressure and temperature stay as good as they were. Averaged over the four lead times the errors in
  pressure / 500 mb height / 850 mb temperature change by 0 / 0 / 0% in the 15 storms, by -1 / -1 / 0% in the twelve starts
  from December 2026, by +1 / +1 / +1% in the four cases from July and August, by +1 / 0 / 0% in the 16 kept aside and by
  +1 / -2 / 0% in the 14 starts from April to October 2026. So do the pressure, temperature and wind at the airports, where
  the largest change is 1%. In summer the first day loses a little: in the four cases from July and August the pressure is
  4% (0.04 hPa) worse after 12 and 24 hours, and 3% better after 48.
* In the Appalachians the rain is worse placed again: 4.1 mm a day in the cases kept aside, where it was 4.0 and 6.5 were
  measured, with a correlation of 0.55 in place of 0.63 (0.73 before the table). In the flood of February 2020 they get 7.7
  mm a day, where they got 9.1, and 24.7 were measured.
* Single points get wetter: 164 mm in two days in Arkansas in August 2008, where it was 135, and 115 to 134 mm in the
  north-west of Colombia in the four cases from July and August, where it was 67 to 78.

**What did not help**: a cloud that works faster, or towards still drier air on a second try after it gave no rain;
rising air from a thicker layer near the ground; clouds of less than 200 mb that rain; a narrower part of a grid
square under the shower, which lets less rain evaporate; and rain from clouds that lose entropy, which fell in the wrong
places.

`tests/check_physics.c` now also checks that showers over low land start, and rain more, where they do not over the
sea or on mountains, that no water or energy is lost in them, and in which layer their clouds begin.

## Pressure from the airports

Everything so far starts from an analysis that somebody else made. With `--obs` the modern mode does
the last step itself: it takes the pressure that some 2,750 airports report and corrects its own
state with it. The method is optimum interpolation, as in the NGM's own analysis:

    x_a = x_b + K (y - H x_b)        K = B H' (H B H' + R)^-1

x_b is the model's state, y the reports, and H reads the model's pressure at the height of an
airport. B says how large the model's errors are and how alike they are at two places, and R does
the same for the stations. `src/ngm_assim.c` solves it for all airports at once, in the logarithm of
pressure.

* **One station first.** With a single airport K is a fraction: the model's error variance over the
  sum of the two. If the model is usually off by 1.5 hPa and the barometer by 0.4, the airport gets
  93% of the say, and the correction fades away with distance.
* **How far.** The correction is half as large 400 km from the airport (`--spread`). That is a
  compromise. Pairs of airports in November 2026 say 500 km for errors of the GFS's short forecasts
  and more for those of this model's own. For filling in an airport that was left out, about 200 to
  260 km is best, by 2 to 3%.
* **How high.** The pressure surfaces are moved by less and less higher up, as sigma squared
  (`--fade`), and the temperature goes with them by the hydrostatic equation. That is how the errors
  of the GFS's short forecasts look. Those of this model's own 12-hour forecasts reach higher; for
  them `--fade 0.6` fits better.
* **The wind.** Over a few hundred kilometres the pressure adjusts to the wind and not the wind to
  the pressure. In a test in air at rest, 36% of a correction of the pressure alone is left after
  three hours. With the geostrophic wind added it is 97%.
* **Little by little.** The correction is fed in over three hours (`--insert`). That matters less
  than I had expected. In ten forecasts from November the errors at the airports were 8% larger
  three hours after the reports with all of it put in at once, but only 1% larger after twelve. At the
  start of a forecast all of it goes in at once now, because the digital filter comes after it (see "A
  quieter start").
* **What an airport usually says.** Reports differ from the model by a fixed amount from place to
  place: heights are not known exactly, altimeter settings are rounded down, and the GFS itself is a
  little low. `tools/fetch_obs.py` takes off the usual difference of each airport, from 48 starts in
  November 2026. This table goes out of date: in December the airports were already 0.2 hPa lower
  against the model than it says. For another season make a new one with `tools/station_offsets.py`.
  An airport that disagrees with its neighbours by more than four standard errors is left out. In
  the tests below that was 8 of them as a rule, and 38 at most.

**What it is worth.** Two tests with starts from December 2026, both made before the model had the
digital filter (`--quiet-start 0`). A fifth of the airports, some 560,
were kept from the model for checking, which left it about 2,200. What is said of them is for the
510 or so that lie within 300 m of the height of the model's ground.

First, 14 forecasts in which the model lives off its own forecast for 12 hours and then gets one set
of reports (`--errors 1.1,0.3 --fade 0.6`). Beside it is a new start from the GFS analysis at that
hour, which knows everything that satellites, balloons and aircraft saw. The errors are against the
GFS analyses on the 45 km grid over North America:

| hours after the reports | sea-level pressure, hPa: no new data | airports | new start | 500 mb height, m: no new data | airports | new start |
|------|------|------|------|------|------|------|
| 6 h | 2.11 | 1.61 | 1.40 | 13.0 | 10.9 | 9.2 |
| 12 h | 2.34 | 1.97 | 1.82 | 14.3 | 12.4 | 12.1 |
| 24 h | 3.17 | 2.97 | 2.27 | 22.4 | 20.7 | 14.8 |
| 36 h | 3.65 | 3.52 | 2.89 | 26.9 | 26.1 | 21.0 |

* Barometers on the ground alone give about 70% of what a whole new analysis gives for the pressure
  in the first 12 hours, and more than half at 500 mb. After a day it is a quarter. NOAA's
  [Twentieth Century
  Reanalysis](https://experts.umn.edu/en/publications/the-twentieth-century-reanalysis-project/)
  rests on the same idea: it takes in no other reports than those of surface pressure.
* The pressure is better in all 14 forecasts after 6 hours, in 13 after 12 hours and in 11 after 24
  and 36.
* The 91 km grid reaches from the western Pacific to the eastern Atlantic, and half of it is more
  than 400 km from any airport. There it is 40% of a new analysis in the first 12 hours, and 30% at
  500 mb.
* At the airports kept aside the error falls from 1.76 to 1.31 hPa after 6 hours and from 1.82 to
  1.60 after 12, but after 24 nothing is left of it, where a new start still has 1.81 in place of
  2.62. The pattern of the pressure is still 9% better then. But the model's mean pressure over the
  country drifts, and with the correction it is further off by then.
* The strength of the wind (`--obs-wind`) was chosen with ten forecasts of this kind from November.
  The pressure 12 hours after the reports was 22% better with all of the wind that balances the
  correction, 18% with half of it and 10% without.
* Reports at four times, every three hours, did no better than those at the last time alone.

Second, what the live forecasts would get from it: 20 starts between two analyses, which begin from
the GFS's own 3-hour forecast, with the reports of the starting hour.

* Next to nothing. At the start the airports that were kept aside fit better, 0.35 hPa in place of
  0.57. But against the GFS analyses the errors of the forecasts are within 1.5% of what they were,
  from 3 to 45 hours, some smaller and some larger.
* At the airports kept aside the errors from 3 to 24 hours are 0.8% smaller as measured, which is no
  more than chance. With the usual differences taken off they are 3.9% smaller, in 17 of the 20
  starts, but most of that is a shift of the whole country by 0.2 hPa, because the table is from
  November. What is left is a slightly better pattern in the first 12 hours. Ten starts from
  November do not show it. They were 1% worse, which is chance too.
* The first three hours explain it. The difference from the airports doubles in them, from 0.57 to
  1.15 hPa, while the model settles down after its start, and what it was wrong by at the start has
  little to do with what it is wrong by afterwards (correlation 0.2 to 0.35). A better pressure at
  the start is lost in that.

**With a quieter start** more of it survives, but not enough. The second test once more, with the
digital filter in both runs, and the mean difference over the country taken off, so that a shift of the
whole country does not count: at the airports kept aside the errors are 13% smaller after 3 hours, 7%
after 6 and 4% after 12, where it was 6, 4 and 3% without the filter. Over the first day that makes 4%,
in all 20 starts. With the reports as measured, without the table of usual differences, it is about half
as much. Against the GFS analyses the 500 mb heights are 4% better after 3 hours and everything else
is within 2%. In the ten starts from November the errors at the airports are 6% smaller after 3 hours,
and after that there is no gain that could not be chance. So the live forecasts do not use it.

Neither yardstick is quite independent: the GFS analyses have seen the same airports.
`tests/check_physics.c` checks the formulas for one and two stations, that a correction lasts, also
on a mountainside, that all of it is fed in and no more, and that a wrong barometer is left out.

## Temperature at the airports

A point of the grid stands for a square of 45 km, or of 180 km in Hawaii. An airport is one place in it: in a
valley, by the water, at the edge of a city. So the model is often wrong at an airport in the same way day
after day, and that can be taken off the next forecast. The Weather Service has done so since 1969 and calls
it model output statistics, or MOS. The NGM had its own from 1989 on ([Dallavalle
2015](https://www.weather.gov/media/mdl/AMSGlahnSymp2015_Dallavalle_paper.pdf)).

The live job does this for the temperature 2 m above the ground at 2,835 airports: those of the United States
and Canada, and some of Mexico, Central America, the Caribbean, northern South America and Greenland. The maps
stay as they are. `tools/airports.py` has the four steps:

* **Reading off.** The forecast is taken from the four points around the airport on the finest grid that has
  it, and from the height of the model's ground to that of the airport at 6.5 °C per km.
* **Learning.** For each airport and each three hours of the day the job keeps a regression of the errors on
  the weather that the model forecast there: the wind and where it is from, the moisture, the temperature, how
  much warmer it is than at 850 mb, and how much warmer the model's lowest layer is than the air at 2 m. So a
  valley that the model keeps too warm on calm, clear nights is corrected on such nights and left alone on
  windy ones. It learns from the forecasts from 00 and 12 UTC, twice a day, and an error counts for less the
  older it is, by half after three weeks.
* **The newest reports.** A forecast from the analyses for 00 and 12 UTC is made three to four hours after its
  start. What it got wrong at its third hour is taken off its next hours too, by less and less. The other
  forecasts are made earlier, and for them it is the error in the newest hour that has reports, mostly the
  start itself.
* **Putting it together.** The errors to expect at the airport and at those around it, and the newest errors
  at both, each get a weight by the hours ahead and the time of the day. `tools/learn_airports.py` works out
  these weights, from the starts below.

A corrected forecast is stored once and never changed. Its scores against the airports' reports go into the
track record, from four hours after the start on, because the first three were known when it was made. The
panel on the page shows them.

**What it is worth.** Tried on past starts, made again with today's model: 35 from 28 June to 29 July and 33
from 12 to 28 December 2026. Each was corrected with what had been learned from the days before it, and with
weights from other days. The error (root mean square, °C) at all airports, hour by hour:

| hours after the start | June and July: as it was | corrected | December: as it was | corrected |
|------|------|------|------|------|
| +4 to +12 | 2.65 | 1.56 | 2.60 | 1.65 |
| +13 to +24 | 2.54 | 1.79 | 2.82 | 2.07 |
| +25 to +36 | 2.71 | 1.97 | 2.95 | 2.27 |
| +37 to +48 | 2.74 | 2.07 | 3.08 | 2.41 |

It got better at 99% of the airports in summer and at 93% in December, and in every one of the 68 forecasts.
At some 890 airports it can be set beside the GFS, taken to the airport's height in the same way, and beside
the Weather Service's own MOS for the GFS. Every third hour from +6 to +48:

| | June and July | December | in West Virginia: June and July | December |
|------|------|------|------|------|
| Updated NGM | 2.73 | 2.90 | 2.19 | 2.10 |
| Updated NGM, corrected | 1.87 | 2.13 | 1.66 | 1.83 |
| GFS | 2.37 | 2.71 | 2.37 | 2.25 |
| MOS for the GFS | 1.72 | 1.98 | 1.66 | 1.63 |

So the corrected NGM came closer than the GFS itself in all 67 forecasts that have both, and came near the
MOS, which begins with the better model. In December it gains most at night: the lows were 3.4 °C off before
and 2.2 °C after, the highs 2.3 and 1.9. In summer the highs were 2.8 and 1.8 °C off, and the lows 2.4 and 1.6.
Errors of more than 5 °C became less than half as frequent. It is no cure for
everything: one hour in 40 got worse by more than 2 °C, where one in seven got better by as much.

The weights hold in both seasons. With those from December alone the summer's errors were 1% larger, and the
other way round 1 to 3%. More memory than a month, other terms in the regression, or a model of decision trees
on top gained 1% at most.

Things to know:

* `tools/airport_past.npz` is what the reruns from 6 to 28 December had taught. The live job begins with it
  and goes on from there by itself, in the folder `airports` on the branch `forecast-data`. After a change of
  the model it takes two to three weeks until most of what it knows is about the new version.
* The reports come from the Iowa Environmental Mesonet. If it cannot be reached, the forecast goes out with
  the correction from the errors learned before, and the hours that are missing are made up for later.
* A report more than 25 °C from the forecast is taken for a broken thermometer and left out. In Alaska's
  valleys the model can be 20 °C off in the coldest weather, so the limit is no closer.
* A high here is the highest hourly value from 7 AM to 7 PM local time and a low the lowest from 7 PM to 8 AM.
  The true extremes fall between the hours, and are a little higher and lower.

## Known weaknesses

* The storm of March 1993 comes out too deep in the modern mode, by 12 hPa at 36 h and at 48 h
  against the 1.5 degree analysis. Before the wall at the equator was gone it was 11 and 10 hPa, and 9 hPa at the
  stations near its centre. The original mode does the same, by 3 and 8 hPa. It is not a rule: over 37 lows of the
  15 storms the pressure at the stations near the centre was right on average then.
* Rain still falls in bullseyes, though smaller ones: up to 126 mm at one point of the 45 km grid
  in the 1993 case in the modern mode, where it was 205 mm before its new rain and snow, and 87 mm
  at one of the 91 km grid in the original. I had put them down to Kuo's scheme. That was wrong for
  the modern mode: of the 205 mm the showers made only 28, and the rest was rain on the scale of
  the grid, where rising air, the heat of condensation and still faster rise feed each other. The
  NGM had bullseyes too. Weiss (1987) looked at 46 cases from the first weeks of
  the NGM's new physics, in July and August 1986, in which it badly misjudged how unstable the
  air was. There were rain bullseyes in 14 of them, most of 2 inches or more. In the ten-day
  idealised run over water the wettest point of grid A collects 460 mm in the original mode and
  417 mm in the modern one (with `--layout 5`). On the nests single points reach 800 to 900 mm in
  both: in the original mode in the outer rows where the grids meet, in the modern one south of 5N,
  where its larger 45 km grid now reaches. Before that it had 154 and 332 mm.
* The original mode follows the NGM's documents, but the starting data and the choices
  listed above are this project's own. It shows how a model built to the NGM's description
  behaves, not how the operational NGM would have forecast these cases.
* Sleet and freezing rain are the weak spot of the precipitation types. Their band is often
  only one or two grid points wide, and the two are often taken for each other. The modern
  mode found only 3 of the 86 reports of them in the storm of 1993 and 22 of 104 in that of
  1996. The original mode calls sleet too often: at 9% of the reports of snow alone.
* Steep slopes. Layers that follow the ground make false winds where it is steep, a known
  trait of sigma coordinates. An atmosphere at rest over the real mountains, without
  friction, has winds of 0.7 m/s in the lowest layer after 24 hours in the modern mode
  (root-mean-square over the 45 km grid). The worst place in North America is by the Sierra Nevada,
  with 6 m/s, and the worst of all is in the northern Andes, with 14 m/s.
* There is too much new snow in the modern mode, 11% more than was measured in the 15 storms (10% before the wall
  at the equator was gone) and 89% more in the milder cases that were kept aside (88% before).
* Showers are often in the wrong place in summer in the modern mode. As much rain falls in July and August as at the
  gauges, within 7%, but its correlation with theirs is only 0.47, and 25 mm or more in a day still comes only 0.6 times
  as often. In the Appalachians it rains too little outside the big winter storms: 4.1 mm a day in the cases kept aside,
  where 6.5 were measured, and in the wrong places more often than in earlier versions.
* Only three historical cases have been looked at in full, one of them in summer. The other winter
  storms and summer cases were checked by their errors, their precipitation and its type alone.
  Tropical systems are untested.
* The soil stays as wet as it was at the start for the whole forecast, whatever rains. Without the soil
  of the analysis its wetness is a guess from the air above it.
* Air mass is not conserved exactly in the original mode. Over the two 48-hour storm forecasts the mean
  surface pressure of the hemisphere falls by about 0.1 hPa. In the ten-day wave test it rises by
  1.0 hPa, where the exchange between the grids is the cause. The modern mode keeps the mean pressure
  north of 15N as it was at the start. That puts back the 0.3 hPa that its numerics lose in 48 hours, but it
  also takes out the small changes that are real.
* Do not read much into the tropics. The original mode softens the terrain near its wall at the equator.
  The modern one, whose wall is gone, does so south of 6S, smooths the forecast more there and draws it to
  its start. It also holds the mean state of the tropics as it was at the start. Its errors there, from
  the equator to 20N, are 27 to 38% smaller than in the version with the wall.
* Near the ground it is about 1 °C too warm in winter at the airports of Canada and, but for the afternoons, of
  the West, where it was about half a degree before the model took out what it gets wrong every time. In summer it is
  about 1 °C too warm in the West, again but for the afternoons. The temperatures that the page shows for the airports
  are corrected for this. On summer nights elsewhere it is up to half a degree too
  warm, where it was up to 1.3 °C.
* The lowest layers over warm seas, and over land near them, came out too moist after two days, by up to
  2 g/kg. What the model has learned takes some of that away, but not its cause.
* After two days of a winter storm the pressure over the United States is too low, by 0.6 hPa at the
  airports on average in four storms. In the forecasts from December it is right.

## Later stages

1. Go on improving the modern mode, one change at a time, each measured against the version
   before it. The physics can be mixed with either set of numerics, so its parts can be tried
   one by one. A soil that dries and gets wet comes next.
2. What makes the air near warm seas too moist.
3. Assimilation: the pressure at airports is a first step (see "Pressure from the airports"), and
   the quieter start a second. Wind and temperature from balloons and aircraft come next.
4. The classic four-panel chart. Wind, dew point and the chance of rain at the airports, corrected like the temperature.
5. A longer look at the live track record as it grows, by season and by lead time, and
   verification against rain gauges there too.
6. The fourth-order differencing the NGM was given in late 1990, if a description can be
   found.

## Layout

    src/        the model: ngm_core.c (grids and nesting), ngm_rk.c (the modern numerics),
                ngm_edge.c (the southern edge of the modern mode's outermost grid), ngm_learn.c
                (takes out what the modern mode gets wrong every time, by the table in
                ngm_learned.c), ngm_lw.c (the original numerics), ngm_phys.c (modern physics), ngm_moist.c (how
                it makes rain and snow), ngm_drag.c (the drag of small mountains in it), ngm_ground.c
                (its snow, soil and plants), ngm_phys86.c (original physics), ngm_rad.c (its radiation codes), ngm_ptype.c
                (precipitation type), ngm_init.c (starting states), ngm_terrain.c (the modern
                mode's mountains, coasts, forests and fields), ngm_assim.c (assimilates
                the pressure at airports), ngm_quiet.c (the digital filter over the first hours),
                ngm_diag.c (chart fields), main.c (command line),
                ngm_wasm.c (browser interface), ngm_threads.c (several processor cores in a
                browser), ngm.h, ngm_rows.h (sums on many points at a time)
    tests/      check_physics.c and radiation_tables.h: the original physics against
                published tables, water and energy in the modern rain and snow, the precipitation
                types, the mountains and coasts and the drag of small mountains, the ground, how an
                analysis is read, the assimilation, the quieter start, the steady tropics, the edge
                beyond the equator and what the model has learned (make check)
    web/        the page: index.html, app.js, airports.js (the temperature at an airport), worker.js,
                sw.js, ngm.wasm and ngm-threads.wasm (for several processor cores), basemap.json, demo/
    tools/      fetch_era5.py and fetch_gfs.py (starting data), fetch_obs.py (pressure at
                airports), station_offsets.py and .csv (what they usually differ from the model
                by), live_forecast.py (the three-hourly forecasts, their scores and the published
                site), airports.py (the temperature at the airports and its correction), airports.csv
                (their list), learn_airports.py (learns the correction from past starts and makes
                airport_weights.json and airport_past.npz), live_check.py (the look for a forecast
                that is due), pack_web.py, track.py, ngmrun.py, make_basemap.py, make_terrain.py (builds
                ngm_terrain.c), learn.py (learns what the modern mode gets wrong every time and
                builds ngm_learned.c), wasm_test.mjs (runs the builds for the browser), lw_table82.py
                (checks the original numerics against Phillips's table of wave speeds)
    cases/      starting data, one folder per case
    server.py   the website's server
    .github/workflows/live-forecast.yml    makes and publishes the live forecasts
    .github/workflows/clock.yml            starts them on time

`make wasm` rebuilds the two builds for the browser and needs clang with the wasm32 target and lld.

## Sources and credits

* N. A. Phillips, 1979: The Nested Grid Model. NOAA Technical Report NWS 22. The original
  numerics were written from its finite-difference equations: chapters II and V and
  appendices A to I. Chapters III and IV give the drag, the mixing of momentum, the dry
  adjustment and the first form of the convection.
* J. E. Hoke, N. A. Phillips, G. J. DiMego, J. J. Tuccillo and J. G. Sela, 1989: The
  Regional Analysis and Forecast System of the National Meteorological Center. Weather
  and Forecasting, 4, 323-334. The layers, time steps, smoothing schedule and order of
  steps of the original numerics are the ones it gives for the operational model of
  1 August 1988. Its section 4d is the plan of the original physics.
* The reports it names for the physics. N. A. Phillips, 1981: A simpler way to initiate
  condensation at relative humidities below 100 percent
  ([NMC Office Note 242](https://repository.library.noaa.gov/view/noaa/6535)). N. A.
  Phillips, 1986: Turbulent mixing near the ground for the nested grid model
  ([NMC Office Note 318](https://repository.library.noaa.gov/view/noaa/11492)). R. Davies,
  1982: Documentation of the solar radiation parameterization in the GLAS climate model
  ([NASA TM 83961](https://ntrs.nasa.gov/citations/19820022903)). Harshvardhan and T. G.
  Corsetti, 1984: Longwave radiation parameterization for the UCLA/GLAS GCM
  ([NASA TM 86072](https://ntrs.nasa.gov/citations/19840012903)).
* Two more on the same subjects. J. E. Hoke, 1982: New grid-scale precipitation package in
  the NMC nested grid model
  ([NMC Office Note 251](https://repository.library.noaa.gov/view/noaa/11553)).
  Harshvardhan, 1986: Radiation flux tables for ICRCCM using the GLA GCM radiation codes
  ([NASA TM 89270](https://ntrs.nasa.gov/citations/19870003665)), whose tables `make check`
  uses.
* What NMC changed later and how the model behaved. NWS Western Region Technical
  Attachments [87-44](https://www.weather.gov/media/wrh/online_publications/TAs/ta8744.pdf)
  (the cold bias and its hourly correction),
  [88-14](https://www.weather.gov/media/wrh/online_publications/TAs/ta8814.pdf) (how often
  radiation and convection were worked out) and
  [88-15](https://www.weather.gov/media/wrh/online_publications/TAs/ta8815.pdf) (the global
  model takes over the NGM's convection). PCMDI's
  [documentation of the global model](https://pcmdi.llnl.gov/mips/amip/home/Documentation/29nmc.html)
  (the moisture that starts convection). S. J. Weiss, 1987:
  [An assessment of the NGM four-layer lifted index prognoses of extreme instability](https://origin-east-www-spc.woc.noaa.gov/publications/weiss/ngm4lyr.pdf).
  National Weather Digest, 12, number 2.
* Rain and snow in the modern mode. A. K. Betts, 1986: A new convective adjustment scheme. Part I:
  Observational and theoretical basis. Quarterly Journal of the Royal Meteorological Society, 112,
  677-691. A. K. Betts and M. J. Miller, 1986: Part II: Single column tests. The same journal, 112,
  693-709. Z. I. Janjic, 1994: The step-mountain Eta coordinate model: further developments of the
  convection, viscous sublayer, and turbulence closure schemes. Monthly Weather Review, 122,
  927-945. The numbers are those of NCEP's own version, but for the clouds over low land,
  [module_CU_BMJ](https://www.nco.ncep.noaa.gov/pmb/codes/nwprod/hmon.v3.2.8/sorc/hmon_nmmb.fd/nmmbphys/module_CU_BMJ.f90).
  E. Kessler, 1969: On the distribution and continuity of water substance in atmospheric circulations.
  Meteorological Monographs, 10, number 32 (showers that evaporate; the numbers are those in E. Roeckner
  and others, 1992: Simulation of the present-day climate with the ECHAM model,
  [report 93](https://pure.mpg.de/pubman/item/item_1852612_7) of the Max Planck Institute for
  Meteorology). S. S. Vaidya and S. S. Singh, 2000: Applying the Betts-Miller-Janjic scheme of convection in
  prediction of the Indian monsoon. Weather and Forecasting, 15, 349-356. B. van Leer, 1974: Towards
  the ultimate conservative difference scheme. II. Monotonicity and conservation combined in a
  second-order scheme. Journal of Computational Physics, 14, 361-370 (the drift of the snow). D.
  Bolton, 1980: The computation of equivalent potential temperature. Monthly Weather Review, 108,
  1046-1053.
* Rain and snow gauges: the Global Historical Climatology Network Daily of NOAA's National Centers
  for Environmental Information (Menne and others, 2012; public domain), read from the NOAA Open
  Data Dissemination archive on Amazon S3.
* J.-F. Louis, 1979: A parametric model of vertical eddy fluxes in the atmosphere.
  Boundary-Layer Meteorology, 17, 187-202. H. L. Kuo, 1965: On formation and
  intensification of tropical cyclones through latent heat release by cumulus convection.
  Journal of the Atmospheric Sciences, 22, 40-63.
* NWS Western Region Technical Attachment
  [94-15](https://www.weather.gov/media/wrh/online_publications/TAs/ta9415.pdf), on the
  NGM's terrain. Western Region Technical Attachment 91-31 and Central Region Technical
  Attachment 86-4, on the NGM's grids and the 1991 changes. Western Region Technical
  Attachments 88-14, 90-20 and 91-12, on its time step and the change from second-order to
  fourth-order differencing in late 1990.
* The modern mode's time steps and filter. J. R. Lilly, D. Engwirda, G. Capodaglio, R. L. Higdon
  and M. R. Petersen, 2023: CFL optimized forward-backward Runge-Kutta schemes for the
  shallow-water equations ([arXiv 2306.11821](https://arxiv.org/abs/2306.11821)). Monthly Weather
  Review, 151. G. A. Grell, J. Dudhia and D. R. Stauffer, 1994: A description of the
  fifth-generation Penn State/NCAR Mesoscale Model (MM5), NCAR/TN-398+STR
  ([section 5](https://www2.mmm.ucar.edu/mm5/documents/mm5-desc-pdf/sec5.pdf)).
* The quieter start. P. Lynch and X.-Y. Huang, 1992: Initialization of the HIRLAM model using a digital
  filter. Monthly Weather Review, 120, 1019-1034. P. Lynch and X.-Y. Huang, 1994: Diabatic
  initialization using recursive filters. Tellus A, 46, 583-597. The
  [WRF model](https://www2.mmm.ucar.edu/wrf/users/tutorial/attic/200801/20080118tutorial-wrfdfi.pdf) calls
  the form used here a digital filter launch, and names the second paper for it.
* The steady errors. F. Lott and M. J. Miller, 1997: A new subgrid-scale orographic drag
  parametrization: Its formulation and testing. Quarterly Journal of the Royal Meteorological Society,
  123, 101-127. A. J. Prata, 1996: A new long-wave formula for estimating downward clear-sky radiation
  at the surface. The same journal, 122, 1127-1151. J.-F. Louis, M. Tiedtke and J.-F. Geleyn, 1982: A
  short history of the PBL parameterization at ECMWF. Workshop on Boundary Layer Parameterization,
  ECMWF, 59-79 (the drag in still air). S.-Y. Hong and H.-L. Pan, 1996: Nonlocal boundary layer
  vertical diffusion in a medium-range forecast model. Monthly Weather Review, 124, 2322-2339 (how much
  more easily stable air passes on wind than heat). The map of forests and fields is the roughness
  length in the files of NOAA's Global Forecast System.
* The ground. J. Noilhan and S. Planton, 1989: A simple parameterization of land surface processes for
  meteorological models. Monthly Weather Review, 117, 536-549. J.-F. Geleyn, 1988: Interpolation of wind,
  temperature and humidity values from model levels to the height of measurement. Tellus, 40A, 347-351.
  P. Mascart, J. Noilhan and H. Giordani, 1995: A modified parameterization of flux-profile relationships
  in the surface layer using different roughness length values for heat and momentum. Boundary-Layer
  Meteorology, 72, 331-344. H. Tennekes, 1973: A model for the dynamics of the inversion above a
  convective boundary layer. Journal of the Atmospheric Sciences, 30, 558-567. How the leaves of plants
  open in the light, and the depths of the soil's layers, are those of the land scheme of ERA5.
* The edge beyond the equator and what the model has learned. S. Chapman and R. S. Lindzen, 1970: Atmospheric
  Tides: Thermal and Gravitational. D. Reidel, Dordrecht. C. E. Leith, 1978: Objective methods for weather prediction.
  Annual Review of Fluid Mechanics, 10. C. M. Danforth, E. Kalnay and T. Miyoshi, 2007: Estimating and
  correcting global weather model error. Monthly Weather Review, 135, 281-299. K. Bhargava, E. Kalnay, J. A. Carton and
  F. Yang, 2018: Estimation of systematic errors in the GFS using analysis increments. Journal of Geophysical
  Research: Atmospheres ([10.1002/2017JD027423](https://doi.org/10.1002/2017JD027423)).
* C. Jablonowski and D. L. Williamson, 2006: A baroclinic instability test case for
  atmospheric model dynamical cores. Quarterly Journal of the Royal Meteorological
  Society, 132, 2943-2975.
* Precipitation type. M. E. Baldwin and S. P. Contorno, 1993, in the preprints of the 13th
  Conference on Weather Analysis and Forecasting. M. Baldwin, R. Treadon and S. Contorno,
  1994: Precipitation type prediction using a decision tree approach with NMC's mesoscale
  Eta model. Preprints, 10th Conference on Numerical Weather Prediction, Portland, American
  Meteorological Society, 30-31. The steps and numbers are those of subroutine CALWXT in
  [NCEP's post-processor](https://dtcenter.ucar.edu/GMTB/v7.0.0/sci_doc/calpreciptype_8f90_source.html),
  which also has the later revision and Ramer's method. The others compared: J. Ramer, 1993,
  5th International Conference on Aviation Weather Systems, 227-230. P. Bourgouin, 2000: A
  method to determine precipitation types. Weather and Forecasting, 15, 583-592.
  [Birk and others, 2021](https://repository.library.noaa.gov/view/noaa/60066), Weather and
  Forecasting, 36, 425-438.
* Pressure at airports: METAR reports from the archive of the
  [Iowa Environmental Mesonet](https://mesonet.agron.iastate.edu/) at Iowa State University. That the
  NGM's analysis was a regional optimum interpolation comes from NWS Central Region Technical Attachment
  [86-4](https://repository.library.noaa.gov/view/noaa/33729/noaa_33729_DS1.pdf).
* Weather station reports: NOAA's Integrated Surface Database (public domain), read from the
  NOAA Open Data Dissemination archive on Amazon S3.
* Starting data: ERA5 (Hersbach et al., 2020), Copernicus Climate Change Service, read
  from the WeatherBench 2 archive (Rasp et al., 2024). Contains modified Copernicus
  Climate Change Service information.
* Live starting data: the Global Forecast System analysis of NOAA's National Centers for
  Environmental Prediction (public domain), read from the NOAA Open Data Dissemination
  archive on Amazon S3, with NOMADS as the fallback.
* Coastlines and borders: Natural Earth (public domain).
