# NGM re-creation

A working re-creation of the Nested Grid Model (NGM), the regional forecast model the
U.S. National Weather Service ran from 1985 into the 2000s. It is a new, compact
implementation of the same kind of model, written from the published descriptions. It is
not a port of the original Fortran and it will not reproduce the original's numbers.

* about 3,400 lines of C with no dependencies beyond the C library
* two sets of numerics to choose between: a modern scheme, which is the default and what
  the live forecasts use, and the NGM's own two-step Lax-Wendroff scheme on its staggered
  grid, written from the model's 1979 technical report and set up like the operational
  model of 1988
* a 48-hour forecast on the 1985 three-grid set-up takes about 40 s on one 2.3 GHz core
  (22 s on four cores), and about a minute inside a web browser as WebAssembly; the
  original numerics take about 1.3 times as long
* a small website that starts runs and draws the charts, with or without a server
* starts from real weather: any date from 1959 to 2021, taken from the ERA5 reanalysis,
  or today's weather, taken from NOAA's GFS analysis
* makes a live 48-hour forecast twice a day on GitHub Actions, publishes it with GitHub
  Pages, and keeps a track record of how each forecast turned out

## Quick start

    make                    # builds ./ngm  (any C compiler)
    python3 server.py       # then open http://127.0.0.1:8080

The package ships with one case, the "Storm of the Century" of 12 to 14 March 1993, so
this works with no downloads and nothing beyond Python's standard library.

`make omp` builds the same program using all cores.

## The website

`server.py` serves the page in `web/`, runs the model on your machine when you press
Run, and streams the charts back as the forecast advances. "Another date" downloads the
analyses for a new start time (about 5 s) and adds it to the list.

    python3 server.py --host 0.0.0.0 --port 8080     # reachable from other machines

Anyone who can reach the server can start runs and trigger downloads. It allows two runs
at a time, validates every input and never passes text to a shell, but it has no login.
Keep it on localhost, or put it behind your own reverse proxy and login before exposing
it to the internet.

The same `web/` folder also works as a plain static site with no server at all: the page
then runs the model inside the browser tab from `web/ngm.wasm`, using the cases packed in
`web/demo/`. Copy the folder to any static host. To add a case to the static copy:

    python3 tools/pack_web.py cases/superstorm93 --id superstorm93 \
        --name "Storm of the Century" --watch=24,48,-98,-62

`pack_web.py` packs the verifying analyses twice, once as each set of numerics holds
them, because the original numerics have their own layers and nest positions. For a case
without the second set, the page compares an original-numerics forecast with the modern
set and says so under the scores: its 500 mb error then reads about 10 m too high.

## Other dates

    pip install numpy numcodecs
    python3 tools/fetch_era5.py 1996-01-06T12 --hours 48 --out cases/blizzard96 \
        --name "Blizzard of 1996"

This reads ERA5 on a 1.5 degree grid and 13 pressure levels from the public WeatherBench 2
archive (Google Cloud Storage, no account needed) and writes the starting analysis plus
the analyses the forecast is later scored against. Dates run from 2 January 1959 to the
end of 2021, at 00, 06, 12 and 18 UTC.

## Today's weather

    pip install numpy eccodes
    python3 tools/fetch_gfs.py latest --out cases/today --name "Today"
    ./ngm --case cases/today --out runs/today --hours 48

This reads the newest GFS analysis, which NOAA publishes every six hours about three and
a half hours after its nominal time, on a 1 degree grid and the same 13 pressure levels
as the ERA5 cases. Only the fields the model needs are downloaded, about 5 MB. A time
such as `2026-12-01T12` works in place of `latest` (the archive goes back to 2021), and
`--hours 48` also fetches the later analyses to score a past forecast against. The case
shows up in the website's list like any other.

The model covers the whole northern hemisphere, with a wall at the equator, so it needs
nothing from outside during the run. Only the starting state comes from GFS; the
forecast after that is the model's own.

## Live forecasts

`.github/workflows/live-forecast.yml` runs the model on GitHub's machines twice a day,
from the 00 and 12 UTC analyses, which are out at about 03:30 and 15:30 UTC. The job
looks for a new analysis every hour, because GitHub often starts scheduled jobs late.
An hour with nothing new stops after a few seconds. The first pass that finds a new
analysis takes about two minutes, and none of it costs anything for a public
repository. That pass

1. fetches the newest GFS analysis and runs the 48-hour forecast from it;
2. scores every stored forecast whose hours have passed against the GFS analyses for
   those times, and adds the scores to the track record;
3. keeps the six newest forecasts in full (three days) and drops older ones, whose
   scores stay in the record;
4. publishes the page with the forecasts to GitHub Pages.

The page then opens on the latest forecast, at the chart nearest to the present. Earlier
forecasts stay in the list with their scores and error maps, and "Live track record"
shows the average error at each lead time over every forecast scored so far. A forecast
is stored once and never recomputed, so the record shows what the model said at the
time, whatever is changed in the model later.

To switch it on, once: in the repository on GitHub open **Settings**, then **Pages** in
the left-hand list, and under "Build and deployment" set **Source** to **GitHub
Actions**. The next run publishes the site at `https://<user>.github.io/<repository>/`.
To start a run by hand, open the **Actions** tab, choose **Live forecast** and press
**Run workflow**.

Things to know:

* The forecasts and the track record live on a branch called `forecast-data`, as a single
  commit that is replaced on every run, so the repository does not grow. Deleting that
  branch erases the track record.
* GitHub starts scheduled jobs late when it is busy, sometimes by hours, and now and
  then skips one. That is why the job looks every hour: a forecast appears with the
  first pass that GitHub starts after the analysis is out, and a start that was missed
  altogether is filled in by the next run. For a forecast right away, use **Run
  workflow**.
* GitHub pauses the schedule of a repository that sees no activity for 60 days. The job
  renews itself on every run to prevent that. If it is ever paused all the same, GitHub
  sends an email, and the **Enable workflow** button on the Actions tab restarts it.
* Scores are against the GFS analysis, on a 1 degree grid, over the innermost grid north
  of 20N. That is a fair test of the large-scale pattern, not of local weather.

The same thing runs on any machine, and the result is a folder any static host can serve:

    python3 tools/live_forecast.py --data live-data --site site
    python3 -m http.server -d site 8080

## Command line

    ./ngm --case cases/superstorm93 --out runs/demo --hours 48
    ./ngm --case cases/superstorm93 --out runs/orig --hours 48 --numerics original
    ./ngm --ideal wave --out runs/wave --hours 240 --every 6     # dry baroclinic wave test
    ./ngm --ideal moist --out runs/moist --hours 240             # the same on a water planet
    ./ngm --help

`--layout 2` (default) is the 1985 set-up with grids A, B and C. `--layout 3` is the
two-grid set-up used from August 1991 (about 110 s for 48 h on one core). `--layout 0`
and `1` drop the inner grids. `--numerics original` runs the NGM's own numerics in place
of the modern ones (see "The two sets of numerics" below) and takes about 1.3 times as
long; the website has the same choice under "Numerics". The output directory must exist. Output is `meta.json`,
one `f_HHH.bin` frame per output time (16 chart fields on every grid, float32),
`a_HHH.bin` with the verifying analysis on the same grids, and `scores.csv`.
`tools/ngmrun.py` reads these in Python and `tools/track.py runs/demo` prints the track
of the deepest low against the analysis.

## What is the same as the NGM

* hydrostatic primitive equations in sigma coordinates, with surface pressure,
  potential temperature, wind and specific humidity as the forecast variables
* 16 layers, thin near the ground and near the top (with the original numerics, the
  operational model's own sixteen thicknesses)
* polar stereographic grids true at 60N with 105W pointing down; a hemispheric grid A
  (363 km), grid B (182 km) and grid C (91 km) over North America, each nested 2:1 with
  the time step halved, and with two-way interaction (the fine grid gets its boundary from
  the coarse one and overwrites the coarse grid's interior)
* a symmetry wall at the equator, with the starting data made symmetric in the tropics
* physics of the NGM's kind: bulk surface fluxes, vertical mixing by K-theory, dry
  convective adjustment, Kuo-type moist convection driven by moisture convergence,
  grid-scale rain when humidity passes 90% with evaporation of falling rain
* the 1991 change to two grids (hemispheric 182 km plus a large 91 km grid) is available
* with `--numerics original`, the NGM's own numerics as it ran from 1985 to late 1990: the
  two-step Lax-Wendroff scheme on the Eliassen staggered grid, time steps of 300, 150 and
  75 s on grids A, B and C, the NGM's way of joining the grids and of closing the
  equator, and its smoothing of the nested grids every half hour

## What is different

* Numerics, unless you ask for the original. By default the model uses fourth-order
  centred differences on an unstaggered grid with four-stage Runge-Kutta time stepping
  and a fourth-order filter. The NGM's own scheme is the other choice. The next section
  describes both, says what in the original mode follows the NGM's documents and what is
  still this project's own, and compares them.
* Radiation is a simple scheme: solar heating by sun angle and diagnosed cloud, and a
  temperature-dependent cooling rate, not the NGM's package.
* Starting data. The NGM started from the Regional Analysis and Forecast System. This
  code starts from ERA5, a modern reanalysis, or from today's GFS analysis, so it begins
  from a better picture of the atmosphere than the operational model had. There is no
  initialization (balancing) step.
* Grid sizes and positions are approximate, because I could not find the exact
  operational grid corners. The nested grids sit 726 km east of a placement centred on
  105W, so that East Coast storms stay inside the fine grid.
* Terrain comes from the analysis (1.5 degree for ERA5, 1 degree for GFS), which is coarse
  for a 91 km grid.

## The two sets of numerics

"Numerics" means how the equations are stepped forward on the grid. The physics (rain,
convection, surface fluxes, radiation) and the starting data are the same whichever is
chosen.

**Modern** (`--numerics modern`, the default, and what the live forecasts use): all
variables at the same points, fourth-order centred differences, four-stage Runge-Kutta
time stepping with 480, 240 and 120 s steps on grids A, B and C, and a fourth-order
filter at every step.

**Original** (`--numerics original`): the NGM's own scheme, written from the
finite-difference equations in Phillips (1979) and set up the way Hoke et al. (1989)
describe the operational model of 1988. Winds and mass variables sit at different points
(the Eliassen staggered grid), each step is a two-step Lax-Wendroff "double step" with
300, 150 and 75 s steps, and a smoothing pass on the nested grids every half hour takes
the place of diffusion. The original mode also has the NGM's own sixteen layers and its
own way of joining the grids, which puts its nests a little to one side of the modern
mode's, as described below.

### What the original mode takes from the two documents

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

### What is still mine and not the NGM's

The documents settle the numerics. These things remain my own choices or this project's
own parts, and the original mode should be read with them in mind:

1. **The physics is this project's, not the NGM's.** Convection, rain, radiation and the
   surface and mixing coefficients are the same package the modern mode uses, built to
   resemble the NGM's but not copied from the 1979 report or from the 1986 package the
   paper describes (which, for one, made grid-scale rain at 95% humidity where this one
   uses 90%). The friction above uses this package's coefficients and solves the mixing
   implicitly, where the NGM's was explicit, and the mixing of heat and moisture is
   applied with the rest of the physics after the step, not inside it.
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
   grid C used finer terrain than grids A and B.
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

Things the faithful version does worse than my first version did, measured:

* **Air mass with nests.** Exchanging values by interpolation does not conserve mass. In
  the ten-day wave test the hemisphere gains 1.0 hPa of mean surface pressure (first
  version: 0.2; modern numerics: a loss of 2.0), and pressure near the pole on the nests
  rises by 2 hPa in five days. Grid A run by itself conserves mass to 0.01 hPa in ten
  days. In the 48-hour storm forecasts the hemisphere loses 0.1 to 0.2 hPa (modern
  numerics: 0.5).
* **Grid A is not smoothed at all**, as in the NGM. Forty-eight-hour forecasts are clean.
  In the ten-day run with all physics a grid-scale tropical vortex of 947 hPa formed on
  grid A near 19N on day 5; the run stayed stable, with surface winds under 30 m/s on
  day 10. `--smooth-outer 1` smooths grid A like the nests, which is far too much for
  long runs (see the wave test below).
* **500 mb heights in the 1993 case.** The error is 5 m larger at 24 h and 10 m larger at
  48 h than in the first version (27 and 32 m; the modern mode has 23 and 31 m).

### What the comparison shows

Both numerics were run on the two storms below and on the standard idealised wave. The
storm tables are in the next section. In short:

* **The original numerics forecast the two storms about as well as the modern ones.**
  Sea-level pressure errors are within 0.2 hPa of the modern mode's at five of the eight
  lead times and 0.4 to 0.7 hPa larger at three, all in 1993. 500 mb height errors are
  within 4 m of the modern mode's at all eight, larger at four and smaller at four. Two
  cases cannot say which is better.
* **Bringing the mode in line with the documents changed the forecasts little.** Against
  my first version, sea-level pressure errors moved by 0.4 hPa or less either way, and
  500 mb height errors by 2 m or less apart from the two 1993 values above.
* **They do not cure the storms that come out too deep.** The original mode's storm
  centres at 36 and 48 h are 6 to 12 hPa deeper than the analysis, the modern mode's 8 to
  12 hPa. Its rain maxima are a little lighter (130 against 140 mm in 1993; 75 against
  84 mm around the 1996 storm). So numerical damping is not what makes mature storms too
  deep. The cause is somewhere the two modes share: the physics, the starting data or
  the coarse analysis the storms are measured against.
* **The two modes damp short waves about equally on the nests.** Per three hours on grid
  C, the modern filter takes 77% off a wave four grid lengths long and 12% off one eight
  grid lengths long; the half-hourly smoothing of 1988 takes 82% and 12%. The
  three-hourly smoothing of 1979 took 25% and 2% (`tools/lw_table82.py` prints the full
  table). With the 1979 schedule the 1993 forecast scores the same to within 0.2 hPa and
  2 m.
* **On the coarse hemispheric grid, the amount of smoothing decides how fast a wave
  grows.** In the dry baroclinic wave test (`--ideal wave`), lowest surface pressure on
  grid A, hPa:

  | run | day 8 | day 9 | day 10 |
  |------|------|------|------|
  | modern | 990.6 | 988.1 | 981.8 |
  | original | 980.9 | 959.5 | 944.6 |
  | original, grid A smoothed too (`--smooth-outer 1`) | 999.2 | 998.8 | 997.8 |
  | original, grid A alone (`--layout 0`) | 986.8 | 971.3 | 947.6 |
  | modern, grid A alone (`--layout 0`) | 991.1 | 985.5 | 976.1 |
  | modern, grid A alone, filter a quarter as strong (`--k4 0.001`) | 980.5 | 965.0 | 943.1 |

  The published solutions on fine grids deepen faster than the modern rows (Jablonowski
  and Williamson, 2006, draw their day-9 chart on a scale that starts at 940 hPa, and
  note that coarse grids miss the strength of the lows). The original mode, whose grid A
  has no smoothing, comes closest. Smoothing grid A every half hour all but stops the
  wave, a likely reason the NGM kept its smoothing to the nests. The weaker modern
  filter is not tested on real cases and is not the default.

The original mode costs about 1.3 times as much computing as the modern one, because of
its shorter time step. Left without its smoothing (`--smooth 0`) it stays stable in the 48-hour storm forecasts and
in the ten-day wave test, but the nests grow rough: two-grid-length ripples in sea-level
pressure on grid C are twice as large at 48 h in the 1993 case (0.33 against 0.15 hPa)
and several times as large in the quiet first week of the wave test. My first version
filled with noise within two days without its smoothing; this one does not.

## How well it does

Tested on two real storms and on the standard idealised test, with both sets of
numerics. Errors are root-mean-square over grid C against ERA5 on the same grid, given as
modern / original. "No change" is the error of assuming the starting weather stays put.
The original mode is scored on its own grid C, which is shifted by 136 km in each grid
direction from the modern mode's. There the no-change errors are up to 0.2 hPa and 4 m smaller than the ones shown, and the
analysed storm centre reads up to 0.7 hPa differently.

Storm of the Century, from 12 UTC 12 March 1993:

| lead | sea-level pressure error, hPa (no change) | 500 mb height error, m (no change) | storm centre, modern | storm centre, original | storm centre, ERA5 1.5 degree |
|------|------|------|------|------|------|
| 12 h | 2.2 / 2.1 (5.5) | 12 / 13 (39) | 990.8 hPa, 29.0N 88.4W | 991.3 hPa, 28.8N 88.9W | 994.2 hPa, 28.4N 88.7W |
| 24 h | 2.7 / 3.4 (11.6) | 23 / 27 (88) | 978.9 hPa, 33.5N 82.4W | 982.4 hPa, 32.4N 82.5W | 976.5 hPa, 32.9N 82.8W |
| 36 h | 3.8 / 4.2 (16.1) | 24 / 21 (125) | 958.1 hPa, 38.9N 76.4W | 959.6 hPa, 37.8N 76.6W | 965.9 hPa, 38.9N 76.4W |
| 48 h | 4.6 / 5.2 (17.2) | 31 / 32 (150) | 955.3 hPa, 43.1N 70.8W | 955.7 hPa, 42.6N 70.6W | 967.2 hPa, 44.9N 69.0W |

Blizzard of 1996, from 12 UTC 6 January 1996:

| lead | sea-level pressure error, hPa (no change) | 500 mb height error, m (no change) | storm centre, modern | storm centre, original | storm centre, ERA5 1.5 degree |
|------|------|------|------|------|------|
| 12 h | 2.6 / 2.6 (5.1) | 11 / 12 (56) | 1011.6 hPa, 31.9N 86.6W | 1011.3 hPa, 26.4N 87.5W | 1011.9 hPa, 30.0N 87.3W |
| 24 h | 3.9 / 3.9 (9.8) | 18 / 16 (96) | 1002.9 hPa, 34.5N 81.0W | 1003.7 hPa, 34.0N 80.8W | 1004.8 hPa, 32.6N 82.0W |
| 36 h | 5.2 / 5.0 (13.3) | 32 / 29 (119) | 984.8 hPa, 37.2N 74.5W | 986.9 hPa, 36.7N 74.3W | 993.4 hPa, 37.2N 74.5W |
| 48 h | 5.3 / 5.5 (15.7) | 31 / 28 (124) | 979.4 hPa, 38.7N 72.3W | 977.3 hPa, 38.5N 72.9W | 989.3 hPa, 39.0N 73.1W |

Forecasts from GFS analyses are scored the same way against later GFS analyses. In a
rehearsal of the live system, seven forecasts started between 12 UTC 30 November and
12 UTC 3 December 2026 averaged a sea-level pressure error of 2.4 hPa at 12 h (no
change: 5.1) and, for the four that had reached it, 3.6 hPa at 48 h (no change: 9.3).
Those were quiet early-winter days, not storms. The running average of the live
forecasts is on the site under "Live track record".

The Jablonowski-Williamson baroclinic wave test develops in both modes (`--ideal wave`),
more slowly than in the published fine-grid solutions (see the table in the section
above). With the modern numerics an unperturbed jet stays steady for ten days. Ten-day
runs with all physics stay stable in both modes, an atmosphere at rest over a 3000 m
mountain stays at rest in both (surface winds under 0.2 m/s after 48 h), and the
WebAssembly build agrees with the native one in both, with storm centres within 0.1 hPa
after 48 hours.

## Known weaknesses

* Mature storms come out about 6 to 12 hPa deeper than the 1.5 degree analysis at 36 to
  48 h, and slightly slow. Both sets of numerics do this to about the same degree, so it
  is not a matter of numerical damping. Part of the gap is the coarse analysis smoothing
  the centre of a tight low, part is the model. I have not yet checked against station
  pressures.
* Precipitation forms bullseyes that are too heavy (140 mm maxima in the 1993 case, 130 mm
  with the original numerics), a known trait of Kuo-type convection. In the ten-day
  idealised run over water the wettest grid point collects about 970 mm with the original
  numerics and 770 mm with the modern ones.
* The original numerics now follow the NGM's documents, but the physics, the starting
  data and a few remaining choices are this project's own, as listed above. They show how
  the NGM's scheme behaves in this model, not how the operational NGM would have forecast
  these storms.
* Only two historical cases have been run, and the live forecasts have only just begun.
  Summer convection, tropical systems and mountain weather are untested.
* Air mass is not conserved exactly. Over the two 48-hour storm forecasts the mean
  surface pressure of the hemisphere falls by about 0.5 hPa with the modern numerics and
  by 0.1 to 0.2 hPa with the original. In the ten-day wave test it falls by 2.0 hPa with
  the modern numerics and rises by 1.0 hPa with the original, where the exchange between
  the grids is the cause.
* Near the equator the model is deliberately damped (softened terrain and, with the
  modern numerics, extra smoothing south of 12N) to keep the symmetry wall quiet. Do not
  read anything into the tropics.

## Later stages

1. Add the fourth-order differencing the NGM was given in late 1990, if a description
   can be found, and bring the physics closer to the NGM's own package as Phillips (1979)
   and Hoke et al. (1989) describe it. Then start improving on the original with modern
   knowledge, one change at a time, measured against it.
2. Find out why mature storms come out too deep, now that the numerics are ruled out,
   and try the weaker filter on real cases. Fuller radiation, a soil model and finer
   terrain.
3. A balancing step for the starting data.
4. The classic four-panel chart, station meteograms and model output statistics.
5. Verification against station observations, and a longer look at the live track record
   as it grows: by season, by lead time and against the GFS forecast itself.

## Layout

    src/        the model: ngm_core.c (grids, modern numerics, nesting), ngm_lw.c (the
                original numerics), ngm_phys.c (physics), ngm_init.c (starting states),
                ngm_diag.c (chart fields), main.c (command line), ngm_wasm.c (browser
                interface), ngm.h
    web/        the page: index.html, app.js, worker.js, ngm.wasm, basemap.json, demo/
    tools/      fetch_era5.py and fetch_gfs.py (starting data), live_forecast.py (the
                twice-daily forecast, its scores and the published site), live_check.py
                (the hourly look for a new analysis), pack_web.py,
                track.py, ngmrun.py, make_basemap.py, wasm_test.mjs, lw_table82.py (checks
                the original numerics against Phillips's table of wave speeds)
    cases/      starting data, one folder per case
    server.py   the website's server
    .github/workflows/live-forecast.yml    the schedule for the live forecasts

`make wasm` rebuilds `web/ngm.wasm` and needs clang with the wasm32 target and lld.

## Sources and credits

* N. A. Phillips, 1979: The Nested Grid Model. NOAA Technical Report NWS 22. The original
  numerics were written from its finite-difference equations: chapters II and V and
  appendices A to I.
* J. E. Hoke, N. A. Phillips, G. J. DiMego, J. J. Tuccillo and J. G. Sela, 1989: The
  Regional Analysis and Forecast System of the National Meteorological Center. Weather
  and Forecasting, 4, 323-334. The layers, time steps, smoothing schedule and order of
  steps of the original numerics are the ones it gives for the operational model of
  1 August 1988.
* NWS Western Region Technical Attachment 91-31 and Central Region Technical Attachment
  86-4, on the NGM's grids and the 1991 changes. Western Region Technical Attachments
  88-14, 90-20 and 91-12, on its time step and the change from second-order to
  fourth-order differencing in late 1990.
* C. Jablonowski and D. L. Williamson, 2006: A baroclinic instability test case for
  atmospheric model dynamical cores. Quarterly Journal of the Royal Meteorological
  Society, 132, 2943-2975.
* Starting data: ERA5 (Hersbach et al., 2020), Copernicus Climate Change Service, read
  from the WeatherBench 2 archive (Rasp et al., 2024). Contains modified Copernicus
  Climate Change Service information.
* Live starting data: the Global Forecast System analysis of NOAA's National Centers for
  Environmental Prediction (public domain), read from the NOAA Open Data Dissemination
  archive on Amazon S3, with NOMADS as the fallback.
* Coastlines and borders: Natural Earth (public domain).
