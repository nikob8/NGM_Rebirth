# NGM re-creation

A working re-creation of the Nested Grid Model (NGM), the regional forecast model the
U.S. National Weather Service ran from 1985 into the 2000s. It is a new, compact
implementation of the same kind of model, written from the published descriptions. It is
not a port of the original Fortran and it will not reproduce the original's numbers.

* about 3,300 lines of C with no dependencies beyond the C library
* two sets of numerics to choose between: a modern scheme, which is the default and what
  the live forecasts use, and the NGM's own two-step Lax-Wendroff scheme on its staggered
  grid with its three-hourly smoothing
* a 48-hour forecast on the 1985 three-grid set-up takes about 40 s on one 2.3 GHz core
  (22 s on four cores), and about a minute inside a web browser as WebAssembly; the
  original numerics take about 1.7 times as long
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
of the modern ones (see "The two sets of numerics" below) and takes about 1.7 times as
long; the website has the same choice under "Numerics". The output directory must exist. Output is `meta.json`,
one `f_HHH.bin` frame per output time (16 chart fields on every grid, float32),
`a_HHH.bin` with the verifying analysis on the same grids, and `scores.csv`.
`tools/ngmrun.py` reads these in Python and `tools/track.py runs/demo` prints the track
of the deepest low against the analysis.

## What is the same as the NGM

* hydrostatic primitive equations in sigma coordinates, with surface pressure,
  potential temperature, wind and specific humidity as the forecast variables
* 16 layers, thin near the ground and near the top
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
  75 s on grids A, B and C, and the NGM's smoothing every three hours on the nested grids

## What is different

* Numerics, unless you ask for the original. By default the model uses fourth-order
  centred differences on an unstaggered grid with four-stage Runge-Kutta time stepping
  and a fourth-order filter. The NGM's own scheme is the other choice. The next section
  describes both, says where the original mode is my reconstruction and not the published
  scheme, and compares them.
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
convection, surface fluxes, radiation), the grids, the layers and the starting data are
the same whichever is chosen.

**Modern** (`--numerics modern`, the default, and what the live forecasts use): all
variables at the same points, fourth-order centred differences, four-stage Runge-Kutta
time stepping with 480, 240 and 120 s steps on grids A, B and C, and a fourth-order
filter at every step.

**Original** (`--numerics original`): the NGM's own scheme, built from the description
in Phillips (1979). Winds and mass variables sit at different points (the Eliassen
staggered grid), each step is a two-step Lax-Wendroff "double step" with 300, 150 and
75 s steps, and a smoothing pass every three hours takes the place of diffusion.

### What the original mode takes from the sources

From Phillips (1979), chapters I, II, V and VIII:

* The staggered grid. Surface pressure, potential temperature and moisture share one set
  of points, the two wind components sit at the midpoints of the sides between them, and
  the half-step values sit at the box centres and at the opposite wind points.
* The double step. A half step in advective form, starting from the average of the four
  surrounding points, with advection differenced across the box and with the pressure
  force, the divergence and the Coriolis force needing no averaging. Then a full step in
  flux form with everything on the right-hand side taken from the half-step values.
* No horizontal diffusion in the equations. The only horizontal smoothing is the filter
  of chapter V every three hours, applied to wind, potential temperature and moisture and
  not to surface pressure. One pass removes two-grid-length waves completely, takes 56%
  off a wave three grid lengths long and 25% off one four grid lengths long, and leaves
  more than 95% of anything longer than 6.4 grid lengths.
* The symmetry condition at the equator. Surface drag and the vertical mixing of momentum
  act on the winds at their own points.

From NWS Western Region Technical Attachments 88-14, 90-20 and 91-12: the operational
time steps (75 s on grid C, doubling outwards), and that the NGM used second-order
differences from 1985 until late 1990, when fourth-order differencing went in. The
original mode is the second-order model of 1985 to 1990.

Two checks against the report's own numbers, both run by `python3 tools/lw_table82.py`:
the scheme as coded reproduces all eighteen entries of Phillips's table 8.2 (the speed of
advected waves and of gravity waves, by wavelength) to three decimals, and it goes
unstable where the report says it should, at a gravity-wave Courant number of 0.71.

### Where the sources left gaps

I could read chapters I, II, V and VIII of the 1979 report, about its first 52 pages. I
could not get its appendices A to I, which hold the exact finite-difference operators,
the equator condition and the interpolation between grids, and I could not get a copy of
Hoke et al. (1989), the description of the operational model. The 1979 report is also a
research version, six years before the NGM went into service. So everything in this list
is my choice, made to fit what the text does say, and none of it should be read as "what
the NGM did":

1. **Smoothing the hemispheric grid.** The 1979 report smooths grids B and C only, and
   says of grid A that "the special programming necessary to smooth grid A with its
   roughly circular computational boundary has not been done". I do not know whether the
   operational model smoothed grid A. Here it is smoothed like the others by default,
   because without it grid-scale noise builds up on grid A: little in 48 hours, but in a
   ten-day run with all physics single points in the subtropics reached surface winds
   above 100 m/s after a week. `--smooth-outer 0` gives the 1979 state.
2. **Vertical differences.** Centred differences between layers, in flux form in the
   full step. The report's vertical operators are in the appendices.
3. **The pressure force.** This code's own form, written as a departure from a reference
   atmosphere so that air at rest over mountains stays at rest. The NGM's form is in the
   appendices.
4. **The map factor in the fluxes.** The full step conserves mass per unit map area, and
   the mass carried by a wind point is the mean of its two neighbours, which keeps a
   uniform wind uniform.
5. **Averages over mountains.** The report's half step starts from plain four-point
   averages. Here the averages of surface pressure and potential temperature are taken
   about the reference atmosphere, again so that a resting atmosphere stays at rest. Over
   level ground the two are the same.
6. **What is smoothed.** Potential temperature is smoothed as its departure from the
   reference atmosphere, so that smoothing along sloping sigma surfaces does not mix air
   up and down the mountains. The report's special formula for the rows next to a grid's
   edge was not legible in the scan; those rows take their values from the coarser grid
   here, or from the mirror rule at the equator, so it is not needed.
7. **Between the grids.** Winds for a nest's edge come from the coarser grid by cubic
   interpolation, the nest's values go back to the coarse grid as weighted averages of
   the nest points around each coarse point, the two outermost rows of a nest are
   prescribed and interpolated in time, and the coarse grid steps before the fine one.
   The report steps the fine grid first, and its interpolation formulas are in the
   appendices. (`--nest-relax 1` adds the five nudged rows the modern numerics use inside
   a nest's edge; it made the 1993 forecast worse, so it is off.)
8. **The equator.** The same mirror rule as the modern numerics, extended to the
   staggered winds. The report's is in appendix I. The extra smoothing that the modern
   numerics apply south of 12N is not applied in the original mode.
9. **Physics.** The report puts the turbulent terms inside the half and full steps. Here
   the physics is applied once after each step, as in the modern numerics, with the
   exchange coefficients worked out at the mass points and averaged to the wind points.
10. **Starting winds** are read from the analysis directly at the staggered points.
11. **Layers and time step.** Sixteen layers and the operational time steps, not the ten
    layers and 450 s step of the report's own experiments.

### What the comparison shows

Both numerics were run on the two storms below and on the standard idealised wave. The
storm tables are in the next section. In short:

* **The original numerics forecast the two storms about as well as the modern ones.**
  Sea-level pressure errors are 0.2 to 0.5 hPa larger at seven of the eight lead times
  and 0.2 smaller at one; 500 mb height errors at 36 and 48 h are smaller, 21 to 27 m
  against 24 to 32 m. Two cases cannot say which is better.
* **They do not cure the storms that come out too deep.** The original mode's storm
  centres at 36 and 48 h are 1 to 4 hPa deeper still than the modern mode's, and its rain
  maxima are heavier (163 against 140 mm in 1993; 104 against 84 mm around the 1996
  storm). So a lack of damping in the modern numerics is not what makes mature storms
  too deep. The cause is somewhere the two modes share: the physics, the starting data
  or the coarse analysis the storms are measured against.
* **The modern numerics are not the less damping of the two.** That is what this page
  used to say, and the measurements do not support it. Per three hours on grid C, the
  modern filter takes 77% off a wave four grid lengths long and 12% off one eight grid
  lengths long; the original smoothing takes 25% and 2% (`tools/lw_table82.py` prints the
  full table). The original scheme is the harder of the two only on fast gravity waves,
  which the Lax-Wendroff step damps by itself.
* **On the coarse hemispheric grid, the amount of smoothing decides how fast a wave
  grows.** In the dry baroclinic wave test (`--ideal wave`), lowest surface pressure on
  grid A, hPa:

  | run | day 8 | day 9 | day 10 |
  |------|------|------|------|
  | modern | 990.6 | 988.1 | 981.8 |
  | original | 991.2 | 984.1 | 969.6 |
  | original, grid A not smoothed (`--smooth-outer 0`) | 985.4 | 965.1 | 942.3 |
  | modern, grid A alone (`--layout 0`) | 991.1 | 985.5 | 976.1 |
  | modern, grid A alone, filter a quarter as strong (`--k4 0.001`) | 980.5 | 965.0 | 943.1 |

  The published solutions on fine grids deepen faster than any of these (Jablonowski and
  Williamson, 2006, draw their day-9 chart on a scale that starts at 940 hPa, and note
  that coarse grids miss the strength of the lows). The weaker filter is not tested on
  real cases and is not the default.

The original mode costs about 1.7 times as much computing as the modern one, because of
its shorter time step. Left without its smoothing (`--smooth 0`) it fills with
two-grid-length noise within two days: the smoothing is part of the scheme, not an
extra.

## How well it does

Tested on two real storms and on the standard idealised test, with both sets of
numerics. Errors are root-mean-square over grid C against ERA5 on the same grid, given as
modern / original. "No change" is the error of assuming the starting weather stays put.

Storm of the Century, from 12 UTC 12 March 1993:

| lead | sea-level pressure error, hPa (no change) | 500 mb height error, m (no change) | storm centre, modern | storm centre, original | storm centre, ERA5 1.5 degree |
|------|------|------|------|------|------|
| 12 h | 2.2 / 2.4 (5.5) | 12 / 11 (39) | 990.8 hPa, 29.0N 88.4W | 988.1 hPa, 27.9N 89.6W | 994.2 hPa, 28.4N 88.7W |
| 24 h | 2.7 / 3.2 (11.6) | 23 / 22 (88) | 978.9 hPa, 33.5N 82.4W | 979.4 hPa, 32.9N 82.8W | 976.5 hPa, 32.9N 82.8W |
| 36 h | 3.8 / 4.1 (16.1) | 24 / 21 (125) | 958.1 hPa, 38.9N 76.4W | 957.3 hPa, 37.9N 76.0W | 965.9 hPa, 38.9N 76.4W |
| 48 h | 4.6 / 5.0 (17.2) | 31 / 22 (150) | 955.3 hPa, 43.1N 70.8W | 953.2 hPa, 43.5N 71.6W | 967.2 hPa, 44.9N 69.0W |

Blizzard of 1996, from 12 UTC 6 January 1996:

| lead | sea-level pressure error, hPa (no change) | 500 mb height error, m (no change) | storm centre, modern | storm centre, original | storm centre, ERA5 1.5 degree |
|------|------|------|------|------|------|
| 12 h | 2.6 / 2.9 (5.1) | 11 / 12 (56) | 1011.6 hPa, 31.9N 86.6W | 1008.7 hPa, 26.3N 88.6W | 1011.9 hPa, 30.0N 87.3W |
| 24 h | 3.9 / 4.2 (9.8) | 18 / 18 (96) | 1002.9 hPa, 34.5N 81.0W | 1003.6 hPa, 34.8N 81.8W | 1004.8 hPa, 32.6N 82.0W |
| 36 h | 5.2 / 5.4 (13.3) | 32 / 27 (119) | 984.8 hPa, 37.2N 74.5W | 983.5 hPa, 36.6N 74.9W | 993.4 hPa, 37.2N 74.5W |
| 48 h | 5.3 / 5.1 (15.7) | 31 / 27 (124) | 979.4 hPa, 38.7N 72.3W | 975.6 hPa, 39.0N 73.1W | 989.3 hPa, 39.0N 73.1W |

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
WebAssembly build agrees with the native one in both: storm centres within 0.1 hPa with
the modern numerics and 0.4 hPa with the original, which is also how far apart two native
builds of the original mode with different compiler settings end up after 48 hours.

## Known weaknesses

* Mature storms come out about 8 to 14 hPa deeper than the 1.5 degree analysis at 36 to
  48 h, and slightly slow. Both sets of numerics do this, the original a little more, so
  it is not a matter of numerical damping. Part of the gap is the coarse analysis
  smoothing the centre of a tight low, part is the model. I have not yet checked against
  station pressures.
* Precipitation forms bullseyes that are too heavy (140 mm maxima in the 1993 case, 163 mm
  with the original numerics), a known trait of Kuo-type convection. In the ten-day
  idealised run over water the original numerics pile up about twice the rain of the
  modern ones at the wettest grid point.
* The original numerics are a reconstruction with gaps filled by my own choices, listed
  above. They show how a scheme of the NGM's kind behaves in this model, not how the
  operational NGM would have forecast these storms.
* Only two historical cases have been run, and the live forecasts have only just begun.
  Summer convection, tropical systems and mountain weather are untested.
* Two-way nesting does not conserve mass exactly (about +0.04 hPa per day in tests).
* Near the equator the model is deliberately damped (softened terrain and, with the
  modern numerics, extra smoothing south of 12N) to keep the symmetry wall quiet. Do not
  read anything into the tropics.

## Later stages

1. Close the gaps in the original numerics from the appendices of Phillips (1979) and
   from Hoke et al. (1989), if copies can be found, and add the fourth-order differencing
   the NGM was given in late 1990.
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
  numerics were written from its chapters I, II, V and VIII; its appendices could not be
  obtained (see "Where the sources left gaps").
* J. E. Hoke, N. A. Phillips, G. J. DiMego, J. J. Tuccillo and J. G. Sela, 1989: The
  Regional Analysis and Forecast System of the National Meteorological Center. Weather
  and Forecasting, 4, 323-334.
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
