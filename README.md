# NGM re-creation

A working re-creation of the Nested Grid Model (NGM), the regional forecast model the
U.S. National Weather Service ran from 1985 into the 2000s. It is a new, compact
implementation of the same kind of model, written from the published descriptions. It is
not a port of the original Fortran and it will not reproduce the original's numbers.

* about 2,200 lines of C with no dependencies beyond the C library
* a 48-hour forecast on the 1985 three-grid set-up takes about 40 s on one 2.3 GHz core
  (22 s on four cores), and about a minute inside a web browser as WebAssembly
* a small website that starts runs and draws the charts, with or without a server
* starts from real weather: any date from 1959 to 2021, taken from the ERA5 reanalysis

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

## Command line

    ./ngm --case cases/superstorm93 --out runs/demo --hours 48
    ./ngm --ideal wave --out runs/wave --hours 240 --every 6     # dry baroclinic wave test
    ./ngm --ideal moist --out runs/moist --hours 240             # the same on a water planet
    ./ngm --help

`--layout 2` (default) is the 1985 set-up with grids A, B and C. `--layout 3` is the
two-grid set-up used from August 1991 (about 110 s for 48 h on one core). `--layout 0`
and `1` drop the inner grids. The output directory must exist. Output is `meta.json`,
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

## What is different

* Numerics. The NGM used a two-step Lax-Wendroff scheme on a staggered grid with periodic
  smoothing. This code uses fourth-order centred differences on an unstaggered grid with
  four-stage Runge-Kutta time stepping and a weak fourth-order filter. It is less damping
  than the original, so highs and lows keep more amplitude.
* Radiation is a simple scheme: solar heating by sun angle and diagnosed cloud, and a
  temperature-dependent cooling rate, not the NGM's package.
* Starting data. The NGM started from the Regional Analysis and Forecast System. This
  code starts from ERA5, a modern reanalysis, so it begins from a better picture of the
  atmosphere than the operational model had. There is no initialization (balancing) step.
* Grid sizes and positions are approximate, because I could not find the exact
  operational grid corners. The nested grids sit 726 km east of a placement centred on
  105W, so that East Coast storms stay inside the fine grid.
* Terrain comes from the 1.5 degree ERA5 field, which is coarse for a 91 km grid.

## How well it does

Tested on two real storms and on the standard idealised test. Errors are root-mean-square
over grid C against ERA5 on the same grid. "No change" is the error of assuming the
starting weather stays put.

Storm of the Century, from 12 UTC 12 March 1993:

| lead | sea-level pressure error, hPa (no change) | 500 mb height error, m (no change) | storm centre, model | storm centre, ERA5 1.5 degree |
|------|------|------|------|------|
| 12 h | 2.2 (5.5) | 12 (39) | 990.8 hPa, 29.0N 88.4W | 994.2 hPa, 28.4N 88.7W |
| 24 h | 2.7 (11.6) | 23 (88) | 978.9 hPa, 33.5N 82.4W | 976.5 hPa, 32.9N 82.8W |
| 36 h | 3.8 (16.1) | 24 (125) | 958.1 hPa, 38.9N 76.4W | 965.9 hPa, 38.9N 76.4W |
| 48 h | 4.7 (17.2) | 31 (150) | 955.3 hPa, 43.1N 70.8W | 967.2 hPa, 44.9N 69.0W |

Blizzard of 1996, from 12 UTC 6 January 1996:

| lead | sea-level pressure error, hPa (no change) | 500 mb height error, m (no change) | storm centre, model | storm centre, ERA5 1.5 degree |
|------|------|------|------|------|
| 12 h | 2.6 (5.1) | 11 (56) | 1011.6 hPa, 31.9N 86.6W | 1011.9 hPa, 30.0N 87.3W |
| 24 h | 3.9 (9.8) | 18 (96) | 1003.0 hPa, 34.5N 81.0W | 1004.8 hPa, 32.6N 82.0W |
| 36 h | 5.3 (13.3) | 32 (119) | 984.8 hPa, 37.2N 74.5W | 993.4 hPa, 37.2N 74.5W |
| 48 h | 5.4 (15.7) | 31 (124) | 979.4 hPa, 38.7N 72.3W | 989.3 hPa, 39.0N 73.1W |

The Jablonowski-Williamson baroclinic wave test develops as it should (`--ideal wave`),
an unperturbed jet stays steady for ten days, and five-day and ten-day runs with all
physics stay stable. The WebAssembly build gives the same forecast as the native one.

## Known weaknesses

* Mature storms come out about 8 to 12 hPa deeper than the 1.5 degree analysis at 36 to
  48 h, and slightly slow. Part of that gap is the coarse analysis smoothing the centre
  of a tight low, part is the model. I have not yet checked against station pressures.
* Precipitation forms bullseyes that are too heavy (140 mm maxima in the 1993 case), a
  known trait of Kuo-type convection.
* Only two real cases have been run. Summer convection, tropical systems and mountain
  weather are untested.
* Two-way nesting does not conserve mass exactly (about +0.04 hPa per day in tests).
* Near the equator the model is deliberately damped (softened terrain and extra smoothing
  south of 12N) to keep the symmetry wall quiet. Do not read anything into the tropics.

## Later stages

1. An optional Lax-Wendroff core and the NGM's own smoothing, to get the original's damped
   character and its familiar biases.
2. Fuller radiation, a soil model and finer terrain.
3. A balancing step for the starting data, and starts from live GFS analyses so it can
   make real forecasts every day.
4. The classic four-panel chart, station meteograms and model output statistics.
5. Verification over many cases instead of two.

## Layout

    src/        the model: ngm_core.c (grids, dynamics, nesting), ngm_phys.c (physics),
                ngm_init.c (starting states), ngm_diag.c (chart fields), main.c (command
                line), ngm_wasm.c (browser interface), ngm.h
    web/        the page: index.html, app.js, worker.js, ngm.wasm, basemap.json, demo/
    tools/      fetch_era5.py, pack_web.py, track.py, ngmrun.py, make_basemap.py,
                wasm_test.mjs
    cases/      starting data, one folder per case
    server.py   the website's server

`make wasm` rebuilds `web/ngm.wasm` and needs clang with the wasm32 target and lld.

## Sources and credits

* N. A. Phillips, 1979: The Nested Grid Model. NOAA Technical Report NWS 22.
* J. E. Hoke, N. A. Phillips, G. J. DiMego, J. J. Tuccillo and J. G. Sela, 1989: The
  Regional Analysis and Forecast System of the National Meteorological Center. Weather
  and Forecasting, 4, 323-334.
* NWS Western Region Technical Attachment 91-31 and Central Region Technical Attachment
  86-4, on the NGM's grids and the 1991 changes.
* Starting data: ERA5 (Hersbach et al., 2020), Copernicus Climate Change Service, read
  from the WeatherBench 2 archive (Rasp et al., 2024). Contains modified Copernicus
  Climate Change Service information.
* Coastlines and borders: Natural Earth (public domain).
