/* app.js - NGM forecast desk: start runs and draw the charts
 *
 * Works in two modes with the same page:
 *   server   the model runs natively on the machine serving this page (server.py)
 *   browser  the model runs here, as WebAssembly in a worker
 */
'use strict';

/* ------------------------------------------------------------------ */
/* colour scales: one hue for magnitude, two hues and a neutral for sign */
/* ------------------------------------------------------------------ */
const BLUES = ['#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0f4a96', '#0e3d7e'];
const ORANGES = ['#fdebdf', '#fbd3bb', '#f8b68f', '#f59762', '#f47230', '#cf5a1e', '#a44412', '#7a310b'];
const COOL = ['#0e3d7e', '#1b64be', '#338ced', '#84b9f3'];      /* strong -> weak */
const WARM = ['#f4a3a3', '#ec4647', '#c22f30', '#8e1f20'];      /* weak -> strong */
const NEUTRAL = '#efefef';
const INK = '#15171c', INK2 = '#5a6070', SURFACE = '#ffffff', LAND = '#f0eee8', COAST = '#7d8492', BORDER = '#b9bec8';

function seq(breaks, ramp) {
  const n = breaks.length, colors = [null];
  for (let i = 0; i < n; i++) colors.push(ramp[Math.min(ramp.length - 1, Math.round(i * (ramp.length - 1) / Math.max(1, n - 1)))]);
  return { breaks, colors };
}
function div(pos, mid) {
  /* pos: positive breaks, mirrored for the negative arm */
  const breaks = pos.slice().reverse().map((v) => -v).concat(pos);
  const k = pos.length;
  const cool = COOL.slice(0, k), warm = WARM.slice(0, k);
  return { breaks, colors: cool.concat([mid === undefined ? null : mid], warm) };
}

/* Precipitation types, each with a colour in four shades and the symbol that weather maps use
 * for it.  The symbols are there because no four hues stay apart for every reader; they stand
 * closer together for sleet and freezing rain, whose bands are narrow. */
const TYPES = [
  { id: 'rain', name: 'Rain', colors: ['#a3e8aa', '#62cc72', '#28a345', '#18702d'], ink: '#0c4419', apart: 44 },
  { id: 'snow', name: 'Snow', colors: ['#b8d7fe', '#7ab4fe', '#3589ed', '#0e5caf'], ink: '#0a3a73', apart: 44 },
  { id: 'sleet', name: 'Sleet', colors: ['#ffc898', '#f8962d', '#c57204', '#884d01'], ink: '#5a3200', apart: 22 },
  { id: 'frzrain', name: 'Freezing rain', colors: ['#ffbfdc', '#fb83bf', '#df419b', '#a4126c'], ink: '#6d0746', apart: 22 },
];
const UNTYPED = [{ id: 'precip', name: 'Type not stored', colors: ['#d5d8de', '#b3b8c2', '#8a91a0', '#5a6070'] }];

/* ------------------------------------------------------------------ */
/* charts, after the panels of the NGM four-panel facsimile map         */
/* ------------------------------------------------------------------ */
const PRODUCTS = [
  {
    id: 'sfc', tab: 'Surface',
    title: 'Sea-level pressure, 1000-500 mb thickness and precipitation',
    fill: { field: 'precip12', label: 'Precipitation', unit: 'mm', ...seq([1, 2.5, 5, 10, 15, 25, 40, 60], BLUES) },
    lines: [
      { field: 'thick', every: 60, dash: [6, 4], color: INK2, width: 1, heavy: 5400, key: '1000-500 mb thickness every 60 m, 5400 heavy', unit: 'm' },
      { field: 'mslp', every: 4, color: INK, width: 1.2, label: true, key: 'Sea-level pressure every 4 hPa', unit: 'hPa' },
    ],
    marks: 'mslp',
    tip: [['mslp', 'Pressure', 'hPa', 1], ['precip12', 'Precipitation', 'mm', 1], ['thick', 'Thickness', 'm', 0], ['t2m', 'Air temperature', '°C', 1]],
    diff: { field: 'mslp', label: 'Sea-level pressure, forecast minus analysis', unit: 'hPa', ...div([2, 4, 8, 12]) },
  },
  {
    id: 'ptype', tab: 'Precip type',
    title: 'Precipitation type, freezing lines and sea-level pressure',
    types: [[1, [0.1, 0.4, 1.5, 4]], [3, [0.25, 1, 4, 10]]],      /* mm at which the shades begin, for what fell in one hour and in three or more */
    lines: [
      { field: 'mslp', every: 4, color: INK2, width: 0.9, key: 'Sea-level pressure every 4 hPa', unit: 'hPa' },
      { field: 't2m', levels: [0], color: INK, width: 2, label: true, key: '0 °C near the ground', unit: '°C' },
      { field: 't850', levels: [0], dash: [7, 5], color: INK, width: 1.6, label: true, key: '0 °C at 850 mb', unit: '°C' },
    ],
    marks: 'mslp',
    tip: [['t2m', 'Air temperature', '°C', 1], ['t850', '850 mb temperature', '°C', 1]],
    diff: { field: 't2m', label: 'Temperature near the ground, forecast minus analysis', unit: '°C', ...div([1, 2, 4, 8]) },
  },
  {
    id: 't2m', tab: 'Temperature',
    title: 'Temperature near the ground and sea-level pressure',
    fill: { field: 't2m', label: 'Temperature near the ground', unit: '°C', ...div([3, 10, 20, 30], NEUTRAL) },
    lines: [
      { field: 'mslp', every: 4, color: INK2, width: 1, key: 'Sea-level pressure every 4 hPa', unit: 'hPa' },
      { field: 't2m', levels: [0], color: INK, width: 2, label: true, key: '0 °C near the ground', unit: '°C' },
    ],
    tip: [['t2m', 'Air temperature', '°C', 1], ['mslp', 'Pressure', 'hPa', 1]],
    diff: { field: 't2m', label: 'Temperature near the ground, forecast minus analysis', unit: '°C', ...div([1, 2, 4, 8]) },
  },
  {
    id: 'z500', tab: '500 mb',
    title: '500 mb height and absolute vorticity',
    fill: { field: 'avor500', label: 'Absolute vorticity', unit: '10⁻⁵ s⁻¹', ...seq([12, 14, 16, 18, 20, 24, 28, 32], ORANGES) },
    lines: [{ field: 'z500', every: 60, color: INK, width: 1.2, label: true, key: '500 mb height every 60 m', unit: 'm' }],
    tip: [['z500', 'Height', 'm', 0], ['avor500', 'Vorticity', '10⁻⁵ s⁻¹', 1]],
    diff: { field: 'z500', label: '500 mb height, forecast minus analysis', unit: 'm', ...div([10, 20, 40, 80]) },
  },
  {
    id: 'z700', tab: '700 mb',
    title: '700 mb height and mean relative humidity',
    fill: { field: 'rh', label: 'Mean relative humidity, surface to 500 mb', unit: '%', ...seq([50, 60, 70, 80, 90], BLUES.slice(0, 6)) },
    lines: [{ field: 'z700', every: 30, color: INK, width: 1.2, label: true, key: '700 mb height every 30 m', unit: 'm' }],
    tip: [['z700', 'Height', 'm', 0], ['rh', 'Humidity', '%', 0]],
    diff: { field: 'z700', label: '700 mb height, forecast minus analysis', unit: 'm', ...div([10, 20, 40, 80]) },
  },
  {
    id: 'vv', tab: 'Vertical motion',
    title: '700 mb vertical motion and sea-level pressure',
    fill: { field: 'omega700', label: 'Vertical motion (blue rising, red sinking)', unit: 'µb/s', ...div([2, 4, 8, 12]) },
    lines: [{ field: 'mslp', every: 4, color: INK, width: 1.2, label: true, key: 'Sea-level pressure every 4 hPa', unit: 'hPa' }],
    marks: 'mslp',
    tip: [['omega700', 'Vertical motion', 'µb/s', 1], ['mslp', 'Pressure', 'hPa', 1]],
    diff: { field: 'mslp', label: 'Sea-level pressure, forecast minus analysis', unit: 'hPa', ...div([2, 4, 8, 12]) },
  },
  {
    id: 't850', tab: '850 mb temp',
    title: '850 mb temperature and sea-level pressure',
    fill: { field: 't850', label: '850 mb temperature', unit: '°C', ...div([2, 6, 12, 20], NEUTRAL) },
    lines: [
      { field: 'mslp', every: 4, color: INK2, width: 1, key: 'Sea-level pressure every 4 hPa', unit: 'hPa' },
      { field: 't850', levels: [0], color: INK, width: 2, label: true, key: 'Freezing line at 850 mb', unit: '°C' },
    ],
    tip: [['t850', '850 mb temperature', '°C', 1], ['mslp', 'Pressure', 'hPa', 1]],
    diff: { field: 't850', label: '850 mb temperature, forecast minus analysis', unit: '°C', ...div([1, 2, 4, 8]) },
  },
  {
    id: 'jet', tab: 'Jet stream',
    title: '250 mb wind speed and 500 mb height',
    fill: { field: 'wind250', label: '250 mb wind speed', unit: 'm/s', ...seq([30, 40, 50, 60, 70, 80, 90], ORANGES) },
    lines: [{ field: 'z500', every: 60, color: INK, width: 1.2, label: true, key: '500 mb height every 60 m', unit: 'm' }],
    tip: [['wind250', '250 mb wind', 'm/s', 0], ['z500', '500 mb height', 'm', 0]],
    diff: { field: 'wind250', label: '250 mb wind speed, forecast minus analysis', unit: 'm/s', ...div([5, 10, 20, 30]) },
  },
];

const FIELDS = ['mslp', 'z500', 'avor500', 'thick', 'z700', 'rh', 'precip', 'omega700', 't850', 'tsfc', 'usfc', 'vsfc', 'wind250', 'psfc', 'zs', 'land', 'snow', 'sleet', 'frzrain', 't2m', 'u10', 'v10'];      /* in the order of the model's own list (ngm.h) */
const UNDRAWN = ['tsfc', 'usfc', 'vsfc', 'psfc', 'zs', 'land', 'u10', 'v10'];      /* those that no chart needs */
const EDGE = 3;       /* rows at a nest edge that are not drawn */
/* Whatever grids a forecast ran on, the map and the scores cover the NGM's grid C of 1985 */
const AREA = { nx: 85, ny: 83, dx: 90754.64, x0: -3085657.76, y0: -8893954.72 };
const SCORE_EDGE = 9; /* rows at its edge left out of the scores */
const scored = (x, y) => {
  const i = (x - AREA.x0) / AREA.dx, j = (y - AREA.y0) / AREA.dx, e = SCORE_EDGE - 0.01;
  return i > e && j > e && i < AREA.nx - 1 - e && j < AREA.ny - 1 - e;
};
/* a grid as the model ran it: a live forecast's charts hold only the part of the finest one that AREA shows (live_forecast.py) */
const whole = (g) => g.whole || g;
/* the grid that scores are taken on: the 91 km one, which both versions have, or else the finest */
const scoredGrid = (meta) => meta.grids.reduce((at, g, gi) => (g.dx > 80e3 ? gi : at), 0);

/* ------------------------------------------------------------------ */
/* the two versions of the model, by the names the page uses for them. */
/* The model and its files call them "modern" and "original".          */
/* ------------------------------------------------------------------ */
const VERSIONS = {
  modern: {
    id: 'modern', name: 'Updated NGM',
    about: 'modern numerics and updated physics, both this project\'s own',
    layout: 6,            /* the grids it runs on unless told otherwise (ngm.h) */
    numerics: 'updated: fourth-order differences, Runge-Kutta steps, weak filter',
    physics: 'updated: this project\'s own, with Betts-Miller-Janjic convection, snow that drifts and melts on its way down, a ground with snow, soil and plants, the drag of small mountains, and simpler radiation',
  },
  original: {
    id: 'original', name: 'Original NGM',
    about: 'the numerics and physics the Weather Service ran in 1988, rebuilt from the reports that describe them',
    layout: 2,
    numerics: 'original: two-step Lax-Wendroff on the staggered grid, nests smoothed every half hour',
    physics: 'original: NASA\'s radiation codes, mixed layer, Kuo convection, rain from 95% humidity',
  },
};
/* the version that made a forecast, from the description that comes with it (meta.json) */
const versionOf = (meta) => VERSIONS[meta && meta.numerics === 'original' ? 'original' : 'modern'];

/* ------------------------------------------------------------------ */
/* state                                                               */
/* ------------------------------------------------------------------ */
const S = {
  mode: null, info: null, cases: [], caseId: null,
  meta: null, start: null,
  frames: { f: new Map(), a: new Map() },
  rawA: new Map(),          /* the pre-computed analyses as stored, */
  rawMeta: null,            /* and the grids they are on: the Updated NGM's */
  ownA: false,              /* the analyses in use were prepared for the original numerics */
  stdA: false,              /* an original-numerics forecast is being compared with the modern numerics' analyses */
  product: 'sfc', view: 'na', source: 'f', hour: 0,
  span: 48, every: 3,       /* length of the forecast and time between its charts, in hours */
  running: false, follow: true, playing: false, timer: null,
  basemap: null, proj: null, samplers: new Map(), worker: null, runId: null, poll: null,
  record: null,      /* the live track record (live/record.json), when the site has one */
  stored: false,     /* the forecast on screen was computed earlier and loaded, not run here */
  loadId: 0,         /* guards against a slow download landing after the case was changed */
};
const $ = (id) => document.getElementById(id);

/* ------------------------------------------------------------------ */
/* frames                                                              */
/* ------------------------------------------------------------------ */
/* values: one array, grid after grid and field after field; fields: their names, where the frame brings them */
function parseFrame(meta, { values, fields }) {
  const points = meta.grids.reduce((sum, g) => sum + g.nx * g.ny, 0);
  /* a new field goes to the end of the list, so a frame from before it was added holds the first ones */
  const names = fields || meta.fields.slice(0, Math.round(values.length / points));
  if (values.length !== points * names.length) throw new Error('the frame does not fit the grids');
  let pos = 0;
  return meta.grids.map((g) => {
    const n = g.nx * g.ny, o = {};
    for (const f of names) { o[f] = values.subarray(pos, pos + n); pos += n; }
    if (!o.t2m) o.t2m = o.tsfc;      /* charts from before the end of December 2026 have the temperature of the lowest layer */
    return o;
  });
}

/* a stored analysis on the grids of the forecast on screen, each value from the finest of its own grids there */
function ontoForecastGrids(frame) {
  const from = S.rawMeta.grids, same = (g, i) => from[i] && ['nx', 'ny', 'dx', 'x0', 'y0'].every((k) => Math.abs(g[k] - from[i][k]) < 1);
  if (from.length === S.meta.grids.length && S.meta.grids.every(same)) return frame;
  return S.meta.grids.map((g) => {
    const k = from.findIndex((_, i) => same(g, i));
    if (k >= 0) return frame[k];
    const o = {};
    for (const name of Object.keys(frame[0])) o[name] = new Float32Array(g.nx * g.ny);
    for (let j = 0, k = 0; j < g.ny; j++) {
      for (let i = 0; i < g.nx; i++, k++) {
        const x = g.x0 + i * g.dx, y = g.y0 + j * g.dx;
        for (let gi = from.length - 1; gi >= 0; gi--) {
          const s = from[gi];
          let fi = (x - s.x0) / s.dx, fj = (y - s.y0) / s.dx;
          if (fi < 0 || fj < 0 || fi > s.nx - 1 || fj > s.ny - 1) {
            if (gi) continue;
            fi = Math.max(0, Math.min(fi, s.nx - 1)); fj = Math.max(0, Math.min(fj, s.ny - 1));     /* far beyond the equator */
          }
          const i0 = Math.max(0, Math.min(Math.floor(fi), s.nx - 2)), j0 = Math.max(0, Math.min(Math.floor(fj), s.ny - 2));
          const a = fi - i0, b = fj - j0, at = j0 * s.nx + i0;
          for (const name in o) {
            const f = frame[gi][name];
            o[name][k] = (1 - b) * ((1 - a) * f[at] + a * f[at + 1]) + b * ((1 - a) * f[at + s.nx] + a * f[at + s.nx + 1]);
          }
          break;
        }
      }
    }
    return o;
  });
}

function hoursFor(source) {
  const f = [...S.frames.f.keys()].sort((a, b) => a - b);
  const a = [...S.frames.a.keys()].sort((x, y) => x - y);
  if (source === 'a') return a;
  if (source === 'd') return a.filter((h) => S.frames.f.has(h));
  return f;
}

/* field values on every grid for the chart being drawn; null if not available */
function fieldOn(name, source, hour) {
  const F = S.frames.f.get(hour), A = S.frames.a.get(hour);
  if (source === 'd') {
    if (!F || !A) return null;
    return F.map((g, gi) => {
      const out = new Float32Array(g[name].length), a = A[gi][name], f = g[name];
      for (let i = 0; i < out.length; i++) out[i] = f[i] - a[i];
      return out;
    });
  }
  const fr = source === 'a' ? A : F;
  if (!fr) return null;
  if (name === 'precip12') {
    if (source === 'a') return null;
    const prev = S.frames.f.get(hour - 12);
    if (!prev) return fr.map((g) => g.precip);
    return fr.map((g, gi) => {
      const out = new Float32Array(g.precip.length), p = prev[gi].precip, c = g.precip;
      for (let i = 0; i < out.length; i++) out[i] = c[i] - p[i];
      return out;
    });
  }
  return fr.map((g) => g[name]);
}

/* What fell since the chart before, split by type: the types, and for every grid one array (mm)
 * for each of them.  A forecast stored before the model told the types apart has the sum only. */
function typedPrecip() {
  const F = S.frames.f.get(S.hour);
  if (S.source !== 'f' || !F) return null;
  const before = Math.max(-1, ...[...S.frames.f.keys()].filter((h) => h < S.hour)), back = before < 0 ? S.hour : S.hour - before;
  const prev = S.frames.f.get(before), list = F[0].snow ? TYPES : UNTYPED;
  const grids = F.map((g, gi) => {
    const fell = (name) => {
      const out = Float32Array.from(g[name]), p = prev && prev[gi][name];
      if (p) for (let i = 0; i < out.length; i++) out[i] -= p[i];
      return out;
    };
    const all = fell('precip');
    if (list === UNTYPED) return [all];
    const rest = [fell('snow'), fell('sleet'), fell('frzrain')];
    for (const part of rest) for (let i = 0; i < all.length; i++) all[i] -= part[i];
    return [all, ...rest];      /* what is none of the three is rain */
  });
  const [, breaks] = PRODUCTS.find((p) => p.types).types.filter(([h]) => h <= Math.max(1, back)).pop();
  return { list, grids, breaks, past: prev ? 'in the past ' + (back === 1 ? 'hour' : back + ' h') : 'since the start' };
}

/* ------------------------------------------------------------------ */
/* map geometry                                                        */
/* ------------------------------------------------------------------ */
function project(lon, lat) {
  const m = S.meta, phi = lat * Math.PI / 180, lam = (lon - m.lonc - 90) * Math.PI / 180;
  const r = m.re * Math.cos(phi) / (1 + Math.sin(phi));
  return [r * Math.cos(lam), r * Math.sin(lam)];
}
function unproject(x, y) {
  const m = S.meta, r2 = x * x + y * y, re2 = m.re * m.re;
  let lon = Math.atan2(y, x) * 180 / Math.PI + m.lonc + 90;
  lon = ((lon + 540) % 360) - 180;
  return [lon, Math.asin((re2 - r2) / (re2 + r2)) * 180 / Math.PI];
}
function viewRect() {
  const m = S.meta, g = AREA;
  if (S.view === 'hemi' || m.grids.length === 1) {
    const r = m.re * 1.02;
    return { x0: -r, x1: r, y0: -r, y1: r };
  }
  let x0 = g.x0 + EDGE * g.dx, x1 = g.x0 + (g.nx - 1 - EDGE) * g.dx;
  let y0 = g.y0 + EDGE * g.dx, y1 = g.y0 + (g.ny - 1 - EDGE) * g.dx;
  const w = x1 - x0, h = y1 - y0, s = Math.min(w, h);       /* square crop inside the grid */
  x0 += (w - s) / 2; x1 = x0 + s; y0 += (h - s) / 2; y1 = y0 + s;
  return { x0, x1, y0, y1 };
}

/* For a lattice of points across the canvas: which grid covers each point, and the
 * bilinear weights there.  Finest grid wins. */
function sampler(W, H, step) {
  const v = viewRect(), key = [S.view, W, H, step, S.meta.grids.length].join(':');
  if (S.samplers.has(key)) return S.samplers.get(key);
  const nx = Math.floor(W / step) + 1, ny = Math.floor(H / step) + 1, n = nx * ny;
  const gid = new Int8Array(n).fill(-1), idx = new Int32Array(n), wx = new Float32Array(n), wy = new Float32Array(n);
  const m = S.meta, re2 = m.re * m.re;
  for (let J = 0; J < ny; J++) {
    const y = v.y1 - (J * step / H) * (v.y1 - v.y0);
    for (let I = 0; I < nx; I++) {
      const x = v.x0 + (I * step / W) * (v.x1 - v.x0), k = J * nx + I;
      for (let gi = m.grids.length - 1; gi >= 0; gi--) {
        const g = m.grids[gi], e = g.parent >= 0 ? EDGE : 0;
        const fi = (x - g.x0) / g.dx, fj = (y - g.y0) / g.dx;
        if (fi < e || fj < e || fi > g.nx - 1 - e || fj > g.ny - 1 - e) continue;
        if (g.parent < 0 && x * x + y * y > re2) break;
        const i0 = Math.min(Math.floor(fi), g.nx - 2), j0 = Math.min(Math.floor(fj), g.ny - 2);
        gid[k] = gi; idx[k] = j0 * g.nx + i0; wx[k] = fi - i0; wy[k] = fj - j0;
        break;
      }
    }
  }
  const s = { nx, ny, step, gid, idx, wx, wy };
  S.samplers.set(key, s);
  return s;
}
function sample(s, grids) {
  const out = new Float32Array(s.nx * s.ny), m = S.meta;
  for (let k = 0; k < out.length; k++) {
    const gi = s.gid[k];
    if (gi < 0) { out[k] = NaN; continue; }
    const f = grids[gi], nx = m.grids[gi].nx, i = s.idx[k], a = s.wx[k], b = s.wy[k];
    out[k] = (1 - b) * ((1 - a) * f[i] + a * f[i + 1]) + b * ((1 - a) * f[i + nx] + a * f[i + nx + 1]);
  }
  return out;
}
function valueAt(grids, x, y) {
  const m = S.meta;
  for (let gi = m.grids.length - 1; gi >= 0; gi--) {
    const g = m.grids[gi], e = g.parent >= 0 ? EDGE : 0;
    const fi = (x - g.x0) / g.dx, fj = (y - g.y0) / g.dx;
    if (fi < e || fj < e || fi > g.nx - 1 - e || fj > g.ny - 1 - e) continue;
    if (g.parent < 0 && x * x + y * y > m.re * m.re) return NaN;
    const i0 = Math.min(Math.floor(fi), g.nx - 2), j0 = Math.min(Math.floor(fj), g.ny - 2);
    const a = fi - i0, b = fj - j0, f = grids[gi], i = j0 * g.nx + i0;
    return (1 - b) * ((1 - a) * f[i] + a * f[i + 1]) + b * ((1 - a) * f[i + g.nx] + a * f[i + g.nx + 1]);
  }
  return NaN;
}

/* ------------------------------------------------------------------ */
/* contouring                                                          */
/* ------------------------------------------------------------------ */
function contour(val, nx, ny, level) {
  /* marching squares; returns polylines in lattice units */
  const segs = [], at = new Map();
  const add = (k, id) => { const a = at.get(k); if (a) a.push(id); else at.set(k, [id]); };
  for (let J = 0; J < ny - 1; J++) {
    for (let I = 0; I < nx - 1; I++) {
      const k = J * nx + I;
      const v0 = val[k], v1 = val[k + 1], v2 = val[k + nx + 1], v3 = val[k + nx];
      if (!(v0 === v0 && v1 === v1 && v2 === v2 && v3 === v3)) continue;
      const c = (v0 > level ? 8 : 0) | (v1 > level ? 4 : 0) | (v2 > level ? 2 : 0) | (v3 > level ? 1 : 0);
      if (c === 0 || c === 15) continue;
      const T = () => [2 * k, I + (level - v0) / (v1 - v0), J];
      const R = () => [2 * (k + 1) + 1, I + 1, J + (level - v1) / (v2 - v1)];
      const B = () => [2 * (k + nx), I + (level - v3) / (v2 - v3), J + 1];
      const L = () => [2 * k + 1, I, J + (level - v0) / (v3 - v0)];
      let pairs;
      switch (c) {
        case 1: case 14: pairs = [[L(), B()]]; break;
        case 2: case 13: pairs = [[B(), R()]]; break;
        case 3: case 12: pairs = [[L(), R()]]; break;
        case 4: case 11: pairs = [[T(), R()]]; break;
        case 6: case 9: pairs = [[T(), B()]]; break;
        case 7: case 8: pairs = [[T(), L()]]; break;
        case 5: pairs = [[T(), L()], [B(), R()]]; break;
        default: pairs = [[T(), R()], [L(), B()]];
      }
      for (const [p, q] of pairs) {
        const id = segs.length;
        segs.push([p[0], p[1], p[2], q[0], q[1], q[2], false]);
        add(p[0], id); add(q[0], id);
      }
    }
  }
  const lines = [];
  const walk = (key, from, pts, push) => {
    for (;;) {
      const cand = at.get(key);
      let next = -1;
      if (cand) for (const id of cand) if (id !== from && !segs[id][6]) { next = id; break; }
      if (next < 0) return;
      const s = segs[next];
      s[6] = true;
      if (s[0] === key) { push(pts, s[4], s[5]); key = s[3]; } else { push(pts, s[1], s[2]); key = s[0]; }
      from = next;
    }
  };
  for (let id = 0; id < segs.length; id++) {
    const s = segs[id];
    if (s[6]) continue;
    s[6] = true;
    const pts = [s[1], s[2], s[4], s[5]];
    walk(s[3], id, pts, (p, x, y) => { p.push(x, y); });
    walk(s[0], id, pts, (p, x, y) => { p.unshift(x, y); });
    lines.push(pts);
  }
  return lines;
}

function levelsFor(spec, val) {
  if (spec.levels) return spec.levels;
  let lo = Infinity, hi = -Infinity;
  for (let i = 0; i < val.length; i++) { const v = val[i]; if (v === v) { if (v < lo) lo = v; if (v > hi) hi = v; } }
  if (!(hi > lo)) return [];
  const out = [];
  for (let l = Math.ceil(lo / spec.every) * spec.every; l <= hi && out.length < 80; l += spec.every) out.push(l);
  return out;
}

/* ------------------------------------------------------------------ */
/* drawing                                                             */
/* ------------------------------------------------------------------ */
function rgb(hex) { return [parseInt(hex.slice(1, 3), 16), parseInt(hex.slice(3, 5), 16), parseInt(hex.slice(5, 7), 16)]; }

function classOf(v, breaks) {
  let c = 0;
  while (c < breaks.length && v >= breaks[c]) c++;
  return c;
}

function prepareBasemap() {
  if (!S.basemap || !S.meta) return;
  const sc = S.basemap.scale, conv = (line) => {
    const out = new Float64Array(line.length);
    for (let i = 0; i < line.length; i += 2) {
      const p = project(line[i] / sc, Math.max(line[i + 1] / sc, -35));
      out[i] = p[0]; out[i + 1] = p[1];
    }
    return out;
  };
  S.proj = {};
  for (const k of ['land', 'lakes', 'borders', 'states']) S.proj[k] = S.basemap[k].map(conv);
}

/* one weather symbol, about ten pixels wide: a dot, a star, a triangle, or a curl with a dot */
function symbol(ctx, id, x, y, color) {
  ctx.save();
  ctx.strokeStyle = ctx.fillStyle = color;
  ctx.lineWidth = 1.4; ctx.lineCap = 'round'; ctx.lineJoin = 'round';
  ctx.beginPath();
  if (id === 'rain') ctx.arc(x, y, 1.9, 0, 2 * Math.PI);
  else if (id === 'snow') {
    for (const a of [0, 1, 2]) {
      const dx = 4 * Math.sin(a * Math.PI / 3), dy = 4 * Math.cos(a * Math.PI / 3);
      ctx.moveTo(x - dx, y - dy); ctx.lineTo(x + dx, y + dy);
    }
  } else if (id === 'sleet') {
    ctx.moveTo(x, y - 4); ctx.lineTo(x + 4.2, y + 3.2); ctx.lineTo(x - 4.2, y + 3.2);
    ctx.closePath();
  } else {
    ctx.moveTo(x - 5.5, y + 1);
    ctx.bezierCurveTo(x - 4.5, y - 5, x - 0.5, y - 4, x, y);
    ctx.bezierCurveTo(x + 0.5, y + 4, x + 4.5, y + 5, x + 5.5, y - 1);
    ctx.stroke();
    ctx.beginPath();
    ctx.arc(x - 2.6, y + 1.6, 1.3, 0, 2 * Math.PI);
  }
  if (id === 'rain' || id === 'frzrain') ctx.fill(); else ctx.stroke();
  ctx.restore();
}

/* where to try a symbol around its place in the lattice, nearest first */
const NUDGES = [0, -3, 3, -6, 6].flatMap((dx) => [0, -3, 3, -6, 6].map((dy) => [dx, dy]))
  .sort((a, b) => Math.hypot(...a) - Math.hypot(...b));

/* Fill the map with the type that most of the precipitation fell as, shaded by how much fell.
 * Returns the places of the symbols; they are drawn later, on top of the borders. */
function fillTypes(ctx, W, H) {
  const T = typedPrecip(), places = [];
  if (!T) return places;
  const s = sampler(W, H, 1), img = ctx.createImageData(s.nx, s.ny), d = img.data, n = T.list.length;
  const cols = T.list.map((t) => t.colors.map(rgb)), part = new Float32Array(n);
  const kind = new Int8Array(s.nx * s.ny).fill(-1), shade = new Uint8Array(s.nx * s.ny);
  for (let k = 0; k < kind.length; k++) {
    const gi = s.gid[k];
    if (gi < 0) continue;
    const i = s.idx[k], nx = S.meta.grids[gi].nx, a = s.wx[k], b = s.wy[k];
    let sum = 0, most = 0;
    for (let t = 0; t < n; t++) {
      const f = T.grids[gi][t];
      part[t] = (1 - b) * ((1 - a) * f[i] + a * f[i + 1]) + b * ((1 - a) * f[i + nx] + a * f[i + nx + 1]);
      sum += part[t];
      if (part[t] > part[most]) most = t;
    }
    const c = classOf(sum, T.breaks);
    if (!c) continue;
    kind[k] = most; shade[k] = c - 1;
    const col = cols[most][c - 1];
    d[4 * k] = col[0]; d[4 * k + 1] = col[1]; d[4 * k + 2] = col[2]; d[4 * k + 3] = 235;
  }
  paint(ctx, img);
  if (T.list === UNTYPED) return places;

  /* a fixed lattice, so that the symbols stay put from chart to chart; each may move a little to
   * stand inside its own colour, or with its middle there where the band is narrower than it */
  const is = (t, x, y) => x >= 0 && y >= 0 && x < s.nx && y < s.ny && kind[y * s.nx + x] === t;
  const fits = (t, x, y, r) => is(t, x, y) && is(t, x - r, y) && is(t, x + r, y) && is(t, x, y - r) && is(t, x, y + r);
  T.list.forEach((type, t) => {
    for (let J = 0; J * type.apart < H; J++) {
      for (let I = 0; I * type.apart < W; I++) {
        const x0 = (I + (J % 2) / 2) * type.apart, y0 = J * type.apart;
        const place = (r) => NUDGES.find(([dx, dy]) => fits(t, x0 + dx, y0 + dy, r)), by = place(6) || place(3);
        if (!by) continue;
        const x = x0 + by[0], y = y0 + by[1];
        places.push([type.id, x, y, shade[y * s.nx + x] > 1 ? SURFACE : type.ink]);
      }
    }
  });
  return places;
}

/* put an image of the size of the map under what is drawn next */
function paint(ctx, img) {
  if (!S.off) S.off = document.createElement('canvas');
  S.off.width = img.width; S.off.height = img.height;
  S.off.getContext('2d').putImageData(img, 0, 0);
  ctx.drawImage(S.off, 0, 0);
}

function draw() {
  const cv = $('map'), wrap = $('cwrap');
  const W = Math.round(wrap.clientWidth), H = Math.round(wrap.clientHeight);
  if (!W || !H) return;
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  if (cv.width !== W * dpr || cv.height !== H * dpr) { cv.width = W * dpr; cv.height = H * dpr; }
  const ctx = cv.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.fillStyle = SURFACE;
  ctx.fillRect(0, 0, W, H);
  if (!S.meta) return;
  const v = viewRect();
  const X = (x) => (x - v.x0) / (v.x1 - v.x0) * W, Y = (y) => (v.y1 - y) / (v.y1 - v.y0) * H;
  const P = PRODUCTS.find((p) => p.id === S.product);
  const hemi = S.view === 'hemi' || S.meta.grids.length === 1;

  ctx.save();
  if (hemi) {
    ctx.fillStyle = '#f2f3f5';
    ctx.fillRect(0, 0, W, H);
    ctx.beginPath();
    ctx.arc(X(0), Y(0), S.meta.re / (v.x1 - v.x0) * W, 0, 2 * Math.PI);
    ctx.fillStyle = SURFACE;
    ctx.fill();
    ctx.clip();
  }

  /* land and lakes */
  const path = (line, close) => {
    ctx.moveTo(X(line[0]), Y(line[1]));
    for (let i = 2; i < line.length; i += 2) ctx.lineTo(X(line[i]), Y(line[i + 1]));
    if (close) ctx.closePath();
  };
  if (S.proj) {
    ctx.fillStyle = LAND;
    ctx.beginPath();
    for (const l of S.proj.land) path(l, true);
    ctx.fill();
    ctx.fillStyle = SURFACE;
    ctx.beginPath();
    for (const l of S.proj.lakes) path(l, true);
    ctx.fill();
  }

  /* shaded field */
  const fillSpec = S.source === 'd' ? P.diff : P.fill;
  const fillData = fillSpec ? fieldOn(fillSpec.field, S.source, S.hour) : null;
  if (fillData) {
    const s = sampler(W, H, 1), val = sample(s, fillData);
    const img = ctx.createImageData(s.nx, s.ny), d = img.data;
    const cols = fillSpec.colors.map((c) => (c ? rgb(c) : null));
    for (let k = 0; k < val.length; k++) {
      const x = val[k];
      if (x !== x) continue;
      const c = cols[classOf(x, fillSpec.breaks)];
      if (!c) continue;
      d[4 * k] = c[0]; d[4 * k + 1] = c[1]; d[4 * k + 2] = c[2]; d[4 * k + 3] = 235;
    }
    paint(ctx, img);
  }

  const symbols = P.types ? fillTypes(ctx, W, H) : [];

  /* political lines, coast and graticule: recessive hairlines */
  if (S.proj) {
    ctx.lineWidth = 0.6; ctx.strokeStyle = BORDER;
    ctx.beginPath();
    for (const l of S.proj.states) path(l, false);
    for (const l of S.proj.borders) path(l, false);
    ctx.stroke();
    ctx.lineWidth = 0.9; ctx.strokeStyle = COAST;
    ctx.beginPath();
    for (const l of S.proj.land) path(l, true);
    for (const l of S.proj.lakes) path(l, true);
    ctx.stroke();
  }
  ctx.lineWidth = 0.5; ctx.strokeStyle = 'rgba(90, 96, 112, 0.35)';
  ctx.beginPath();
  for (let lat = hemi ? 20 : 10; lat < 90; lat += hemi ? 20 : 10) {
    const r = S.meta.re * Math.cos(lat * Math.PI / 180) / (1 + Math.sin(lat * Math.PI / 180)) / (v.x1 - v.x0) * W;
    ctx.moveTo(X(0) + r, Y(0));
    ctx.arc(X(0), Y(0), r, 0, 2 * Math.PI);
  }
  for (let lon = -180; lon < 180; lon += hemi ? 30 : 10) {
    const a = project(lon, 80), b = project(lon, 0);
    ctx.moveTo(X(a[0]), Y(a[1])); ctx.lineTo(X(b[0]), Y(b[1]));
  }
  ctx.stroke();
  for (const [id, x, y, color] of symbols) symbol(ctx, id, x, y, color);

  /* contour lines */
  const step = 4, sc = sampler(W, H, step), labels = [];
  const lineSpecs = S.source === 'd' ? P.lines.filter((l) => l.label) : P.lines;
  for (const spec of lineSpecs) {
    const data = fieldOn(spec.field, S.source === 'd' ? 'a' : S.source, S.hour);
    if (!data) continue;
    const val = sample(sc, data);
    ctx.strokeStyle = spec.color;
    ctx.lineJoin = 'round';
    for (const level of levelsFor(spec, val)) {
      const heavy = spec.heavy !== undefined && Math.abs(level - spec.heavy) < 1e-6;
      ctx.lineWidth = heavy ? spec.width + 1.2 : spec.width;
      ctx.setLineDash(spec.dash || []);
      ctx.beginPath();
      for (const pts of contour(val, sc.nx, sc.ny, level)) {
        let len = 0;
        ctx.moveTo(pts[0] * step, pts[1] * step);
        for (let i = 2; i < pts.length; i += 2) {
          ctx.lineTo(pts[i] * step, pts[i + 1] * step);
          len += Math.hypot(pts[i] - pts[i - 2], pts[i + 1] - pts[i - 1]) * step;
        }
        if (spec.label && len > 130) {
          const n = len > 900 ? 2 : 1;
          for (let q = 1; q <= n; q++) {
            const i = 2 * Math.floor((pts.length / 2) * q / (n + 1));
            labels.push([pts[i] * step, pts[i + 1] * step, String(Math.round(level))]);
          }
        }
      }
      ctx.stroke();
    }
    ctx.setLineDash([]);
  }

  /* highs and lows */
  const marks = [];
  if (P.marks && S.source !== 'd') {
    const data = fieldOn(P.marks, S.source, S.hour);
    if (data) {
      const val = sample(sc, data), R = Math.max(8, Math.round(Math.min(W, H) / (hemi ? 22 : 14) / step));
      for (let J = R; J < sc.ny - R; J++) {
        for (let I = R; I < sc.nx - R; I++) {
          const c = val[J * sc.nx + I];
          if (c !== c) continue;
          let isMin = true, isMax = true, lo = c, hi = c;
          for (let b = -R; b <= R && (isMin || isMax); b += 1) {
            for (let a = -R; a <= R; a += 1) {
              const x = val[(J + b) * sc.nx + I + a];
              if (x !== x) continue;
              if (x < c || (x === c && (b < 0 || (b === 0 && a < 0)))) isMin = false;
              if (x > c || (x === c && (b < 0 || (b === 0 && a < 0)))) isMax = false;
              if (x < lo) lo = x;
              if (x > hi) hi = x;
            }
          }
          if (isMin && hi - c > 3) marks.push([I * step, J * step, 'L', c]);
          else if (isMax && c - lo > 3) marks.push([I * step, J * step, 'H', c]);
        }
      }
    }
  }

  /* text: contour labels first, then the highs and lows; halo in the surface colour */
  const boxes = [];
  const clear = (x, y, w, h) => {
    for (const b of boxes) if (x < b[0] + b[2] && x + w > b[0] && y < b[1] + b[3] && y + h > b[1]) return false;
    boxes.push([x, y, w, h]);
    return true;
  };
  keepAirportPlace(X, Y, clear);
  ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
  ctx.lineJoin = 'round';
  for (const m of marks) {
    if (!clear(m[0] - 20, m[1] - 14, 40, 34)) continue;
    ctx.font = '600 19px "IBM Plex Sans", system-ui, sans-serif';
    ctx.lineWidth = 4; ctx.strokeStyle = SURFACE; ctx.fillStyle = INK;
    ctx.strokeText(m[2], m[0], m[1]); ctx.fillText(m[2], m[0], m[1]);
    ctx.font = '500 11px "IBM Plex Mono", ui-monospace, monospace';
    ctx.strokeText(String(Math.round(m[3])), m[0], m[1] + 15); ctx.fillText(String(Math.round(m[3])), m[0], m[1] + 15);
  }
  ctx.font = '500 10.5px "IBM Plex Mono", ui-monospace, monospace';
  ctx.lineWidth = 3.5; ctx.strokeStyle = SURFACE; ctx.fillStyle = INK;
  for (const l of labels) {
    const w = ctx.measureText(l[2]).width + 6;
    if (l[0] < 14 || l[1] < 10 || l[0] > W - 14 || l[1] > H - 10) continue;
    if (!clear(l[0] - w / 2 - 14, l[1] - 12, w + 28, 24)) continue;
    ctx.strokeText(l[2], l[0], l[1]); ctx.fillText(l[2], l[0], l[1]);
  }
  drawAirportsOnMap(ctx, X, Y, W, H, clear);
  ctx.restore();

  /* nest outlines on the hemisphere view */
  if (hemi && S.meta.grids.length > 1) {
    ctx.lineWidth = 1; ctx.strokeStyle = INK2; ctx.fillStyle = INK2;
    ctx.font = '500 11px "IBM Plex Mono", ui-monospace, monospace';
    ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
    S.meta.grids.forEach((g, gi) => {
      if (g.parent < 0) return;
      const w = whole(g), x0 = X(w.x0), y1 = Y(w.y0), x1 = X(w.x0 + (w.nx - 1) * g.dx), y0 = Y(w.y0 + (w.ny - 1) * g.dx);
      ctx.strokeRect(x0, y0, x1 - x0, y1 - y0);
      ctx.fillText('grid ' + 'ABCD'[gi] + ' ' + (g.dx / 1000).toFixed(0) + ' km', x0 + 4, y1 - 3);
    });
  }
}

/* ------------------------------------------------------------------ */
/* page furniture                                                      */
/* ------------------------------------------------------------------ */
const DAYS = ['Sun', 'Mon', 'Tue', 'Wed', 'Thu', 'Fri', 'Sat'];
const MONTHS = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'];
function validText(hour) {
  if (!S.start) return 'day ' + (hour / 24).toFixed(1);
  return stamp(new Date(S.start.getTime() + hour * 3600e3));
}

/* a UTC time as "00 UTC Fri 4 Dec 2026", or with minutes as "04:31 UTC Fri 4 Dec" */
function stamp(d, minutes) {
  const hh = String(d.getUTCHours()).padStart(2, '0');
  const day = DAYS[d.getUTCDay()] + ' ' + d.getUTCDate() + ' ' + MONTHS[d.getUTCMonth()];
  return minutes ? hh + ':' + String(d.getUTCMinutes()).padStart(2, '0') + ' UTC ' + day : hh + ' UTC ' + day + ' ' + d.getUTCFullYear();
}

function el(tag, cls, text) {
  const e = document.createElement(tag);
  if (cls) e.className = cls;
  if (text !== undefined) e.textContent = text;
  return e;
}

/* the key to the colours and symbols of the precipitation types */
function typeLegend(box) {
  const T = typedPrecip();
  if (!T) return;
  box.appendChild(el('div', '', T.list === UNTYPED ? 'Precipitation ' + T.past + ' (mm of water). This forecast was stored before the model told the types apart. ' +
    ($('run').disabled ? 'Newer ones have them.' : 'Press Run forecast to compute it again with the types.')
    : 'Precipitation ' + T.past + ' (mm of water), in the colour of the type that most of it fell as'));
  const row = el('div', 'types');
  for (const t of T.list) {
    const item = el('div'), name = el('div', 'key'), sw = el('span', 'swatches');
    if (t.ink) {
      const cv = el('canvas'), dpr = Math.min(window.devicePixelRatio || 1, 2), ctx = cv.getContext('2d');
      cv.width = cv.height = 14 * dpr;
      ctx.scale(dpr, dpr);
      symbol(ctx, t.id, 7, 7, t.ink);
      name.appendChild(cv);
    }
    name.appendChild(document.createTextNode(t.name));
    t.colors.forEach((c, i) => {
      const s = el('span'), b = el('i');
      b.style.background = c;
      s.append(b, el('span', '', String(T.breaks[i])));
      sw.appendChild(s);
    });
    item.append(name, sw);
    row.appendChild(item);
  }
  box.appendChild(row);
}

function renderLegend() {
  const P = PRODUCTS.find((p) => p.id === S.product), box = $('legend');
  box.textContent = '';
  const spec = S.source === 'd' ? P.diff : P.fill;
  if (S.source === 'a' && (P.types || (spec && spec.field === 'precip12'))) {
    box.appendChild(el('div', 'scale', 'The analysis carries no precipitation; switch to Forecast to see it.'));
  } else if (P.types && S.source === 'f') {
    typeLegend(box);
  } else if (spec) {
    const row = el('div', 'scale');
    let label = spec.label + ' (' + spec.unit + ')';
    if (spec.field === 'precip12') label = (S.hour >= 12 && S.frames.f.has(S.hour - 12) ? 'Precipitation in the past 12 h' : 'Precipitation since the start') + ' (mm)';
    row.appendChild(el('span', '', label));
    const sw = el('span', 'swatches');
    spec.colors.forEach((c, i) => {
      const s = el('span'), b = el('i');
      b.style.background = c || 'transparent';
      if (!c) b.style.outline = '1px solid #dcdfe5';
      s.appendChild(b);
      const lab = el('span', '', i === 0 ? '' : String(spec.breaks[i - 1]));
      lab.style.marginLeft = i === 0 ? '0' : '-0.6ch';
      lab.style.minHeight = '1.3em';
      s.appendChild(lab);
      sw.appendChild(s);
    });
    row.appendChild(sw);
    box.appendChild(row);
  }
  const lines = el('div', 'lines');
  const specs = S.source === 'd' ? P.lines.filter((l) => l.label) : P.lines;
  for (const l of specs) {
    const k = el('span', 'key');
    const svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
    svg.setAttribute('width', '28'); svg.setAttribute('height', '8');
    const ln = document.createElementNS('http://www.w3.org/2000/svg', 'line');
    ln.setAttribute('x1', '0'); ln.setAttribute('x2', '28'); ln.setAttribute('y1', '4'); ln.setAttribute('y2', '4');
    ln.setAttribute('stroke', l.color); ln.setAttribute('stroke-width', String(l.width + 0.4));
    if (l.dash) ln.setAttribute('stroke-dasharray', l.dash.join(' '));
    svg.appendChild(ln);
    k.appendChild(svg);
    k.appendChild(document.createTextNode(S.source === 'd' ? l.key + ' (analysis)' : l.key));
    lines.appendChild(k);
  }
  if (airportsOnMap()) {
    const k = el('span', 'key');
    k.append(el('b', '', '12'), 'Corrected temperature at airports (°C)');
    lines.appendChild(k);
  }
  box.appendChild(lines);
}

function refresh() {
  const P = PRODUCTS.find((p) => p.id === S.product);
  const hours = hoursFor(S.source);
  if (hours.length && !hours.includes(S.hour)) {
    S.hour = hours.reduce((best, h) => (Math.abs(h - S.hour) < Math.abs(best - S.hour) ? h : best), hours[0]);
  }
  renderTime(hours);
  $('ctitle').textContent = S.source === 'd' ? P.diff.label : P.title;
  /* an analysis shows what happened, and neither version of the model has made it */
  const tag = $('version'), by = versionOf(S.meta);
  const lead = (S.source === 'a' && S.hour === 0 && (currentCase() || {}).lead) || 0;      /* started between two analyses */
  tag.className = 'version ' + (S.source === 'a' ? 'analysis' : by.id);
  tag.textContent = !hours.length ? '' : (S.source === 'a' ? analysisName() + (lead ? ' ' + lead + ' h forecast' : ' analysis') : by.name);
  const what = S.source === 'a' ? (lead ? 'starting state' : 'what happened') : (S.source === 'd' ? 'error of the ' + S.hour + ' h forecast' : (S.hour === 0 ? 'starting state' : S.hour + ' h forecast'));
  $('valid').textContent = hours.length ? what + ', valid ' + validText(S.hour) : '';
  for (const b of $('products').children) b.setAttribute('aria-pressed', String(b.dataset.v === S.product));
  for (const b of $('views').children) b.setAttribute('aria-pressed', String(b.dataset.v === S.view));
  const hasA = S.frames.a.size > 0, hasD = hoursFor('d').length > 0, hasF = S.frames.f.size > 0;
  for (const b of $('sources').children) {
    b.setAttribute('aria-pressed', String(b.dataset.v === S.source));
    b.disabled = (b.dataset.v === 'a' && !hasA) || (b.dataset.v === 'd' && !hasD) || (b.dataset.v === 'f' && !hasF);
  }
  $('views').children[0].disabled = !S.meta || S.meta.grids.length === 1;
  $('empty').style.display = hours.length ? 'none' : 'flex';
  renderChoice();
  renderLegend();
  draw();
  if (!(AIR.at >= 0)) readAirport(-1);      /* its line follows the hour of the map, unless another one is being read */
}

/* The player.  Its time axis covers the whole forecast from the start, also while charts are
 * still coming in: a chart that can be shown has a white mark, the others a grey one. */
function renderTime(hours) {
  const t = $('time'), last = Math.max(S.span, ...hours), gcd = (a, b) => (b ? gcd(b, a % b) : a);
  t.max = String(last);
  t.step = String(hours.reduce(gcd, last));       /* so that every chart lies on a step */
  t.value = String(S.hour);
  t.disabled = $('play').disabled = hours.length < 2;
  t.style.setProperty('--at', 100 * S.hour / last + '%');
  $('lead').textContent = '+' + S.hour + ' h';
  $('when').textContent = hours.length ? validText(S.hour) : '';
  t.setAttribute('aria-valuetext', $('lead').textContent + ', ' + $('when').textContent);
  /* greyed out at either end, but not "disabled": that would take the keyboard focus off the button */
  $('prev').setAttribute('aria-disabled', String(S.hour === hours[0] || !hours.length));
  $('next').setAttribute('aria-disabled', String(S.hour === hours[hours.length - 1] || !hours.length));

  const box = $('ticks'), drawn = [S.every, last, ...hours].join();
  if (box.dataset.drawn === drawn) return;
  box.dataset.drawn = drawn;
  box.textContent = '';
  const apart = [3, 6, 12, 24, 48].find((h) => last / h <= 8);      /* at most nine numbers, to fit a phone */
  for (let h = 0; h <= last; h += S.every) {
    const mark = el('i', (hours.includes(h) ? 'on' : '') + (h % 3 ? ' between' : ''), h % apart ? '' : (h ? '+' + h : '0'));
    mark.style.left = 100 * h / last + '%';
    box.appendChild(mark);
  }
}

/* one chart back (-1) or on (1) in time: the arrow buttons and the arrow keys */
function step(by) {
  const hours = hoursFor(S.source), hour = hours[hours.indexOf(S.hour) + by];
  if (S.playing) play(false);
  if (hour === undefined) return;
  S.hour = hour;
  S.follow = false;
  refresh();
}

function play(on) {
  S.playing = on;
  $('playtext').textContent = on ? 'Pause' : 'Play';
  $('playicon').setAttribute('d', on ? 'M1 0h3.5v12H1zM7.5 0H11v12H7.5z' : 'M1.5 0v12L12 6z');
  clearTimeout(S.timer);
  if (!on) return;
  S.follow = false;
  /* a chart stays for as long as the step to the next one is wide: 48 hours of hourly or three-hourly charts take about 11 s */
  const after = () => { const hours = hoursFor(S.source); return hours[(hours.indexOf(S.hour) + 1) % hours.length]; };
  const pace = () => { const step = after() - S.hour; return step > 0 ? Math.max(215, Math.min(650, 215 * step)) : 650; };
  const next = () => {
    const t0 = performance.now();
    if (hoursFor(S.source).length > 1) {
      S.hour = after();
      refresh();
    }
    S.timer = setTimeout(next, Math.max(30, pace() - (performance.now() - t0)));
  };
  S.timer = setTimeout(next, pace());
}

/* under the settings: what the chosen version is, and whether the forecast on screen is from it */
function renderChoice() {
  const box = $('choice'), chosen = VERSIONS[$('numerics').value], shown = S.frames.f.size ? versionOf(S.meta) : chosen;
  box.textContent = chosen.name + ': ' + chosen.about + '. ';
  if (shown === chosen) return;
  box.appendChild(el('b', '', 'The forecast on screen is still from the ' + shown.name + '. ' +
    ($('run').disabled ? 'Only the newest live forecast can be run again here.' : 'Run it again to see the ' + chosen.name + '.')));
}

function renderFacts() {
  const box = $('facts'), m = S.meta;
  box.textContent = '';
  if (!m) return;
  const made = S.running || S.stored || S.frames.f.size > 0;     /* until the first run there is only an analysis */
  const by = versionOf(m), physics = m.package ? VERSIONS[m.package].physics : by.physics;
  /* only with an outermost grid that goes on beyond the equator (src/ngm_learn.c), whose radius on the map is m.re */
  const learned = physics === VERSIONS.modern.physics && -whole(m.grids[0]).x0 > 1.2 * m.re;
  const rows = [
    ['Version', made ? el('span', 'version ' + by.id, by.name) : 'none yet: choose one above and run the forecast'],
    made && ['Numerics', by.numerics],
    made && ['Physics', physics + (learned ? ', and a correction for what it gets wrong every time' : '')],
    ['Grids', m.grids.map((g, i) => 'ABCD'[i] + ' ' + whole(g).nx + '×' + whole(g).ny + ' at ' + (g.dx / 1000).toFixed(0) + ' km').join(', ')],
    ['Layers', m.nz + ', sigma coordinate'],
    made && ['Time step', m.grids.map((g) => Math.round(g.dt) + ' s').join(' / ')],
    ['Map', 'polar stereographic, true at 60°N'],
    ['Runs', S.stored ? 'every 3 hours on GitHub, compiled C' : (S.mode === 'server' ? 'on this server, compiled C' : 'in this browser tab, WebAssembly')],
  ].filter(Boolean);
  const c = currentCase();
  if (S.stored && c && c.made) rows.push(['Computed', stamp(new Date(c.made), true)]);
  for (const [k, v] of rows) { const dd = el('dd'); dd.append(v); box.append(el('dt', '', k), dd); }
  $('modechip').textContent = S.stored ? 'forecast computed on GitHub' : (S.mode === 'server' ? 'model runs on this server' : 'model runs in your browser');
}

/* the live track record: average scores of the stored forecasts, by lead time */
function renderRecord() {
  const card = $('recordcard'), all = (S.record && S.record.scores) || [];
  renderCompare();
  if (!S.cases.some((c) => c.live)) { card.hidden = true; return; }
  card.hidden = false;
  const tb = $('record').tBodies[0];
  tb.textContent = '';
  $('record').hidden = !all.length;
  if (!all.length) {
    $('recordnote').textContent = 'No live forecast has been scored yet. The first scores arrive about 16 hours after the first forecast starts.';
    return;
  }
  /* once the original NGM has scores too, the averages cover the forecasts that both versions have made */
  const both = pairedScores(), rows = both.length ? both : all.map((s) => ({ start: s.start, lead: s.lead, updated: s }));
  const leads = leadsOf(rows), at = (lead) => rows.filter((r) => r.lead === lead);
  for (const [title, field, digits] of [['Pressure error, hPa', 'mslp', 1], ['500 mb height error, m', 'z500', 0]]) {
    const head = el('tr'), th = el('th', 'tablehead', title);
    th.colSpan = 5;
    head.appendChild(th);
    tb.appendChild(head);
    for (const lead of leads) {
      const mean = (v, k) => numText(meanOf(at(lead).map((r) => (r[v] ? r[v][k] : null)).filter((e) => e !== null)), digits), tr = el('tr');
      tr.appendChild(el('td', '', '+' + lead + ' h'));
      for (const v of CMP_ALL) tr.appendChild(el('td', '', mean(v, field)));
      tr.appendChild(el('td', 'dim', mean('updated', field + '_nc')));
      tb.appendChild(tr);
    }
  }
  const starts = [...new Set(rows.map((r) => r.start))].sort();
  $('recordnote').textContent = 'Average error of the ' + (starts.length === 1 ? 'one live forecast' : starts.length + ' live forecasts') +
    ' started from ' + stamp(new Date(starts[0])) + (starts.length > 1 ? ' to ' + stamp(new Date(starts[starts.length - 1])) : '') +
    ', each scored against the GFS analysis once its hours had passed. Only those from the 00 and 12 UTC analyses count here. Forecasts scored so far: ' +
    leads.map((lead) => at(lead).length + ' at +' + lead + ' h').join(', ') + '.' +
    (both.length ? ' The plot under the map shows how they compare over time.' : '');
}

/* ------------------------------------------------------------------ */
/* the error of both versions of the NGM and of the GFS, over time     */
/* ------------------------------------------------------------------ */
const CMP_FIELDS = [
  { id: 'mslp', tab: 'Pressure', name: 'sea-level pressure', unit: 'hPa', digits: 1 },
  { id: 'z500', tab: '500 mb height', name: '500 mb height', unit: 'm', digits: 0 },
  { id: 't850', tab: '850 mb temp', name: '850 mb temperature', unit: '°C', digits: 1 },
];
const CMP_NAMES = { original: 'Original NGM', updated: 'Updated NGM', gfs: 'GFS' };
const CMP_ALL = Object.keys(CMP_NAMES);
const CMP_DAYS = 7;      /* length of the running average */
const CMP = {
  field: 'mslp',
  lead: 0,               /* 0 stands for the average over all lead times */
  shown: CMP_ALL,        /* the models in the plot; the GFS is left out until it has scores */
  points: [],            /* one per start: its time t, the error of each model, and in week their running averages */
  finer: null,           /* the first start in the plot from which the Updated NGM ran on finer grids than before */
  svg: null, width: 0, top: 0, bottom: 0, x: null, y: null, cross: null, at: -1,
};

/* an average, or null where there is nothing to average or a number is missing; and a number as text */
function meanOf(list) { return list.length && !list.includes(null) ? list.reduce((a, b) => a + b, 0) / list.length : null; }
function numText(v, digits) { return v === null ? '\u2013' : v.toFixed(digits); }

/* the scores of both versions side by side, for every start and lead time at which both have been scored,
 * with the GFS's own beside them (null where it has none) */
function pairedScores() {
  const rec = S.record || {}, key = (s) => s.start + '+' + s.lead;
  const [original, gfs] = [rec.original, rec.gfs].map((list) => new Map((list || []).map((s) => [key(s), s])));
  return (rec.scores || []).filter((s) => original.has(key(s)))
    .map((s) => ({ start: s.start, lead: s.lead, updated: s, original: original.get(key(s)), gfs: gfs.get(key(s)) || null }));
}
function leadsOf(rows) { return [...new Set(rows.map((r) => r.lead))].sort((a, b) => a - b); }

function comparePoints(pairs, leads) {
  const span = CMP_DAYS * 864e5, starts = new Map(), points = [];
  const each = (value) => Object.fromEntries(CMP_ALL.map((v) => [v, value(v)]));
  for (const p of pairs) if (leads.includes(p.lead)) starts.set(p.start, (starts.get(p.start) || []).concat(p));
  for (const [start, g] of starts) {
    /* an average over the lead times needs all of them, so there a forecast comes in two days after its start */
    if (g.length === leads.length) points.push({ t: Date.parse(start), ...each((v) => meanOf(g.map((p) => (p[v] ? p[v][CMP.field] : null)))) });
  }
  points.sort((a, b) => a.t - b.t);
  let from = 0;
  points.forEach((p, i) => {
    while (points[from].t <= p.t - span) from++;
    p.week = each((v) => {
      /* no running average before the first week is full, nor where half of the week or more is missing */
      const list = points.slice(from, i + 1).map((q) => q[v]).filter((e) => e !== null);
      return p.t - points[0].t > span - 864e5 && list.length > CMP_DAYS ? meanOf(list) : null;
    });
  });
  return points;
}

/* dates to write along the time axis, about `room` of them: days while they fit, then months */
function dateTicks(t0, t1, room) {
  const out = [], days = [1, 2, 4, 7, 14].find((d) => (t1 - t0) / 864e5 / d <= room);
  if (days) {
    for (let t = Math.ceil(t0 / 864e5) * 864e5; t <= t1; t += days * 864e5) {
      const d = new Date(t);
      out.push([t, d.getUTCDate() + ' ' + MONTHS[d.getUTCMonth()]]);
    }
    return out;
  }
  const a = new Date(t0), step = [1, 2, 3, 6].find((m) => (t1 - t0) / 2.63e9 / m <= room) || 12;
  for (let m = Math.ceil((a.getUTCFullYear() * 12 + a.getUTCMonth() + 1) / step) * step; ; m += step) {
    const t = Date.UTC(Math.floor(m / 12), m % 12);
    if (t > t1) return out;
    out.push([t, MONTHS[m % 12] + (out.length && m % 12 ? '' : ' ' + Math.floor(m / 12))]);
  }
}

/* numbers as text, with one more digit where two of them would otherwise read the same */
function apartText(list, digits) {
  const same = new Set(list.map((v) => v.toFixed(digits))).size < list.length;
  return list.map((v) => v.toFixed(same ? digits + 1 : digits));
}

function svgEl(tag, attrs, parent, text) {
  const e = document.createElementNS('http://www.w3.org/2000/svg', tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, String(v));
  if (text !== undefined) e.textContent = text;
  if (parent) parent.appendChild(e);
  return e;
}

/* a short piece of a line, for the key above the plot and for the read-out */
function lineKey(cls) {
  const s = svgEl('svg', { width: 22, height: 8, 'aria-hidden': 'true' });
  svgEl('line', { x1: 1, x2: 21, y1: 4, y2: 4, class: 'ln ' + cls }, s);
  return s;
}

function wireCompare(leads) {
  const seg = (box, list, set) => {
    for (const [v, text] of list) {
      const b = el('button', '', text);
      b.type = 'button'; b.dataset.v = String(v);
      b.addEventListener('click', () => { set(v); renderCompare(); });
      box.appendChild(b);
    }
  };
  seg($('cmpfields'), CMP_FIELDS.map((f) => [f.id, f.tab]), (v) => { CMP.field = v; });
  seg($('cmpleads'), [[0, 'Average']].concat(leads.map((h) => [h, '+' + h + ' h'])), (v) => { CMP.lead = v; });
  for (const v of CMP.shown) {
    const k = el('span');
    k.append(lineKey(v), CMP_NAMES[v] + (v === 'gfs' ? ', for comparison' : ''));
    $('cmpkeys').appendChild(k);
  }
  $('cmpkeys').appendChild(el('span', '', 'Thick lines: average of the past ' + CMP_DAYS + ' days. Thin lines: single forecasts.'));
  const box = $('cmpplot'), svg = CMP.svg = svgEl('svg', { role: 'img', tabindex: 0 });
  box.insertBefore(svg, $('cmptip'));
  const nearest = (e) => {
    if (!CMP.points.length || !CMP.x) return;
    const x = e.clientX - svg.getBoundingClientRect().left, off = (p) => Math.abs(CMP.x(p.t) - x);
    readCompare(CMP.points.reduce((best, p, i) => (off(p) < off(CMP.points[best]) ? i : best), 0));
  };
  svg.addEventListener('pointermove', nearest);
  svg.addEventListener('pointerdown', nearest);
  /* after a touch the read-out stays until something else is touched */
  svg.addEventListener('pointerleave', (e) => { if (e.pointerType !== 'touch') readCompare(-1); });
  svg.addEventListener('blur', () => readCompare(-1));
  svg.addEventListener('keydown', (e) => {
    const last = CMP.points.length - 1, at = CMP.at < 0 ? last + 1 : CMP.at;
    const to = { ArrowLeft: Math.max(0, at - 1), ArrowRight: Math.min(last, at + 1), Home: 0, End: last, Escape: -1 }[e.key];
    if (to === undefined) return;
    e.preventDefault();
    readCompare(to);
  });
  new ResizeObserver(() => { if (box.clientWidth !== CMP.width) drawCompare(); }).observe(box);
}

function renderCompare() {
  const card = $('comparecard');
  card.hidden = !S.record || !S.cases.some((c) => c.live);
  if (card.hidden) return;
  const pairs = pairedScores(), leads = leadsOf(pairs);
  CMP.shown = CMP_ALL.filter((v) => pairs.some((p) => p[v]));
  if (pairs.length && !CMP.svg) wireCompare(leads);
  for (const b of $('cmpfields').children) b.setAttribute('aria-pressed', String(b.dataset.v === CMP.field));
  for (const b of $('cmpleads').children) b.setAttribute('aria-pressed', String(Number(b.dataset.v) === CMP.lead));
  const pts = CMP.points = comparePoints(pairs, CMP.lead ? [CMP.lead] : leads), n = pts.length;
  $('cmpcontrols').hidden = !pairs.length;
  for (const id of ['cmpkeys', 'cmpplot', 'cmpnote', 'cmpdetails']) $(id).hidden = !n;
  if (!n) {
    $('cmpspan').textContent = '';
    $('cmpsummary').textContent = pairs.length ? 'No forecast has been scored at all of its lead times yet. That takes two days from its start.'
      : 'The Original NGM has not been scored on the live forecasts yet. The plot begins with its first scores.';
    return;
  }

  /* the result in words, over every forecast in the plot */
  const F = CMP_FIELDS.find((f) => f.id === CMP.field);
  const day = (t) => { const d = new Date(t); return d.getUTCDate() + ' ' + MONTHS[d.getUTCMonth()] + ' ' + d.getUTCFullYear(); };
  const errors = (v) => pts.map((p) => p[v]).filter((e) => e !== null);
  const means = CMP.shown.filter((v) => errors(v).length), text = apartText(means.map((v) => meanOf(errors(v))), F.digits);
  const parts = means.map((v, i) => text[i] + ' ' + F.unit + ' for the ' + CMP_NAMES[v] + (errors(v).length < n ? ' (' + errors(v).length + ' of them scored)' : ''));
  const better = (v, w) => pts.filter((p) => p[v] < p[w]).length;
  $('cmpspan').textContent = 'forecasts from ' + day(pts[0].t) + (n > 1 ? ' to ' + day(pts[n - 1].t) : '');
  $('cmpsummary').textContent = 'Over ' + (n === 1 ? 'one forecast' : 'all ' + n + ' forecasts') + ' so far, the average error in ' + F.name +
    (CMP.lead ? ' at +' + CMP.lead + ' h' : '') + ' is ' + parts.slice(0, -1).join(', ') + ' and ' + parts[parts.length - 1] +
    '. Of the two NGM versions, the original had the smaller error in ' + better('original', 'updated') + ' of them and the updated one in ' + better('updated', 'original') + '.';
  /* scores from before the grids were made finer do not say how fine theirs were */
  const finer = pairs.filter((p) => p.updated.finest).map((p) => p.start).sort()[0], since = finer ? Date.parse(finer) : 0;
  CMP.finer = since > pts[0].t ? since : null;
  const late = new Set(pairs.filter((p) => p.original.hindcast).map((p) => p.start));
  const live = pairs.map((p) => p.start).filter((t) => !late.has(t)).sort()[0];
  $('cmpnote').textContent = 'Lower is better. ' + (CMP.lead ? '' : 'The error of a forecast here is its average over the lead times from +' + leads[0] + ' to +' + leads[leads.length - 1] + ' h. ') +
    'Both NGM versions start from the same GFS analyses, those for 00 and 12 UTC, and are scored against the later ones over the same area: North America and the seas around it north of 20°N, on a 91 km grid.' +
    (CMP.shown.includes('gfs') ? ' The GFS is the National Weather Service\'s global model of today. Its own forecasts from the same times are scored in the same way. The analyses are its own too, which favours it a little.' : '') +
    (CMP.finer ? ' The Updated NGM has run on finer grids since ' + stamp(new Date(CMP.finer)) + ', with 45 km between points over North America in place of 91 km.' : '') +
    (late.size ? ' The Original NGM\'s forecasts' + (live ? ' from before ' + stamp(new Date(live)) : '') + ' were computed afterwards, from the analyses of the time.' : '');

  const tb = $('cmptable').tBodies[0];
  tb.textContent = '';
  for (const p of pts.slice().reverse()) {
    const tr = el('tr');
    tr.appendChild(el('td', '', day(p.t) + ' ' + String(new Date(p.t).getUTCHours()).padStart(2, '0')));
    for (const v of CMP_ALL) {
      tr.appendChild(el('td', '', numText(p[v], F.digits + 1)));
      tr.appendChild(el('td', 'dim', numText(p.week[v], F.digits + 1)));
    }
    tb.appendChild(tr);
  }
  drawCompare();
}

function drawCompare() {
  const svg = CMP.svg, pts = CMP.points, W = CMP.width = $('cmpplot').clientWidth;
  if (!svg || !pts.length || !W) return;
  const F = CMP_FIELDS.find((f) => f.id === CMP.field), wide = W > 560, H = wide ? 330 : 270;
  const left = 28, right = W - (wide ? 130 : 8), top = CMP.top = 24, bottom = CMP.bottom = H - 24;
  readCompare(-1);
  svg.textContent = '';
  svg.setAttribute('viewBox', '0 0 ' + W + ' ' + H);
  svg.setAttribute('aria-label', 'Error in ' + F.name + ' by start time: ' + CMP.shown.map((v) => CMP_NAMES[v]).join(', ') + '. The numbers are in the table below the plot.');

  /* scales: the error from zero up, and the time from the first start to the last */
  const high = Math.max(...pts.flatMap((p) => CMP.shown.map((v) => p[v])));
  const step = [0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50].find((s) => high / s <= 6) || 100, steps = Math.max(1, Math.ceil(high / step));
  const t0 = pts[0].t, t1 = Math.max(pts[pts.length - 1].t, t0 + 864e5);
  const x = CMP.x = (t) => left + (t - t0) / (t1 - t0) * (right - left), y = CMP.y = (v) => bottom - v / (steps * step) * (bottom - top);
  for (let i = 0; i <= steps; i++) {
    const v = i * step;
    svgEl('line', { class: i ? 'grid' : 'base', x1: left, x2: right, y1: y(v), y2: y(v) }, svg);
    svgEl('text', { class: 'axis', x: left - 7, y: y(v) + 4, 'text-anchor': 'end' }, svg, v.toFixed(step < 1 ? 1 : 0));
  }
  svgEl('text', { class: 'axis', x: 0, y: 11 }, svg, F.unit);
  for (const [t, text] of dateTicks(t0, t1, (right - left) / 60)) {
    svgEl('line', { class: 'base', x1: x(t), x2: x(t), y1: bottom, y2: bottom + 4 }, svg);
    svgEl('text', { class: 'axis', x: x(t), y: bottom + 17, 'text-anchor': x(t) < left + 20 ? 'start' : x(t) > W - 20 ? 'end' : 'middle' }, svg, text);
  }

  if (CMP.finer && CMP.finer <= t1) {
    const at = x(CMP.finer);
    svgEl('line', { class: 'base', x1: at, x2: at, y1: 16, y2: bottom, 'stroke-dasharray': '2 3' }, svg);
    svgEl('text', { class: 'axis', x: at, y: 11, 'text-anchor': at > right - 40 ? 'end' : 'middle' }, svg, 'finer grids');
  }

  /* the single forecasts as thin lines, their running averages on top; a line breaks where more than a day is missing */
  const path = (value) => {
    let d = '', before = -Infinity;
    for (const p of pts) {
      const v = value(p);
      if (v === null) continue;
      d += (p.t - before > 1.5 * 864e5 ? 'M' : 'L') + x(p.t).toFixed(1) + ' ' + y(v).toFixed(1);
      before = p.t;
    }
    return d;
  };
  for (const v of CMP.shown) svgEl('path', { class: 'ln one ' + v, d: path((p) => p[v]) }, svg);
  for (const v of CMP.shown) svgEl('path', { class: 'ln ' + v, d: path((p) => p.week[v]) }, svg);

  /* the averages are named where they end; names that would touch are moved apart, with a short line to their own end */
  const ends = CMP.shown.map((v) => ({ v, last: pts.filter((p) => p.week[v] !== null).pop() })).filter((e) => e.last);
  const text = apartText(ends.map((e) => e.last.week[e.v]), F.digits);
  ends.forEach((e, i) => { e.x = x(e.last.t); e.y = e.at = y(e.last.week[e.v]); e.text = CMP_NAMES[e.v] + ' ' + text[i]; });
  ends.sort((a, b) => a.y - b.y);
  for (let k = 0; k < 20; k++) {
    for (let i = 1; i < ends.length; i++) {
      const push = Math.max(0, 17 - (ends[i].at - ends[i - 1].at)) / 2;
      ends[i - 1].at -= push;
      ends[i].at += push;
    }
  }
  for (const e of ends) {
    if (wide) {
      svgEl('line', { class: 'base', x1: e.x + 6, x2: e.x + 14, y1: e.y, y2: e.at }, svg);
      svgEl('text', { class: 'end', x: e.x + 18, y: e.at + 4 }, svg, e.text);
    }
    svgEl('circle', { class: 'dot ' + e.v, cx: e.x, cy: e.y, r: 4.5 }, svg);
  }
  CMP.cross = svgEl('g', {}, svg);
}

/* the values at one start, or none (-1): a line down the plot and a small table beside it */
function readCompare(i) {
  const tip = $('cmptip'), p = CMP.points[i];
  CMP.at = p ? i : -1;
  if (CMP.cross) CMP.cross.textContent = '';
  tip.style.display = p ? 'block' : 'none';
  if (!p) return;
  const F = CMP_FIELDS.find((f) => f.id === CMP.field), x = CMP.x(p.t);
  svgEl('line', { class: 'base', x1: x, x2: x, y1: CMP.top, y2: CMP.bottom }, CMP.cross);
  const table = el('table'), row = (tag, cells) => {
    const tr = el('tr');
    for (const c of cells) tr.appendChild(el(tag, '', c));
    table.appendChild(tr);
    return tr;
  };
  row('th', ['error, ' + F.unit, 'single', CMP_DAYS + ' days']);
  for (const v of CMP.shown) {
    if (p[v] !== null) svgEl('circle', { class: 'dot ' + v, cx: x, cy: CMP.y(p[v]), r: 3.5 }, CMP.cross);
    if (p.week[v] !== null) svgEl('circle', { class: 'dot ' + v, cx: x, cy: CMP.y(p.week[v]), r: 5 }, CMP.cross);
    row('td', ['', numText(p[v], F.digits + 1), numText(p.week[v], F.digits + 1)]).firstChild.append(lineKey(v), ' ' + CMP_NAMES[v]);
  }
  tip.textContent = '';
  tip.appendChild(el('div', 'pos', 'Start ' + stamp(new Date(p.t))));
  tip.appendChild(table);
  const w = tip.offsetWidth;
  tip.style.left = Math.max(0, x + 14 + w > CMP.width ? x - 14 - w : x + 14) + 'px';
  tip.style.top = '0px';
}

/* scores against the analysis */
function renderScores() {
  const m = S.meta, tb = $('scores').tBodies[0], lb = $('lows').tBodies[0];
  tb.textContent = ''; lb.textContent = '';
  $('scorehead').textContent = 'How the ' + (S.frames.f.size ? versionOf(m).name : 'forecast') + ' scored';
  const a0 = S.frames.a.get(0);
  const hrs = hoursFor('d').filter((h) => h > 0);
  if (!m || !a0 || !hrs.length) {
    $('scores').hidden = true; $('scorefoot').hidden = true; $('lows').hidden = true; $('lowfoot').hidden = true;
    $('scorenote').hidden = false;
    const c0 = currentCase();
    if (c0 && c0.live && !Object.keys(c0.verification || {}).length) {
      const lead = c0.leads[0];
      $('scorenote').textContent = 'This forecast is for hours that have not happened yet. Its first score appears about ' + (lead + 4) + ' hours after the start, once the analysis for +' + lead + ' h is out' +
        (c0.recorded ? ', and the rest follow every 12 hours.' : '. It stays here for one day, so its later hours are not scored.');
    } else {
      $('scorenote').textContent = S.frames.a.size ? 'Scores appear as the forecast reaches each verifying time.' : (S.frames.f.size ? 'This case has no verifying analyses, so there is nothing to score against.' : 'Run a forecast to compare it with what happened.');
    }
    return;
  }
  const gi = scoredGrid(m), g = m.grids[gi], re2 = m.re * m.re;
  const stat = (A, B, field) => {
    let s = 0, w = 0;
    for (let j = 0; j < g.ny; j++) {
      for (let i = 0; i < g.nx; i++) {
        const x = g.x0 + i * g.dx, y = g.y0 + j * g.dx, r2 = x * x + y * y;
        if (!scored(x, y) || (re2 - r2) / (re2 + r2) < 0.342) continue;          /* 0.342: 20N */
        const ar = 1 / ((re2 + r2) * (re2 + r2)), d = A[gi][field][j * g.nx + i] - B[gi][field][j * g.nx + i];
        s += d * d * ar; w += ar;
      }
    }
    return Math.sqrt(s / w);
  };
  /* the lowest sea-level pressure, inside the case's watch box when it has one */
  const c = currentCase(), box = c && c.watch;
  const gfs = analysisName() === 'GFS';
  $('lowhead').textContent = (box ? 'Storm centre' : 'Deepest low') + ', hPa';
  $('lowfoot').textContent = (box ? 'The lowest pressure between ' + box.lat[0] + ' and ' + box.lat[1] + '°N, ' + (-box.lon[0]) + ' and ' + (-box.lon[1]) + '°W.' : 'The deepest low in the analysis over the area that is scored, and the lowest forecast pressure within 1,000 km of it.') +
    ' The analysis is on a ' + (gfs ? '1°' : '1.5°') + ' grid, which smooths the centre of a tight low by a few hPa.';
  $('scorefoot').textContent = 'Root-mean-square error on the ' + (g.dx / 1000).toFixed(0) + ' km grid north of 20°N, against the ' + analysisName() +
    ' analysis on the same grid. "No change" is the error of assuming the starting weather simply stays put.' +
    (c && c.live && c.pending ? ' Later lead times are scored as their hours pass.' : '') +
    (S.stdA ? ' These analyses were prepared for the grids and layers of the Updated NGM; against a forecast from the Original NGM the 500 mb error can be off by up to about 4 m.' : '');
  /* storms are looked for on the finest grid */
  const fi = m.grids.length - 1, fine = m.grids[fi];
  const low = (F, near) => {
    let best = { p: Infinity, lat: 0, lon: 0 };
    for (let j = 0; j < fine.ny; j++) {
      for (let i = 0; i < fine.nx; i++) {
        const x = fine.x0 + i * fine.dx, y = fine.y0 + j * fine.dx, v = F[fi].mslp[j * fine.nx + i];
        if (!(v < best.p) || !scored(x, y)) continue;
        const [lon, lat] = unproject(x, y);
        if (box && (lat < box.lat[0] || lat > box.lat[1] || lon < box.lon[0] || lon > box.lon[1])) continue;
        if (near && apart(near, { lat, lon }) > 1000) continue;
        best = { p: v, lat, lon };
      }
    }
    return best;
  };
  const apart = (a, b2) => {
    const k = Math.PI / 180, s1 = Math.sin((b2.lat - a.lat) * k / 2), s2 = Math.sin((b2.lon - a.lon) * k / 2);
    return 2 * 6371 * Math.asin(Math.sqrt(s1 * s1 + Math.cos(a.lat * k) * Math.cos(b2.lat * k) * s2 * s2));
  };
  for (const h of hrs) {
    const F = S.frames.f.get(h), A = S.frames.a.get(h), tr = el('tr');
    tr.appendChild(el('td', '', '+' + h + ' h'));
    tr.appendChild(el('td', '', stat(F, A, 'mslp').toFixed(1)));
    tr.appendChild(el('td', 'dim', stat(a0, A, 'mslp').toFixed(1)));
    tr.appendChild(el('td', '', stat(F, A, 'z500').toFixed(0)));
    tr.appendChild(el('td', 'dim', stat(a0, A, 'z500').toFixed(0)));
    tb.appendChild(tr);
    const la = low(A), lf = low(F, box ? null : la), lr = el('tr');
    if (isFinite(lf.p) && isFinite(la.p)) {
      const gap = Math.round(lf.p) - Math.round(la.p);
      lr.appendChild(el('td', '', '+' + h + ' h'));
      lr.appendChild(el('td', '', lf.p.toFixed(0)));
      lr.appendChild(el('td', 'dim', la.p.toFixed(0)));
      lr.appendChild(el('td', '', (gap > 0 ? '+' : gap < 0 ? '\u2212' : '') + Math.abs(gap)));
      lr.appendChild(el('td', '', (Math.round(apart(lf, la) / 10) * 10).toFixed(0)));
      lb.appendChild(lr);
    }
  }
  $('scores').hidden = false; $('scorefoot').hidden = false; $('scorenote').hidden = true;
  $('lows').hidden = false; $('lowfoot').hidden = false;
}

function setMsg(text, err) {
  const m = $('msg');
  m.textContent = text;
  m.className = err ? 'msg err' : 'msg';
}
function setBar(frac) { $('bar').style.width = Math.round(100 * Math.max(0, Math.min(1, frac))) + '%'; }

/* ------------------------------------------------------------------ */
/* data loading                                                        */
/* The server sends raw float32 files. The static demo ships the same  */
/* numbers as JSON (16-bit integers, base64), because static hosts     */
/* often refuse unknown binary file types.                             */
/* ------------------------------------------------------------------ */
function b64bytes(text) {
  const bin = atob(text), n = bin.length, out = new Uint8Array(n);
  for (let i = 0; i < n; i++) out[i] = bin.charCodeAt(i);
  return out;
}

function unpackQ16(j, out, pos) {
  const dv = new DataView(b64bytes(j.data).buffer);
  let k = 0;
  for (const [n, mid, scale] of j.slabs) {
    for (let i = 0; i < n; i++, k += 2) {
      const q = dv.getInt16(k, true);
      out[pos++] = q === -32768 ? NaN : mid + scale * q;
    }
  }
  return pos;
}

async function fetchOk(url, options) {
  const r = await fetch(url, options);
  if (!r.ok) throw new Error('HTTP ' + r.status + ' for ' + url);
  return r;
}

/* differences between neighbouring points, one byte each: see pack_fields() in tools/pack_web.py */
function unpackD8(j) {
  const bytes = b64bytes(j.data), total = j.slabs.reduce((sum, x) => sum + x[0] * x[1], 0);
  const d = new Int8Array(bytes.buffer, 0, total), large = new DataView(bytes.buffer, total);
  const out = new Float32Array(total);
  let pos = 0, far = 0;
  for (const [nx, ny, step] of j.slabs) {
    const above = new Int32Array(nx);          /* the row before, as whole numbers */
    for (let y = 0; y < ny; y++) {
      for (let x = 0, sum = 0; x < nx; x++, pos++) {
        let v = d[pos];
        if (v === -128) { v = large.getInt32(far, true); far += 4; }
        sum += v;
        above[x] += sum;
        out[pos] = above[x] * step;
      }
    }
  }
  return out;
}

/* a frame, as parseFrame() takes it */
async function fetchFrame(url) {
  const r = await fetchOk(url);
  if (!/\.json(\?|$)/.test(url)) return { values: new Float32Array(await r.arrayBuffer()) };
  const j = await r.json();
  if (j.format === 'ngm-frame-d8') return { values: unpackD8(j), fields: j.fields };
  /* charts stored before the end of December 2026 */
  const values = new Float32Array(j.slabs.reduce((sum, x) => sum + x[0], 0));
  unpackQ16(j, values, 0);
  return { values };
}

/* a starting analysis, in the layout the model reads (see tools/fetch_era5.py) */
const OUTDATED = 'Could not load this forecast. Newer ones may be out since you opened the page: reload it to see them.';

/* the time that a starting analysis is for, as Date.UTC takes it */
function startOf(analysis) {
  const dv = new DataView(analysis), [y, m, d, h] = [0, 1, 2, 3].map((i) => dv.getInt32(50 + 4 * i, true));
  return [y, m - 1, d, h];
}

async function fetchAnalysis(url) {
  const r = await fetchOk(url);
  if (!/\.json(\?|$)/.test(url)) return r.arrayBuffer();
  const j = await r.json();
  let values;
  if (j.format === 'ngm-analysis-d8') values = unpackD8(j);
  else unpackQ16(j, values = new Float32Array(j.slabs.reduce((sum, x) => sum + x[0], 0)), 0);      /* the cases in demo/ */
  const f = new Float32Array(j.nlev + values.length);
  f.set(j.plev);
  f.set(values, j.nlev);
  const buf = new ArrayBuffer(66 + f.byteLength), dv = new DataView(buf);
  for (let i = 0; i < 6; i++) dv.setUint8(i, 'NGMA1\n'.charCodeAt(i));
  [j.nlat, j.nlon, j.nlev].forEach((v, i) => dv.setInt32(6 + 4 * i, v, true));
  [j.lat0, j.dlat, j.lon0, j.dlon].forEach((v, i) => dv.setFloat64(18 + 8 * i, v, true));
  j.date.forEach((v, i) => dv.setInt32(50 + 4 * i, v, true));
  new Uint8Array(buf, 66).set(new Uint8Array(f.buffer));
  return buf;
}

/* ------------------------------------------------------------------ */
/* runs                                                                */
/* ------------------------------------------------------------------ */
function setMeta(meta) {
  meta.fields = meta.fields || FIELDS;
  S.meta = meta;
  S.samplers.clear();
  prepareBasemap();
  renderFacts();
}

function gotFrame(kind, hour, frame) {
  S.frames[kind].set(hour, parseFrame(S.meta, frame));
  if (kind === 'f' && S.follow && S.source === 'f') S.hour = hour;
  showFrame(kind, hour);
}

/* a new chart has come in: draw again only what it changes */
function showFrame(kind, hour) {
  if (kind === 'a' || hour === 0 || S.frames.a.has(hour)) renderScores();
  /* the map shows what fell in the hours before it, twelve at most, so it takes earlier charts as well */
  if (kind === 'a' || S.frames.f.size < 2 || (hour <= S.hour && hour >= S.hour - 12)) refresh();
  else renderTime(hoursFor(S.source));
}

function currentCase() { return S.cases.find((c) => c.id === S.caseId); }

/* the grids to run on (ngm.h): each version has its own, unless others are chosen */
function chosenLayout() {
  const v = $('layout').value;
  return v === '' ? VERSIONS[$('numerics').value].layout : Number(v);
}

/* which analysis the case was built from */
function analysisName() {
  const c = currentCase();
  return c && (c.live || /GFS/.test(c.source || '')) ? 'GFS' : 'ERA5';
}

async function showCase() {
  /* put the starting state on screen before anything is run */
  stopRun();
  const c = currentCase(), my = ++S.loadId;
  S.frames.f.clear(); S.frames.a.clear(); S.rawA.clear(); S.ownA = false; S.stdA = false;
  S.hour = 0; S.follow = true; S.source = 'f'; S.stored = false;
  S.span = (c && c.hours) || 48; S.every = (c && c.every) || 3;
  S.start = c && c.start ? new Date(c.start) : null;
  /* a stored forecast can be run again here only when its starting analysis is published */
  $('run').disabled = !c || Boolean(c.stored && !c.analysis);
  $('run').title = c && c.stored ? (c.analysis ? 'Compute this forecast again inside your browser' : 'Only the newest forecast can be run again here') : '';
  renderFacts();
  renderAirport();
  const sel = $('hours');
  sel.textContent = '';
  for (const h of (c && c.lengths) || [48]) {
    const o = el('option', '', h >= 96 ? (h / 24) + ' days' : h + ' hours');
    o.value = String(h);
    sel.appendChild(o);
  }
  sel.value = String((c && c.hours) || 48);
  setBar(0);
  try {
    if (c && c.preview) {
      const meta = await (await fetchOk(c.preview.meta)).json();
      if (my !== S.loadId) return;
      setMeta(meta);
      const frame = await fetchFrame(c.preview.frame);
      if (my !== S.loadId) return;
      S.rawMeta = S.meta;
      S.rawA.set(0, parseFrame(S.rawMeta, frame));
      S.frames.a.set(0, S.rawA.get(0));
      S.source = 'a';
      setMsg(c.stored ? 'Loading the forecast' : (S.mode === 'server' ? 'Ready. Showing the starting analysis.' : 'Ready. The model will run inside this browser tab.'));
    } else {
      setMsg(c ? 'Ready.' : 'No case yet. Fetch a date to begin.');
    }
  } catch (err) {
    if (my !== S.loadId) return;
    setMsg(c && c.live ? OUTDATED : 'Could not load the starting state.', true);
    renderScores();
    refresh();
    return;
  }
  renderScores();
  refresh();
  if (c && c.stored && S.meta) loadStored(c, my);
}

/* a forecast that was computed earlier (the live forecasts): load its charts instead of running it */
async function loadStored(c, my) {
  const hours = Object.keys(c.stored.frames).map(Number).sort((a, b) => a - b), last = hours[hours.length - 1];
  /* open on the chart nearest to the present; a forecast whose hours have all passed opens on its last chart */
  const lead = Math.max(0, Math.min(last, (Date.now() - S.start.getTime()) / 3600e3));
  const first = hours.reduce((best, h) => (Math.abs(h - lead) < Math.abs(best - lead) ? h : best), hours[0]);
  const current = Date.now() - S.start.getTime() < (last + 1.5) * 3600e3;
  /* next come those it is compared with for what fell since then, one chart in three over the whole forecast, and the rest */
  const turn = (h) => (h === first ? 0 : h === first - S.every || h === first - 12 ? 1 : h % 3 ? 3 : 2);
  const queue = hours.slice().sort((a, b) => turn(a) - turn(b) || Math.abs(a - first) - Math.abs(b - first));
  const total = queue.length;
  let n = 0, missing = 0;
  const live = () => my === S.loadId && S.stored;
  const one = async () => {
    const h = queue.shift();
    let frame = null;
    try { frame = parseFrame(S.meta, await fetchFrame(c.stored.frames[h])); } catch (err) { missing++; }
    if (!live()) return;
    if (frame) S.frames.f.set(h, frame);
    if (h === first && frame) { S.source = 'f'; S.hour = first; S.follow = false; }
    n++;
    setBar(n / total);
    if (n < total) setMsg('Loading the forecast: ' + n + ' of ' + total + ' charts');
    if (frame) showFrame('f', h);
  };
  const rest = async () => { while (queue.length && live()) await one(); };
  S.stored = true;
  renderFacts();
  await one();                                   /* the chart to open on comes first, so it shows quickly */
  loadAirportRun(c);
  await Promise.all([rest(), rest(), rest(), rest(), rest(), rest()]);
  if (!live()) return;
  renderScores();
  refresh();
  const made = versionOf(S.meta).name + ', computed' + (c.made ? ' ' + stamp(new Date(c.made), true) : '');
  const cycle = String(new Date(S.start.getTime() - c.lead * 3600e3).getUTCHours()).padStart(2, '0');
  const from = c.lead ? ' from the ' + cycle + ' UTC GFS\'s forecast for +' + c.lead + ' h.' : ' from the ' + cycle + ' UTC GFS analysis.';
  if (!S.frames.f.size) { setMsg(c.live ? OUTDATED : 'Could not load this forecast.', true); return; }
  setMsg(made + from + (current && first > 0 ? ' Showing the chart nearest to now.' : '') + (missing ? ' ' + missing + ' charts could not be loaded.' : ''));
  setBar(1);
  loadVerification(c, c.hours);
}

function stopRun() {
  if (S.worker) { S.worker.terminate(); S.worker = null; }
  if (S.poll) { clearTimeout(S.poll); S.poll = null; }
  S.runId = null;
  S.running = false;
  $('run').textContent = 'Run forecast';
}

function startRun() {
  if (S.running) { stopRun(); setMsg('Stopped.'); return; }
  const c = currentCase();
  if (!c) return;
  const hours = Number($('hours').value), numerics = $('numerics').value === 'original' ? 1 : 0;
  const layout = chosenLayout();
  const every = c.every || 3;
  S.loadId++;
  S.stored = false;
  S.frames.f.clear();
  S.hour = 0; S.follow = true; S.source = 'f';
  S.span = hours; S.every = every;
  S.running = true;
  $('run').textContent = 'Stop';
  setBar(0);
  setMsg('Starting');
  renderChoice();
  renderAirport();
  const done = (sec) => {
    S.running = false;
    $('run').textContent = 'Run forecast';
    setBar(1);
    setMsg(versionOf(S.meta).name + ': ' + hours + ' h forecast finished in ' + sec.toFixed(0) + ' s.');
  };
  const fail = (text) => { stopRun(); setMsg(text, true); };
  if (S.mode === 'server') runOnServer(c, hours, every, layout, numerics, done, fail);
  else runInBrowser(c, hours, every, layout, numerics, done, fail);
}

async function runInBrowser(c, hours, every, layout, numerics, done, fail) {
  let analysis = null;
  try {
    if (c.analysis) {
      setMsg('Loading the starting analysis');
      analysis = await fetchAnalysis(c.analysis);
    }
  } catch (err) { fail('Could not load the starting analysis.'); return; }
  if (!S.running) return;
  /* the file is replaced with every new forecast, and the page may have been open for longer */
  if (c.live && Date.UTC(...startOf(analysis)) !== Date.parse(c.start)) { fail(OUTDATED); return; }
  const w = new Worker('worker.js');
  S.worker = w;
  w.onerror = () => fail('The model could not start in this browser.');
  w.onmessage = (e) => {
    const m = e.data;
    if (m.type === 'meta') {
      setMeta(m.meta);
      S.frames.a.clear();
      /* the stored cases come with analyses prepared for the original version's own grids and layers */
      S.ownA = Boolean(m.meta.numerics === 'original' && layout === VERSIONS.original.layout && c.verification_original);
      S.stdA = m.meta.numerics === 'original' && !S.ownA;
      for (const [h, raw] of S.rawA) if (!S.ownA || h === 0) S.frames.a.set(h, ontoForecastGrids(raw));
      loadVerification(c, hours);
    } else if (m.type === 'frame') {
      gotFrame('f', m.hour, { values: new Float32Array(m.buffer) });
      /* a forecast's first frame is the starting analysis on its own grids */
      if (S.ownA && m.hour === 0) { S.frames.a.set(0, S.frames.f.get(0)); renderScores(); }
      setBar(m.hour / hours);
      if (m.hour > 0) setMsg('Computing with the ' + versionOf(S.meta).name + ': +' + m.hour + ' of ' + hours + ' h, ' + m.seconds.toFixed(0) + ' s so far');
      else setMsg('Computing the first hours with the ' + versionOf(S.meta).name);
    } else if (m.type === 'done') {
      w.terminate();                              /* and its helpers with it */
      S.worker = null;
      done(m.seconds);
    } else if (m.type === 'error') {
      fail('The run failed: ' + m.message);
    }
  };
  /* the outermost grid's time step: 800 s for the modern numerics, the NGM's own 300 s for the
   * original ones, half of that where the outermost grid is the 182 km one, and half of that again
   * where the modern numerics take it beyond the equator */
  const dt = (numerics ? 300 : 800) / (layout >= 3 ? 2 : 1) / (layout >= 6 && !numerics ? 2 : 1);
  const msg = { cmd: 'run', layout, numerics, hours, every, dt, fields: FIELDS, leave: UNDRAWN, analysis, ideal: c.ideal === undefined ? 1 : c.ideal };
  w.postMessage(msg, analysis ? [analysis] : []);
}

async function loadVerification(c, hours) {
  const own = S.ownA, set = own ? c.verification_original : c.verification;
  if (!set || !S.rawMeta) return;
  for (const [h, url] of Object.entries(set)) {
    const hour = Number(h);
    if (hour > hours || S.frames.a.has(hour)) continue;
    try {
      const frame = await fetchFrame(url);
      if (currentCase() !== c || S.ownA !== own || S.frames.a.has(hour)) continue;
      if (own) S.frames.a.set(hour, parseFrame(S.meta, frame));
      else { S.rawA.set(hour, parseFrame(S.rawMeta, frame)); S.frames.a.set(hour, ontoForecastGrids(S.rawA.get(hour))); }
      renderScores(); refresh();
    } catch (err) { /* scores simply stay incomplete */ }
  }
}

async function runOnServer(c, hours, every, layout, numerics, done, fail) {
  let id;
  try {
    const body = { case: c.id, hours, every, layout, numerics: numerics ? 'original' : 'modern' };
    const r = await fetch('api/runs', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body) });
    const j = await r.json();
    if (!r.ok) { fail(j.error || 'The server refused the run.'); return; }
    id = j.id;
  } catch (err) { fail('Could not reach the server.'); return; }
  S.runId = id;
  S.frames.a.clear(); S.rawA.clear(); S.ownA = false; S.stdA = false;
  let meta = null;
  const have = { f: new Set(), a: new Set() };
  const tick = async () => {
    if (S.runId !== id) return;
    try {
      const st = await (await fetch('api/runs/' + id + '/status')).json();
      if (!meta && st.meta) { meta = st.meta; setMeta(meta); }
      if (meta) {
        for (const kind of ['a', 'f']) {
          for (const h of st.frames[kind]) {
            if (have[kind].has(h)) continue;
            have[kind].add(h);
            const frame = await fetchFrame('api/runs/' + id + '/frame/' + kind + '/' + h);
            if (S.runId !== id) return;
            gotFrame(kind, h, frame);
          }
        }
      }
      setBar(st.hour / hours);
      if (st.state === 'done') { S.runId = null; done(st.wall); return; }
      if (st.state === 'failed') { fail('The run failed: ' + (st.message || 'unknown error')); return; }
      setMsg(st.state === 'queued' || !meta ? 'Waiting for the model to start' : 'Computing with the ' + versionOf(meta).name + ': +' + Math.round(st.hour) + ' of ' + hours + ' h, ' + st.wall.toFixed(0) + ' s so far');
    } catch (err) { /* a missed poll is retried */ }
    S.poll = setTimeout(tick, 400);
  };
  tick();
}

/* ------------------------------------------------------------------ */
/* start-up                                                            */
/* ------------------------------------------------------------------ */
async function loadInfo() {
  /* config.json says "browser" in the static copy; server.py answers "server" for the same address */
  let mode = 'browser';
  try {
    const r = await fetch('config.json');
    if (r.ok) mode = (await r.json()).mode || 'browser';
  } catch (err) { /* treat as static */ }
  if (mode === 'server') {
    try {
      const j = await (await fetchOk('api/info')).json();
      S.mode = 'server'; S.info = j; S.cases = j.cases;
      return;
    } catch (err) { /* fall back to the static demo */ }
  }
  S.mode = 'browser';
  await allowThreads();
  const [live, demo] = await Promise.all([loadLive(), fetch('demo/cases.json').then((r) => r.json()).catch(() => null)]);
  if (!demo && !live.length) throw new Error('no cases');
  S.cases = live.concat(demo ? demo.cases : []);
}

/* The model can run on several processor cores if the page is served through sw.js.  On the first visit that has to
 * be set up, and the page loaded once more.  Where that does not work, the model runs on one core. */
async function allowThreads() {
  if (window.crossOriginIsolated || !window.isSecureContext || !('serviceWorker' in navigator)) return;
  try {
    if (sessionStorage.getItem('threads')) return;      /* it has been tried */
    sessionStorage.setItem('threads', 'tried');
    await navigator.serviceWorker.register('sw.js');
    const timeout = new Promise((_, no) => setTimeout(no, 3000));
    await Promise.race([navigator.serviceWorker.ready, timeout]);
    location.reload();
    await new Promise(() => {});                        /* nothing more on this one */
  } catch (err) { /* one core, then */ }
}

/* Live forecasts: the scheduled job (tools/live_forecast.py) stores them beside the page
 * in live/.  A copy of the site without that folder simply has none. */
async function loadLive() {
  let idx;
  try {
    const r = await fetch('live/index.json', { cache: 'no-cache' });
    if (!r.ok) return [];
    idx = await r.json();
  } catch (err) { return []; }
  fetch('live/record.json', { cache: 'no-cache' }).then((r) => (r.ok ? r.json() : null))
    .then((j) => { S.record = j; renderRecord(); renderAirport(); }).catch(() => {});
  return (idx.runs || []).map((r, i) => {
    const leads = r.leads || idx.leads || [12, 24, 36, 48], base = 'live/runs/' + r.id + '/', frames = {}, verification = {};
    const recorded = new Date(r.start).getUTCHours() % 12 === 0;      /* it goes into the track record */
    const v = '?v=' + Date.parse(r.made);      /* a forecast from 00 or 12 UTC may be made twice, under the same name */
    for (const h of r.frames) frames[h] = base + 'f_' + String(h).padStart(3, '0') + '.json' + v;
    for (const [h, path] of Object.entries(r.verification || {})) verification[h] = 'live/' + path;
    return {
      id: 'live-' + r.id, live: true,
      name: (i === 0 ? 'Latest forecast, from ' : 'Earlier forecast, from ') + stamp(new Date(r.start)),
      start: r.start, hours: r.hours, lengths: [r.hours], every: r.every, made: r.made,
      stored: { meta: base + 'meta.json' + v, frames, airports: r.airports ? base + 'airports.json' + v : null },
      preview: { meta: base + 'meta.json' + v, frame: 'live/' + r.start_analysis },
      lead: r.lead || 0,      /* hours from the GFS analysis to the start: 0, or 3 or 6 for a start from the GFS's own forecast */
      /* the others go after a day, before most of their scores are due */
      verification, leads, recorded, pending: leads.filter((h) => !(h in verification) && (recorded || h <= 18)).length,
      analysis: r.analysis ? 'live/' + r.analysis + v : null,
    };
  });
}

function fillCases() {
  const sel = $('case');
  sel.textContent = '';
  const grouped = S.cases.some((c) => c.live);
  const groups = [['Live forecasts', (c) => c.live], ['Past storms', (c) => !c.live && c.ideal === undefined], ['Idealised', (c) => !c.live && c.ideal !== undefined]];
  for (const [label, test] of groups) {
    const list = S.cases.filter(test);
    if (!list.length) continue;
    let parent = sel;
    if (grouped) { parent = document.createElement('optgroup'); parent.label = label; sel.appendChild(parent); }
    for (const c of list) {
      const o = el('option', '', c.name);
      o.value = c.id;
      parent.appendChild(o);
    }
  }
  if (!S.cases.find((c) => c.id === S.caseId)) S.caseId = S.cases.length ? S.cases[0].id : null;
  if (S.caseId) sel.value = S.caseId;
  $('run').disabled = !S.cases.length;
}

function wire() {
  for (const p of PRODUCTS) {
    const b = el('button', '', p.tab);
    b.type = 'button'; b.dataset.v = p.id;
    b.addEventListener('click', () => { S.product = p.id; refresh(); });
    $('products').appendChild(b);
  }
  for (const b of $('views').children) b.addEventListener('click', () => { S.view = b.dataset.v; refresh(); });
  for (const b of $('sources').children) b.addEventListener('click', () => { S.source = b.dataset.v; S.follow = false; refresh(); });
  $('case').addEventListener('change', () => { S.caseId = $('case').value; showCase(); });
  $('numerics').addEventListener('change', renderChoice);
  $('run').addEventListener('click', startRun);
  /* the slider and the marks under it; refresh() moves on to the nearest chart there is */
  const go = (hour) => { S.hour = hour; S.follow = false; refresh(); };
  $('time').addEventListener('input', () => go(Number($('time').value)));
  $('ticks').addEventListener('click', (e) => {
    const r = $('ticks').getBoundingClientRect();
    if (!$('time').disabled) go((e.clientX - r.left) / r.width * Number($('time').max));
  });
  $('play').addEventListener('click', () => play(!S.playing));
  $('prev').addEventListener('click', () => step(-1));
  $('next').addEventListener('click', () => step(1));
  /* The left and right arrow keys step through time from anywhere on the page, also while a
   * menu or the slider has the focus.  Only the date field keeps them for itself, and the field for
   * an airport while there is text in it. */
  let drawn = 0;
  document.addEventListener('keydown', (e) => {
    const by = { ArrowLeft: -1, ArrowRight: 1 }[e.key];
    if (!by || e.defaultPrevented || e.altKey || e.ctrlKey || e.metaKey || e.shiftKey || e.target.type === 'date') return;
    e.preventDefault();
    /* a key held down repeats faster than the map can be drawn: drop what came in meanwhile */
    if (e.repeat && e.timeStamp < drawn + 40) return;
    step(by);
    drawn = performance.now();
  });
  $('newbtn').addEventListener('click', () => $('newcase').classList.toggle('on'));
  $('fetch').addEventListener('click', async () => {
    const start = $('ndate').value + 'T' + $('ncycle').value;
    $('fetch').disabled = true;
    setMsg('Fetching analyses for ' + start + ' UTC. This takes up to a minute.');
    try {
      const r = await fetch('api/cases', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ start }) });
      const j = await r.json();
      if (!r.ok) throw new Error(j.error || 'the download failed');
      await loadInfo();
      S.caseId = j.id;
      fillCases();
      await showCase();
    } catch (err) {
      setMsg('Could not fetch that date: ' + err.message, true);
    }
    $('fetch').disabled = false;
  });

  wireAirports();

  /* pointer read-out */
  const wrap = $('cwrap'), tip = $('tip');
  const hide = () => { tip.style.display = 'none'; };
  wrap.addEventListener('pointerleave', hide);
  wrap.addEventListener('mouseleave', hide);
  const readout = (e) => {
    if (!S.meta || !hoursFor(S.source).length) { hide(); return; }
    const r = wrap.getBoundingClientRect(), v = viewRect();
    const px = e.clientX - r.left, py = e.clientY - r.top;
    const x = v.x0 + px / r.width * (v.x1 - v.x0), y = v.y1 - py / r.height * (v.y1 - v.y0);
    const P = PRODUCTS.find((p) => p.id === S.product);
    const rows = [], T = P.types && typedPrecip();
    if (T) {
      const fell = T.list.map((t, i) => [t.name, valueAt(T.grids.map((g) => g[i]), x, y)]).filter((r) => r[1] >= 0.05).sort((a, b) => b[1] - a[1]);
      for (const [name, mm] of fell) rows.push([name, mm.toFixed(1) + ' mm']);
      if (!fell.length) rows.push(['Precipitation', 'none']);
    }
    const list = S.source === 'd' ? [[P.diff.field, 'Forecast minus analysis', P.diff.unit, 1]] : P.tip;
    for (const [field, name, unit, digits] of list) {
      const data = fieldOn(field, S.source, S.hour);
      if (!data) continue;
      const val = valueAt(data, x, y);
      if (val === val) rows.push([name, val.toFixed(digits) + ' ' + unit]);
    }
    if (!rows.length) { hide(); return; }
    const [lon, lat] = unproject(x, y);
    tip.textContent = '';
    tip.appendChild(el('div', 'pos', Math.abs(lat).toFixed(1) + '°' + (lat >= 0 ? 'N' : 'S') + ' ' + Math.abs(lon).toFixed(1) + '°' + (lon >= 0 ? 'E' : 'W')));
    for (const [k, val] of rows) {
      const row = el('div', 'row');
      row.appendChild(el('span', '', k));
      row.appendChild(el('b', '', val));
      tip.appendChild(row);
    }
    tip.style.display = 'block';
    const tw = tip.offsetWidth, th = tip.offsetHeight;
    tip.style.left = Math.max(4, Math.min(r.width - tw - 4, px + 14)) + 'px';
    tip.style.top = Math.max(4, Math.min(r.height - th - 4, py + 14)) + 'px';
  };
  for (const type of ['pointermove', 'pointerdown', 'mousemove']) wrap.addEventListener(type, readout);
  let rz = null;
  window.addEventListener('resize', () => { clearTimeout(rz); rz = setTimeout(() => { S.samplers.clear(); draw(); }, 120); });
  if (document.fonts && document.fonts.ready) document.fonts.ready.then(draw);
}

async function main() {
  wire();
  try {
    const [, bm] = await Promise.all([loadInfo(), fetch('basemap.json').then((r) => r.json()).catch(() => null)]);
    S.basemap = bm;
  } catch (err) {
    $('empty').textContent = 'The page could not load its data files.';
    $('modechip').textContent = 'offline';
    return;
  }
  $('modechip').textContent = S.mode === 'server' ? 'model runs on this server' : 'model runs in your browser';
  $('newbtn').hidden = S.mode !== 'server';
  renderRecord();
  $('empty').textContent = 'Press Run forecast to start';
  fillCases();
  await showCase();
}

main();
