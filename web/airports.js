/* airports.js - the temperature forecast for single airports
 *
 * The live job (tools/live_forecast.py) reads the temperature at every airport off the model's grids and corrects it
 * by what the model got wrong there before (tools/airports.py).  This draws both, with what the airport has measured
 * since the start, and writes corrected temperatures on the temperature chart.  Loaded before app.js, whose helpers
 * it uses.
 */
'use strict';

const AIR = {
  ready: null,                    /* what loadAirports() returned */
  list: [], byId: new Map(),      /* the airports: { id, name, place, lat, lon, height, zone } */
  runs: new Map(),                /* case id -> { model, corrected, age }: two Maps from airport to its hourly temperatures (deg C),
                                   * and the hour of the newest reports that the correction has made use of */
  measured: null,                 /* { first, hours, values: Map from airport to hourly temperatures, NaN where there is none } */
  id: null, unit: 'C',
  found: [], pick: -1,            /* the airports that match what is being typed, and the one that Enter takes */
  spots: [],                      /* where airports are written on the map: [x, y, id] */
  x: null, y: null, top: 0, bottom: 0, width: 0, svg: null, cross: null,
};
const AIR_FIRST = 'CRW';          /* the airport to open with */
const AIR_MISSING = -90;          /* anything colder stands for "no report" */
const AIR_ABSURD = 25;            /* a report further than this from the forecast is left out: ABSURD in tools/airports.py */

const keep = (k, v) => { try { localStorage.setItem(k, v); } catch (err) { /* private browsing */ } };
const kept = (k) => { try { return localStorage.getItem(k); } catch (err) { return null; } };

/* ---- data ---- */

/* one row of numbers for every airport, packed like a chart: see pack_fields() in tools/pack_web.py */
function airportRows(j) {
  const all = unpackD8(j), ids = j.airports.split(' '), out = {};
  let pos = 0;
  j.fields.forEach((name, k) => {
    const [n, rows] = j.slabs[k];
    out[name] = new Map(ids.slice(0, rows).map((id, i) => [id, all.subarray(pos + i * n, pos + (i + 1) * n)]));
    pos += n * rows;
  });
  return out;
}

async function loadAirports() {
  const get = (name) => fetchOk('live/airports/' + name, { cache: 'no-cache' }).then((r) => r.json());
  try {
    const [list, measured] = await Promise.all([get('list.json'), get('measured.json').catch(() => null)]);
    AIR.list = list.airports.map(([id, name, place, lat, lon, height, zone]) => ({ id, name, place, lat, lon, height, zone }));
    AIR.byId = new Map(AIR.list.map((a) => [a.id, a]));
    if (measured) AIR.measured = { first: Date.parse(measured.first), hours: measured.slabs[0][0], values: airportRows(measured).measured };
  } catch (err) { AIR.list = []; }
  AIR.id = [kept('airport'), AIR_FIRST].find((id) => AIR.byId.has(id)) || null;
  if (kept('airport-unit') === 'F') AIR.unit = 'F';
}

/* the temperatures at the airports for the forecast on screen, if it was stored with them */
async function loadAirportRun(c) {
  if (!c || !c.stored || !c.stored.airports || AIR.runs.has(c.id)) { renderAirport(); return; }
  AIR.ready = AIR.ready || loadAirports();
  await AIR.ready;
  if (!AIR.list.length) return;
  try {
    const j = await (await fetchOk(c.stored.airports)).json();
    AIR.runs.set(c.id, Object.assign(airportRows(j), { age: j.age || 0 }));
  } catch (err) { return; }
  if (currentCase() === c) { renderAirport(); refresh(); }
}

const airportRun = () => (S.stored && AIR.id && AIR.runs.get(S.caseId)) || null;
const airportsOnMap = () => Boolean(airportRun()) && S.source === 'f' && S.product === 't2m' && S.view === 'na';

/* what the airport reported at each hour of the forecast, NaN where there is nothing or what must be a broken thermometer */
function measuredRow(id, model) {
  const m = AIR.measured, row = m && m.values.get(id), first = m && Math.round((S.start.getTime() - m.first) / 3600e3);
  return Array.from(model, (t, h) => {
    const v = row && first + h >= 0 && first + h < m.hours ? row[first + h] : NaN;
    return v > AIR_MISSING && Math.abs(v - t) <= AIR_ABSURD ? v : NaN;
  });
}

/* ---- words ---- */
const inUnit = (t) => (AIR.unit === 'F' ? t * 1.8 + 32 : t);
/* 0.4 below zero must not read "-0" */
const degrees = (t, digits) => { const s = inUnit(t).toFixed(digits); return (Number(s) === 0 ? s.replace('-', '') : s.replace('-', '\u2212')) + ' °' + AIR.unit; };
const apart = (d, digits) => (AIR.unit === 'F' ? d * 1.8 : d).toFixed(digits) + ' °' + AIR.unit;      /* a difference */
const airportTitle = (a) => a.name + (a.place ? ', ' + a.place : '');

/* the parts of a time at an airport's own clock */
function localTime(t, zone) {
  const parts = {};
  for (const p of new Intl.DateTimeFormat('en-US', { timeZone: zone, weekday: 'short', day: 'numeric', month: 'short', hour: 'numeric', minute: 'numeric', hourCycle: 'h23' }).formatToParts(t)) parts[p.type] = p.value;
  const hour = Number(parts.hour) % 24, minute = Number(parts.minute);      /* the clocks of Newfoundland are half an hour apart from the others */
  return { hour, minute, day: parts.weekday, date: parts.weekday + ' ' + parts.day + ' ' + parts.month };
}
const clock = (h, minute) => (h % 12 || 12) + (minute ? ':' + String(minute).padStart(2, '0') : '') + (h < 12 ? ' AM' : ' PM');
const hourName = (t) => t.day + ' ' + clock(t.hour, t.minute);

/* the high from 7 AM to 7 PM and the low from 7 PM to 8 AM, by local time */
function highsAndLows(times, model, corrected) {
  const out = [];
  for (const [what, from, to, pick] of [['high', 7, 19, Math.max], ['low', 19, 8, Math.min]]) {
    times.forEach((t, h) => {
      const end = times.findIndex((u, k) => k > h && u.hour === to);
      if (t.hour !== from || end < 0) return;
      const part = (row) => pick(...row.subarray(h, end + 1));
      out.push({ h, name: t.day + (what === 'low' ? ' night, low' : ', high'), corrected: part(corrected), model: part(model) });
    });
  }
  return out.sort((a, b) => a.h - b.h);
}

/* a piece of the line, or the dot, for the key above the plot and for the read-out */
function airportKey(cls) {
  if (cls !== 'seen') return lineKey(cls);
  const s = svgEl('svg', { width: 22, height: 8, 'aria-hidden': 'true' });
  svgEl('circle', { cx: 11, cy: 4, r: 3.5, class: 'dot seen' }, s);
  return s;
}

/* ---- the card ---- */
function renderAirport() {
  const run = airportRun(), a = AIR.byId.get(AIR.id), card = $('airportcard');
  const row = run && a && run.corrected.get(a.id);
  card.hidden = !run;
  if (!run) return;
  $('airportname').textContent = a ? airportTitle(a) : '';
  $('airportbody').hidden = !row;
  $('airportnone').hidden = Boolean(row);
  for (const b of $('airportunit').children) b.setAttribute('aria-pressed', String(b.dataset.v === AIR.unit));
  if (!row) return;
  const model = run.model.get(a.id), times = Array.from(row, (_, h) => localTime(S.start.getTime() + h * 3600e3, a.zone)), seen = measuredRow(a.id, model);
  AIR.now = { a, row, model, times, seen };

  const tiles = $('airporttiles');
  tiles.textContent = '';
  for (const x of highsAndLows(times, model, row)) {
    const tile = el('div', 'tile');
    tile.append(el('span', '', x.name), el('b', '', degrees(x.corrected, 0)), el('small', '', 'uncorrected ' + degrees(x.model, 0)));
    tiles.appendChild(tile);
  }
  $('airportwhere').textContent = a.id + ', ' + Math.round(a.height) + ' m above the sea. Times are local.';

  /* how close this forecast has come at this airport in the hours after it was made */
  const made = (Date.parse(currentCase().made) - S.start.getTime()) / 3600e3;
  const known = seen.map((v, h) => h).filter((h) => h > made && h > run.age && seen[h] === seen[h]);
  const off = (r) => apart(meanOf(known.map((h) => Math.abs(r[h] - seen[h]))), 1);
  $('airportsofar').textContent = known.length < 3 ? ''
    : 'In the ' + known.length + ' hours measured since it was made, this forecast has been off by ' + off(row) + ' on average, and by ' + off(model) + ' without the correction.';
  renderAirportRecord();

  const tb = $('airporttable').tBodies[0];
  tb.textContent = '';
  row.forEach((t, h) => {
    const tr = el('tr'), m = seen[h];
    tr.append(el('td', '', hourName(times[h])), el('td', '', degrees(t, 1)), el('td', 'dim', degrees(model[h], 1)), el('td', '', m === m ? degrees(m, 1) : '\u2013'));
    tb.appendChild(tr);
  });
  drawAirport();
}

function drawAirport() {
  const box = $('airportplot'), W = AIR.width = box.clientWidth, now = AIR.now;
  if (!W || !now || $('airportcard').hidden) return;
  const { a, row, model, times, seen } = now, H = W > 560 ? 270 : 230, last = row.length - 1;
  if (!AIR.svg) { AIR.svg = svgEl('svg', { role: 'img', tabindex: 0 }); box.insertBefore(AIR.svg, $('airporttip')); wireAirportPlot(AIR.svg); }
  const svg = AIR.svg;
  svg.textContent = '';
  svg.setAttribute('viewBox', '0 0 ' + W + ' ' + H);
  svg.setAttribute('aria-label', 'Temperature at ' + airportTitle(a) + ' over the ' + last + ' hours of the forecast, corrected, uncorrected and as measured. The numbers are in the table below the plot.');
  const all = [...row, ...model, ...seen.filter((v) => v === v)].map(inUnit);
  const lo0 = Math.min(...all), hi0 = Math.max(...all), step = [1, 2, 5, 10, 20].find((s) => (hi0 - lo0) / s <= 6) || 20;
  const lo = Math.floor(lo0 / step) * step, hi = Math.max(lo + step, Math.ceil(hi0 / step) * step);
  const left = 34, right = W - 10, top = AIR.top = 20, bottom = AIR.bottom = H - 36;
  const x = AIR.x = (h) => left + h / last * (right - left), y = AIR.y = (t) => bottom - (inUnit(t) - lo) / (hi - lo) * (bottom - top);
  for (let v = lo; v <= hi; v += step) {
    const at = bottom - (v - lo) / (hi - lo) * (bottom - top);
    svgEl('line', { class: v === (AIR.unit === 'F' ? 32 : 0) ? 'base' : 'grid', x1: left, x2: right, y1: at, y2: at }, svg);
    svgEl('text', { class: 'axis', x: left - 7, y: at + 4, 'text-anchor': 'end' }, svg, String(v).replace('-', '\u2212'));
  }
  svgEl('text', { class: 'axis', x: 0, y: 10 }, svg, '°' + AIR.unit);
  /* local midnights divide the days; between them noon, and where there is room 6 AM and 6 PM */
  const room = (right - left) / last, exact = (h) => x(h - times[h].minute / 60);
  times.forEach((t, h) => {
    const at = exact(h);
    if (t.hour % 6 || at < left) return;
    if (!t.hour) svgEl('line', { class: 'grid', x1: at, x2: at, y1: top, y2: bottom + 26 }, svg);
    svgEl('line', { class: 'base', x1: at, x2: at, y1: bottom, y2: bottom + 4 }, svg);
    if ((t.hour === 12 || (t.hour && room * 6 > 44)) && at > left + 12 && at < right - 14) svgEl('text', { class: 'axis', x: at, y: bottom + 16, 'text-anchor': 'middle' }, svg, t.hour === 12 ? 'noon' : clock(t.hour));
  });
  for (let h = 0; h <= last;) {
    let end = h + 1;
    while (end <= last && times[end].hour) end++;
    const from = Math.max(left, exact(h)), to = end > last ? right : exact(end);
    if (to - from > 74) svgEl('text', { class: 'axis day', x: (from + to) / 2, y: bottom + 32, 'text-anchor': 'middle' }, svg, times[h].date);
    h = end;
  }
  const path = (r) => Array.from(r, (t, h) => (h ? 'L' : 'M') + x(h).toFixed(1) + ' ' + y(t).toFixed(1)).join('');
  svgEl('path', { class: 'ln raw', d: path(model) }, svg);
  svgEl('path', { class: 'ln updated', d: path(row) }, svg);
  seen.forEach((v, h) => { if (v === v) svgEl('circle', { class: 'dot seen', cx: x(h), cy: y(v), r: W > 560 ? 4 : 3 }, svg); });
  AIR.cross = svgEl('g', {}, svg);
  readAirport(-1);
}

/* the values at one hour, or none (-1), when the line stays at the hour that the map shows */
function readAirport(h) {
  const tip = $('airporttip'), now = AIR.now;
  if (!AIR.cross || !now) return;
  AIR.cross.textContent = '';
  const at = h < 0 ? S.hour : h, { row, model, times, seen } = now;
  AIR.at = h;
  tip.style.display = h < 0 ? 'none' : 'block';
  if (at < 0 || at >= row.length) return;
  svgEl('line', { class: 'base', x1: AIR.x(at), x2: AIR.x(at), y1: AIR.top, y2: AIR.bottom }, AIR.cross);
  svgEl('circle', { class: 'dot updated', cx: AIR.x(at), cy: AIR.y(row[at]), r: 4.5 }, AIR.cross);
  if (h < 0) return;
  const table = el('table');
  for (const [cls, name, v] of [['updated', 'Corrected', row[h]], ['raw', 'Uncorrected', model[h]], ['seen', 'Measured', seen[h]]]) {
    if (v !== v) continue;
    const tr = el('tr'), td = el('td');
    td.append(airportKey(cls), ' ' + name);
    tr.append(td, el('td', '', degrees(v, 1)));
    table.appendChild(tr);
  }
  tip.textContent = '';
  tip.append(el('div', 'pos', hourName(times[h]) + ', +' + h + ' h'), table);
  const w = tip.offsetWidth, x = AIR.x(h);
  tip.style.left = Math.max(0, x + 14 + w > AIR.width ? x - 14 - w : x + 14) + 'px';
  tip.style.top = '0px';
}

function wireAirportPlot(svg) {
  const hourAt = (e) => Math.max(0, Math.min(AIR.now.row.length - 1, Math.round((e.clientX - svg.getBoundingClientRect().left - AIR.x(0)) / (AIR.x(1) - AIR.x(0)))));
  svg.addEventListener('pointermove', (e) => readAirport(hourAt(e)));
  svg.addEventListener('pointerdown', (e) => readAirport(hourAt(e)));
  svg.addEventListener('pointerleave', (e) => { if (e.pointerType !== 'touch') readAirport(-1); });
  svg.addEventListener('blur', () => readAirport(-1));
  /* after a touch the read-out stays until something else is touched, or until the finger scrolls the page */
  svg.addEventListener('pointercancel', () => readAirport(-1));
  document.addEventListener('pointerdown', (e) => { if (AIR.at >= 0 && !svg.contains(e.target)) readAirport(-1); });
  svg.addEventListener('keydown', (e) => {
    const last = AIR.now.row.length - 1, at = AIR.at < 0 ? S.hour : AIR.at;
    const to = { ArrowLeft: Math.max(0, at - 1), ArrowRight: Math.min(last, at + 1), Home: 0, End: last, Escape: -1 }[e.key];
    if (to === undefined) return;
    e.preventDefault();
    readAirport(to);
  });
}

/* what the correction has been worth so far, over all airports and the live forecasts of the past 30 days */
function renderAirportRecord() {
  const all = ((S.record && S.record.airports) || []), box = $('airportrecord');
  const newest = all.length ? Date.parse(all[all.length - 1].start) : 0, rows = all.filter((s) => Date.parse(s.start) > newest - 30 * 864e5);
  box.hidden = !rows.length;
  if (!rows.length) return;
  const tb = $('airportscores').tBodies[0], starts = [...new Set(rows.map((s) => s.start))];
  tb.textContent = '';
  for (const lead of leadsOf(rows)) {
    const at = rows.filter((s) => s.lead === lead), mean = (k) => Math.sqrt(meanOf(at.map((s) => s[k] * s[k]))), tr = el('tr');
    const [c, m] = [mean('corrected'), mean('model')];
    tr.append(el('td', '', '+' + Math.max(lead - 11, 4) + ' to +' + lead + ' h'), el('td', '', apart(c, 2)), el('td', 'dim', apart(m, 2)), el('td', '', Math.round(100 * (c / m - 1)) + '%'));
    tb.appendChild(tr);
  }
  $('airportrecordnote').textContent = 'Typical error (root mean square) at all airports with reports, hour by hour, over the ' + (starts.length === 1 ? 'one live forecast' : starts.length + ' live forecasts') + ' of the past 30 days that have been scored, from ' + stamp(new Date(starts[0])) + ' on. Reports more than ' + apart(AIR_ABSURD, 0) + ' from the forecast are left out as broken thermometers.';
}

function chooseAirport(id) {
  if (!AIR.byId.has(id)) return;
  AIR.id = id;
  keep('airport', id);
  renderAirport();
  draw();
}

/* words to search by: "St. John's" is st johns, and as good as saint johns */
const plainWords = (text) => text.normalize('NFD').replace(/[\u0300-\u036f.']/g, '').toLowerCase()
  .replace(/[^a-z0-9]+/g, ' ').replace(/\bsaint\b/g, 'st').replace(/\bfort\b/g, 'ft').replace(/\bmount\b/g, 'mt').replace(/\bsainte\b/g, 'ste').replace(/\bintl\b/g, 'international').trim();

/* airports whose code or name begins with what was typed come first, then those that have a word that begins with each of
 * the words typed, then those that have them anywhere; among equals the list has the larger ones first */
function findAirports(text) {
  const q = plainWords(text).replace(/ airp(o(rt?)?)?$/, ''), words = q.split(' ');
  if (!q) return [];
  const rank = (a) => {
    const id = a.id.toLowerCase(), name = a.plain = a.plain || plainWords(airportTitle(a)), all = ' ' + name + ' ' + id;
    /* the codes that travellers know leave out the first letter: yyz is CYYZ */
    if (id === q || 'k' + id === q || (id.length === 4 && id.slice(1) === q)) return 0;
    if (name.startsWith(q)) return 1;
    if (id.startsWith(q)) return 2;
    if (words.every((w) => all.includes(' ' + w))) return 3;
    return words.every((w) => all.includes(w)) ? 4 : 9;
  };
  return AIR.list.map((a) => [rank(a), a]).filter(([r]) => r < 9).sort((a, b) => a[0] - b[0]).slice(0, 8).map(([, a]) => a);
}

function wireAirports() {
  for (const [cls, name] of [['updated', 'Corrected by past errors'], ['raw', 'Uncorrected, only taken to the airport\'s height'], ['seen', 'Measured']]) {
    const k = el('span');
    k.append(airportKey(cls), name);
    $('airportkeys').appendChild(k);
  }
  const input = $('airportfind'), box = $('airporthits');
  const close = () => { AIR.found = []; AIR.pick = -1; box.hidden = true; input.setAttribute('aria-expanded', 'false'); input.removeAttribute('aria-activedescendant'); };
  const show = () => {
    box.textContent = '';
    AIR.found.forEach((a, i) => {
      const li = el('li', '', airportTitle(a) + ' ');
      li.id = 'hit' + i;
      li.setAttribute('role', 'option');
      li.setAttribute('aria-selected', String(i === AIR.pick));
      li.appendChild(el('span', '', a.id));
      li.addEventListener('pointerdown', (e) => e.preventDefault());      /* the field keeps the focus */
      li.addEventListener('click', () => take(a));
      box.appendChild(li);
    });
    if (!AIR.found.length) box.appendChild(el('li', 'none', 'No airport found'));
    box.hidden = !input.value.trim();
    input.setAttribute('aria-expanded', String(!box.hidden));
    if (AIR.pick >= 0) input.setAttribute('aria-activedescendant', 'hit' + AIR.pick);
  };
  const take = (a) => { input.value = ''; close(); input.blur(); chooseAirport(a.id); };
  const search = () => { AIR.found = findAirports(input.value); AIR.pick = AIR.found.length ? 0 : -1; show(); };
  input.addEventListener('input', search);
  input.addEventListener('focus', search);
  input.addEventListener('blur', close);
  input.addEventListener('keydown', (e) => {
    if (e.key === 'ArrowLeft' || e.key === 'ArrowRight') { if (input.value) e.stopPropagation(); return; }      /* these move the cursor here, not the map */
    if (e.key === 'Escape') { input.value = ''; close(); return; }
    if (e.key === 'Enter' && AIR.found[AIR.pick]) { e.preventDefault(); take(AIR.found[AIR.pick]); return; }
    const by = { ArrowDown: 1, ArrowUp: -1 }[e.key];
    if (!by || !AIR.found.length) return;
    e.preventDefault();
    AIR.pick = (AIR.pick + by + AIR.found.length) % AIR.found.length;
    show();
  });
  for (const b of $('airportunit').children) b.addEventListener('click', () => { AIR.unit = b.dataset.v; keep('airport-unit', AIR.unit); renderAirport(); });
  new ResizeObserver(() => { if ($('airportplot').clientWidth !== AIR.width) drawAirport(); }).observe($('airportplot'));
  /* a click on the map takes the nearest airport */
  $('map').addEventListener('click', (e) => {
    if (!airportRun()) return;
    const r = $('map').getBoundingClientRect(), px = e.clientX - r.left, py = e.clientY - r.top, v = viewRect();
    let best = null, far = 30;
    for (const [x, y, id] of AIR.spots) { const d = Math.hypot(x - px, y - py); if (d < 14 && d < far) { far = d; best = id; } }      /* one that is written there comes first */
    if (!best) {
      for (const a of AIR.list) {
        const [mx, my] = project(a.lon, a.lat), d = Math.hypot((mx - v.x0) / (v.x1 - v.x0) * r.width - px, (v.y1 - my) / (v.y1 - v.y0) * r.height - py);
        if (d < far) { far = d; best = a.id; }
      }
    }
    if (best) chooseAirport(best);
  });
}

/* ---- on the map ---- */

const airportPoint = (a, X, Y) => { const [x, y] = project(a.lon, a.lat); return [X(x), Y(y)]; };

/* the chosen airport has its place on the temperature chart before any other text */
function keepAirportPlace(X, Y, clear) {
  if (!airportsOnMap()) return;
  const [x, y] = airportPoint(AIR.byId.get(AIR.id), X, Y);
  clear(x - 22, y - 12, 44, 24);
}

/* the chosen airport on every chart, and on the temperature chart the corrected temperatures of as many as fit;
 * `clear` keeps a place for a text, or says that it is taken */
function drawAirportsOnMap(ctx, X, Y, W, H, clear) {
  AIR.spots = [];
  const run = airportRun();
  if (!run || S.source !== 'f') return;
  const chosen = AIR.byId.get(AIR.id), numbers = airportsOnMap(), [cx, cy] = airportPoint(chosen, X, Y);
  const write = (a, px, py) => {
    const row = run.corrected.get(a.id);
    if (!row || !(S.hour < row.length)) return;
    const text = String(Number(row[S.hour].toFixed(0)) || 0).replace('-', '\u2212');      /* rounded like the numbers beside the plot */
    ctx.strokeText(text, px, py); ctx.fillText(text, px, py);
    AIR.spots.push([px, py, a.id]);
  };
  ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.lineJoin = 'round';
  ctx.font = '600 11.5px "IBM Plex Mono", ui-monospace, monospace';
  ctx.lineWidth = 3; ctx.strokeStyle = 'rgba(255, 255, 255, 0.9)'; ctx.fillStyle = INK;
  if (numbers) {
    for (const a of AIR.list) {
      if (a === chosen) continue;
      const [px, py] = airportPoint(a, X, Y);
      if (px < 12 || py < 10 || px > W - 12 || py > H - 10 || !clear(px - 19, py - 13, 38, 26)) continue;
      write(a, px, py);
    }
    write(chosen, cx, cy);
  }
  ctx.beginPath();
  ctx.arc(cx, cy, numbers ? 14 : 5, 0, 2 * Math.PI);
  ctx.lineWidth = 4; ctx.strokeStyle = 'rgba(255, 255, 255, 0.9)'; ctx.stroke();
  ctx.lineWidth = 2; ctx.strokeStyle = INK; ctx.stroke();
}
