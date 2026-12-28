/* worker.js - runs the WebAssembly build of the model off the main thread
 *
 * On a page where threads may share memory (sw.js) it runs on several processor cores: the worker that has the
 * forecast to make starts one like itself for each of the others, and they help it with its loops (ngm_threads.c). */
'use strict';

const MOST = 8;                                   /* threads; more have too little to do in one row of points */
const PAGE = 65536;
const maths = {
  sin: Math.sin, cos: Math.cos, tan: Math.tan, exp: Math.exp, log: Math.log,
  pow: Math.pow, atan2: Math.atan2, asin: Math.asin, atan: Math.atan,
};
let model = null;                                 /* the model's functions, its memory, and the number of threads */

async function compiled(name) {
  const resp = await fetch(name);
  if (!resp.ok) throw new Error('could not load ' + name + ' (' + resp.status + ')');
  const code = await resp.arrayBuffer();
  /* the model uses SIMD instructions, which older browsers do not have */
  if (!WebAssembly.validate(code)) throw new Error('this browser is too old for the model. It needs Chrome or Edge 91, Firefox 89 or Safari 16.4, or later ones.');
  return WebAssembly.compile(code);
}

async function withThreads(threads) {
  const module = await compiled('ngm-threads.wasm');
  const memory = new WebAssembly.Memory({ initial: 32 * 1048576 / PAGE, maximum: 512 * 1048576 / PAGE, shared: true });
  const w = (await WebAssembly.instantiate(module, { env: { ...maths, memory } })).exports;
  const helper = (id) => new Promise((ready, failed) => {
    const h = new Worker('worker.js');
    h.onmessage = (e) => (e.data === 'ready' ? ready() : failed());
    h.onerror = failed;
    h.postMessage({ cmd: 'help', module, memory, id });
  });
  await Promise.all(Array.from({ length: threads - 1 }, (_, i) => helper(i + 1)));
  w.ngm_w_threads(threads);
  return { w, memory, threads };
}

async function load() {
  const threads = self.crossOriginIsolated ? Math.min(MOST, navigator.hardwareConcurrency || 1) : 1;
  if (threads > 1) {
    try { return await withThreads(threads); } catch (err) { /* then on one core */ }
  }
  const w = (await WebAssembly.instantiate(await compiled('ngm.wasm'), { env: maths })).exports;
  return { w, memory: w.memory, threads: 1 };
}

/* all: the model's own list of fields, of which meta.fields are wanted */
function frame({ w, memory }, which, meta, all) {
  let total = 0;
  for (const g of meta.grids) total += g.nx * g.ny * meta.fields.length;
  const out = new Float32Array(total);
  let pos = 0;
  meta.grids.forEach((g, gi) => {
    const n = g.nx * g.ny;
    for (const name of meta.fields) {
      const ptr = w.ngm_w_diag(which, gi, all.indexOf(name));
      out.set(new Float32Array(memory.buffer, ptr, n), pos);
      pos += n;
    }
  });
  return out.buffer;
}

self.onmessage = async (e) => {
  const m = e.data;
  if (m.cmd === 'help') {
    let w;
    try {
      w = (await WebAssembly.instantiate(m.module, { env: { ...maths, memory: m.memory } })).exports;
      w.__stack_pointer.value = w.ngm_w_stack(m.id);
    } catch (err) { self.postMessage('failed'); return; }
    self.postMessage('ready');
    w.ngm_w_help(m.id);                           /* for the rest of its life */
  }
  if (m.cmd !== 'run') return;
  try {
    if (!model) model = await load();
    const { w, memory, threads } = model;
    const every = m.every * 3600;
    const dt = every / Math.ceil(every / m.dt);
    w.ngm_w_reset();
    w.ngm_w_config(m.layout, dt, -1, -1, -1);
    const numerics = m.numerics === 1 && w.ngm_w_numerics ? 1 : 0;
    if (w.ngm_w_numerics) w.ngm_w_numerics(numerics);
    if (m.analysis) {
      const bytes = new Uint8Array(m.analysis);
      const p = w.ngm_w_alloc(bytes.length);
      new Uint8Array(memory.buffer, p, bytes.length).set(bytes);
      const rc = w.ngm_w_init_analysis(p, bytes.length);
      if (rc) throw new Error('the analysis file could not be read (code ' + rc + ')');
    } else {
      const rc = w.ngm_w_init_ideal(m.ideal);
      if (rc) throw new Error('could not set up the idealised case');
    }
    const all = m.fields.slice(0, w.ngm_w_nfields());
    const meta = { fields: all.filter((name) => !m.leave.includes(name)), re: w.ngm_w_re(), lonc: w.ngm_w_lonc(), nz: w.ngm_w_nlayers(), dt,
      numerics: numerics ? 'original' : 'modern', grids: [] };
    for (let gi = 0; gi < w.ngm_w_ngrids(); gi++) {
      meta.grids.push({
        nx: w.ngm_w_grid(gi, 0), ny: w.ngm_w_grid(gi, 1), dx: w.ngm_w_grid(gi, 2),
        x0: w.ngm_w_grid(gi, 3), y0: w.ngm_w_grid(gi, 4), dt: w.ngm_w_grid(gi, 5), parent: w.ngm_w_grid(gi, 6),
      });
    }
    self.postMessage({ type: 'meta', meta });
    const t0 = performance.now();
    let buf = frame(model, 0, meta, all);
    self.postMessage({ type: 'frame', kind: 'f', hour: 0, buffer: buf }, [buf]);
    const steps = Math.round(every / dt), nout = Math.round(m.hours / m.every);
    for (let o = 1; o <= nout; o++) {
      if (w.ngm_w_step(steps)) throw new Error('the integration became unstable near hour ' + Math.round(w.ngm_w_time() / 3600));
      buf = frame(model, 0, meta, all);
      self.postMessage({ type: 'frame', kind: 'f', hour: o * m.every, buffer: buf, seconds: (performance.now() - t0) / 1000 }, [buf]);
    }
    self.postMessage({ type: 'done', seconds: (performance.now() - t0) / 1000, threads });
  } catch (err) {
    self.postMessage({ type: 'error', message: String(err && err.message ? err.message : err) });
  }
};
