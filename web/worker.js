/* worker.js - runs the WebAssembly build of the model off the main thread */
'use strict';

let wasm = null;

async function load() {
  if (wasm) return wasm;
  const env = {
    sin: Math.sin, cos: Math.cos, tan: Math.tan, exp: Math.exp, log: Math.log,
    pow: Math.pow, atan2: Math.atan2, asin: Math.asin, atan: Math.atan,
  };
  const resp = await fetch('ngm.wasm');
  if (!resp.ok) throw new Error('could not load ngm.wasm (' + resp.status + ')');
  const code = await resp.arrayBuffer();
  /* the model uses SIMD instructions, which older browsers do not have */
  if (!WebAssembly.validate(code)) throw new Error('this browser is too old for the model. It needs Chrome or Edge 91, Firefox 89 or Safari 16.4, or later ones.');
  const { instance } = await WebAssembly.instantiate(code, { env });
  wasm = instance.exports;
  return wasm;
}

/* all: the model's own list of fields, of which meta.fields are wanted */
function frame(w, which, meta, all) {
  let total = 0;
  for (const g of meta.grids) total += g.nx * g.ny * meta.fields.length;
  const out = new Float32Array(total);
  let pos = 0;
  meta.grids.forEach((g, gi) => {
    const n = g.nx * g.ny;
    for (const name of meta.fields) {
      const ptr = w.ngm_w_diag(which, gi, all.indexOf(name));
      out.set(new Float32Array(w.memory.buffer, ptr, n), pos);
      pos += n;
    }
  });
  return out.buffer;
}

self.onmessage = async (e) => {
  const m = e.data;
  if (m.cmd !== 'run') return;
  try {
    const w = await load();
    const every = m.every * 3600;
    const dt = every / Math.ceil(every / m.dt);
    w.ngm_w_reset();
    w.ngm_w_config(m.layout, dt, -1, -1, -1);
    const numerics = m.numerics === 1 && w.ngm_w_numerics ? 1 : 0;
    if (w.ngm_w_numerics) w.ngm_w_numerics(numerics);
    if (m.analysis) {
      const bytes = new Uint8Array(m.analysis);
      const p = w.ngm_w_alloc(bytes.length);
      new Uint8Array(w.memory.buffer, p, bytes.length).set(bytes);
      const rc = w.ngm_w_init_analysis(p, bytes.length);
      if (rc) throw new Error('the analysis file could not be read (code ' + rc + ')');
    } else {
      const rc = w.ngm_w_init_ideal(m.ideal);
      if (rc) throw new Error('could not set up the idealised case');
    }
    const all = m.fields.slice(0, w.ngm_w_nfields());
    const meta = { fields: all.filter((name) => !m.leave.includes(name)), re: w.ngm_w_re(), lonc: w.ngm_w_lonc(), dt, numerics: numerics ? 'original' : 'modern', grids: [] };
    for (let gi = 0; gi < w.ngm_w_ngrids(); gi++) {
      meta.grids.push({
        nx: w.ngm_w_grid(gi, 0), ny: w.ngm_w_grid(gi, 1), dx: w.ngm_w_grid(gi, 2),
        x0: w.ngm_w_grid(gi, 3), y0: w.ngm_w_grid(gi, 4), dt: w.ngm_w_grid(gi, 5), parent: w.ngm_w_grid(gi, 6),
      });
    }
    self.postMessage({ type: 'meta', meta });
    const t0 = performance.now();
    let buf = frame(w, 0, meta, all);
    self.postMessage({ type: 'frame', kind: 'f', hour: 0, buffer: buf }, [buf]);
    const steps = Math.round(every / dt), nout = Math.round(m.hours / m.every);
    for (let o = 1; o <= nout; o++) {
      if (w.ngm_w_step(steps)) throw new Error('the integration became unstable near hour ' + o * m.every);
      buf = frame(w, 0, meta, all);
      self.postMessage({ type: 'frame', kind: 'f', hour: o * m.every, buffer: buf, seconds: (performance.now() - t0) / 1000 }, [buf]);
    }
    self.postMessage({ type: 'done', seconds: (performance.now() - t0) / 1000 });
  } catch (err) {
    self.postMessage({ type: 'error', message: String(err && err.message ? err.message : err) });
  }
};
