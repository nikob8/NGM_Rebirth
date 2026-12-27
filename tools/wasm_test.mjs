// Run the WebAssembly build under Node and compare with the native program.
import fs from 'node:fs';
const bytes = fs.readFileSync('web/ngm.wasm');
const env = { sin: Math.sin, cos: Math.cos, tan: Math.tan, exp: Math.exp, log: Math.log, pow: Math.pow, atan2: Math.atan2, asin: Math.asin, atan: Math.atan };
const { instance } = await WebAssembly.instantiate(bytes, { env });
const w = instance.exports;
console.log('exports:', Object.keys(w).filter(k => k.startsWith('ngm_w')).join(' '));
const an = fs.readFileSync(process.argv[2] || 'cases/superstorm93/analysis_000.ngma');
w.ngm_w_reset();
const original = process.argv[3] === 'original';           // node tools/wasm_test.mjs <analysis> original
w.ngm_w_config(original ? 2 : 4, -1, -1, -1, -1);          // the grids that go with each version
if (original) w.ngm_w_numerics(1);
const p = w.ngm_w_alloc(an.length);
new Uint8Array(w.memory.buffer, p, an.length).set(an);
let rc = w.ngm_w_init_analysis(p, an.length);
console.log('init rc', rc, 'grids', w.ngm_w_ngrids(), 'dt', w.ngm_w_grid(0, 5));
const gi = w.ngm_w_ngrids() - 1, nx = w.ngm_w_grid(gi, 0), ny = w.ngm_w_grid(gi, 1);
const t0 = Date.now();
for (let h = 12; h <= 48; h += 12) {
  const blown = w.ngm_w_step(Math.round(12 * 3600 / w.ngm_w_grid(0, 5)));
  const ptr = w.ngm_w_diag(0, gi, 0);
  const f = new Float32Array(w.memory.buffer, ptr, nx * ny);
  let mn = 1e9;
  for (let j = 9; j < ny - 9; j++) for (let i = 9; i < nx - 9; i++) mn = Math.min(mn, f[j * nx + i]);
  console.log(`+${h} h  blown ${blown}  min MSLP on the inner grid ${mn.toFixed(1)} hPa  ${((Date.now() - t0) / 1000).toFixed(1)} s  mem ${(w.memory.buffer.byteLength / 1048576).toFixed(0)} MB`);
}
