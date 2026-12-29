// Run the WebAssembly builds under Node, to compare them with the native program and with each other.
//
//   node tools/wasm_test.mjs [analysis] [original] [threads=4] [hours=48]
//
// The first line of the result is the deepest low on the inner grid.  The code at the end stands for all fields of the
// last hour: it has to be the same for any number of threads, on which the build for several processor cores runs.
import fs from 'node:fs';
import { createHash } from 'node:crypto';
import { fileURLToPath } from 'node:url';
import { Worker, isMainThread, parentPort, workerData } from 'node:worker_threads';

const math = { sin: Math.sin, cos: Math.cos, tan: Math.tan, exp: Math.exp, log: Math.log, pow: Math.pow, atan2: Math.atan2, asin: Math.asin, atan: Math.atan };

function help({ module, memory, id }) {                     // what a helper of web/worker.js does
  const w = new WebAssembly.Instance(module, { env: { ...math, memory } }).exports;
  w.__stack_pointer.value = w.ngm_w_stack(id);
  parentPort.postMessage('ready');
  w.ngm_w_help(id);
}

async function run(args) {
  const number = (name, usual) => Number((args.find((a) => a.startsWith(name + '=')) || '=' + usual).split('=')[1]);
  const threads = number('threads', 1), hours = number('hours', 48), original = args.includes('original');
  const analysis = args.find((a) => a !== 'original' && !a.includes('=')) || 'cases/superstorm93/analysis_000.ngma';

  const module = new WebAssembly.Module(fs.readFileSync(threads > 1 ? 'web/ngm-threads.wasm' : 'web/ngm.wasm'));
  const shared = threads > 1 ? new WebAssembly.Memory({ initial: 512, maximum: 12288, shared: true }) : null;
  const w = new WebAssembly.Instance(module, { env: shared ? { ...math, memory: shared } : math }).exports, memory = shared || w.memory;
  const helpers = Array.from({ length: threads - 1 }, (_, i) => new Worker(fileURLToPath(import.meta.url), { workerData: { module, memory, id: i + 1 } }));
  await Promise.all(helpers.map((h) => new Promise((ready, failed) => { h.once('message', ready); h.once('error', failed); })));
  if (threads > 1) w.ngm_w_threads(threads);

  const an = fs.readFileSync(analysis);
  w.ngm_w_reset();
  w.ngm_w_config(original ? 2 : 6, -1, -1, -1, -1);          // the grids that go with each version
  if (original) w.ngm_w_numerics(1);
  const p = w.ngm_w_alloc(an.length);
  new Uint8Array(memory.buffer, p, an.length).set(an);
  const rc = w.ngm_w_init_analysis(p, an.length);
  console.log(`${analysis}, ${original ? 'original' : 'modern'}, ${threads} thread${threads > 1 ? 's' : ''}: init ${rc}, ${w.ngm_w_ngrids()} grids, ${w.ngm_w_nlayers()} layers, dt ${w.ngm_w_grid(0, 5)} s`);
  const gi = w.ngm_w_ngrids() - 1, nx = w.ngm_w_grid(gi, 0), ny = w.ngm_w_grid(gi, 1), every = Math.min(12, hours), t0 = Date.now();
  for (let h = every; h <= hours; h += every) {
    const blown = w.ngm_w_step(Math.round(every * 3600 / w.ngm_w_grid(0, 5)));
    const q = w.ngm_w_diag(0, gi, 0), f = new Float32Array(memory.buffer, q, nx * ny);      // in this order: the first may move the memory
    let mn = 1e9;
    for (let j = 9; j < ny - 9; j++) for (let i = 9; i < nx - 9; i++) mn = Math.min(mn, f[j * nx + i]);
    console.log(`+${h} h  blown ${blown}  min MSLP on the inner grid ${mn.toFixed(1)} hPa  ${((Date.now() - t0) / 1000).toFixed(1)} s  mem ${(memory.buffer.byteLength / 1048576).toFixed(0)} MB`);
  }
  const code = createHash('sha256');
  for (let g = 0; g < w.ngm_w_ngrids(); g++) {
    for (let k = 0; k < w.ngm_w_nfields(); k++) {
      const q = w.ngm_w_diag(0, g, k);
      code.update(new Uint8Array(memory.buffer, q, 4 * w.ngm_w_grid(g, 0) * w.ngm_w_grid(g, 1)).slice());
    }
  }
  console.log('all fields: ' + code.digest('hex').slice(0, 16));
  for (const h of helpers) await h.terminate();
}

if (isMainThread) await run(process.argv.slice(2)); else help(workerData);
