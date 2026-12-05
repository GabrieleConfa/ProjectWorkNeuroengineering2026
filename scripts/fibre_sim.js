// fibre_sim.js - shared loader for the Node studies that run the viewer's fibre model (viewer/mrg_fibre.js) on the FEM potentials
// exported for the viewer (results/viewer/UA01/fibres.js: potential along 392 fibres for 1 uA on each of the 48 contacts).
//   load()  -> { d, row, prof(cur, scaleOf), sim(profs, shapes, tStop, fibres, extra), nodeAt(z) }
//   byFibre(events) -> Map fibre -> [[node, t], ...] sorted by time
// prof: potential [V] along every fibre for the contact currents cur = { id: uA } (superposition; the return of a net current is
// the grounded outer boundary of the FEM model). sim: one MRG run, one channel per profile, shapes as in the viewer (shapeFn).
const fs = require('fs'), path = require('path'), zlib = require('zlib'), vm = require('vm');
const ROOT = path.join(__dirname, '..');

function load(patient = 'UA01') {
  const MRG = require(path.join(ROOT, 'viewer', 'mrg_fibre.js'));
  const html = fs.readFileSync(path.join(ROOT, 'viewer', 'index.html'), 'utf8');
  const shapeFn = new Function(html.slice(html.indexOf('function shapeFn(sh)'), html.indexOf('const LIVE_WORKER_SRC')) + '; return shapeFn;')();
  let d = null;
  vm.runInNewContext(fs.readFileSync(path.join(ROOT, 'results', 'viewer', patient, 'fibres.js'), 'utf8'), { NV: { setFibres: (x) => { d = x; } } });
  const raw = zlib.gunzipSync(Buffer.from(d.data, 'base64'));
  const q = new Int16Array(raw.buffer, raw.byteOffset, raw.byteLength / 2), row = {};
  d.contacts.forEach((c, k) => { row[c] = k; });
  const nZ = d.nZ;
  const prof = (cur, scaleOf) => {
    const n = d.nFibres * nZ, out = new Float32Array(n);
    for (const [id, I] of Object.entries(cur)) {
      if (!I) continue;
      const b = row[id] * n, k = d.scale[row[id]] * I * 1e-6;
      for (let i = 0; i < n; i++) out[i] += q[b + i] * k;
    }
    if (scaleOf) for (let f = 0; f < d.nFibres; f++) { const s = scaleOf(f); for (let j = 0; j < nZ; j++) out[f * nZ + j] *= s; }
    return out;
  };
  // extra: further options of MRG.run, e.g. probe: { t_ms, nodes } (membrane voltage of those nodes at t_ms, in events.probe)
  const sim = (profs, shapes, tStop, fibres, extra = {}) => MRG.run(Object.assign({ nFibres: d.nFibres, nNodes: d.nNodes, tStop_ms: tStop,
    diam_um: d.diam_um, zProf_mm: d.zProf_mm, zFirstNode_mm: d.zFirstNode_mm, fibres, maxAmps: profs.map(() => 1),
    vThr_mV: -20, dvdtMin_mV_ms: 100,   // AP detection of the viewer (DC shapes)
    channels: profs.map((p, i) => ({ prof: p, amp: shapeFn(shapes[i]), hf: false })) }, extra)).events;
  const nodeAt = (z) => d.z_nodes_mm.reduce((b, zz, i) => (Math.abs(zz - z) < Math.abs(d.z_nodes_mm[b] - z) ? i : b), 0);
  return { d, row, prof, sim, nodeAt };
}

function byFibre(ev) {
  const m = new Map();
  for (let k = 0; k < ev.f.length; k++) { if (!m.has(ev.f[k])) m.set(ev.f[k], []); m.get(ev.f[k]).push([ev.n[k], ev.t[k]]); }
  for (const v of m.values()) v.sort((a, b) => a[1] - b[1]);
  return m;
}

module.exports = { load, byFibre, ROOT };
