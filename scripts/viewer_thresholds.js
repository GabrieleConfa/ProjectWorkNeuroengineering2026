// viewer_thresholds.js - cathodic thresholds of every contact, with the engine of the viewer (viewer/mrg_fibre.js on the FEM
// potentials of results/viewer/UA01/fibres.js, one rectangular pulse, as the Stimulate button).
//
// For each contact (monopolar cathode) and each simulated fibre: the lowest current that sends an AP to BOTH ends of the nerve
// (nodes at +-29 mm), found by bisection on a log scale (1 uA ... 4 mA, 12 steps, about 2 %). Fibres do not interact, so all the
// fibres of a contact are bisected together: each step runs one simulation per distinct trial current.
// Output: results/viewer/UA01/thresholds_<w>us.csv  (contact, fibre, fascicle, threshold_uA; empty = above 4 mA)
//         results/viewer/UA01/thresholds_<w>us_summary.csv (per contact and fascicle: first fibre, 50 %, 100 % of the fibres)
// Options: W=<pulse us> (default 100), STEP=<every n-th fibre> (default 3, as the viewer), CONTACTS=1,2,3
// Run: node scripts/viewer_thresholds.js [workers]
const fs = require('fs'), path = require('path'), zlib = require('zlib'), vm = require('vm');
const { Worker, isMainThread, parentPort } = require('worker_threads');
const ROOT = path.join(__dirname, '..');

function load() {
  const MRG = require(path.join(ROOT, 'viewer', 'mrg_fibre.js'));
  const html = fs.readFileSync(path.join(ROOT, 'viewer', 'index.html'), 'utf8');
  const shapeFn = new Function(html.slice(html.indexOf('function shapeFn(sh)'), html.indexOf('const LIVE_WORKER_SRC')) + '; return shapeFn;')();
  let d = null; vm.runInNewContext(fs.readFileSync(path.join(ROOT, 'results', 'viewer', 'UA01', 'fibres.js'), 'utf8'), { NV: { setFibres: (x) => { d = x; } } });
  const raw = zlib.gunzipSync(Buffer.from(d.data, 'base64'));
  const q = new Int16Array(raw.buffer, raw.byteOffset, raw.byteLength / 2), row = {}; d.contacts.forEach((c, k) => { row[c] = k; });
  const prof = (cur) => { const n = d.nFibres * d.nZ, out = new Float32Array(n); for (const [id, I] of Object.entries(cur)) { const b = row[id] * n, k = d.scale[row[id]] * I * 1e-6; for (let i = 0; i < n; i++) out[i] += q[b + i] * k; } return out; };
  const nodeAt = (z) => d.z_nodes_mm.reduce((b, zz, i) => (Math.abs(zz - z) < Math.abs(d.z_nodes_mm[b] - z) ? i : b), 0);
  // which of `fibres` send an AP to both ends with contact c at current I (uA, negative = cathode)
  const fires = (c, I, w, fibres) => {
    const ev = MRG.run({ nFibres: d.nFibres, nNodes: d.nNodes, tStop_ms: 2.6, diam_um: d.diam_um, zProf_mm: d.zProf_mm, zFirstNode_mm: d.zFirstNode_mm,
      fibres, maxAmps: [1], channels: [{ prof: prof({ [c]: I }), amp: shapeFn({ type: 'rect', t0: 0.2, w: w / 1000 }), hf: false }] }).events;
    const a = nodeAt(-29), b = nodeAt(29), A = new Set(), B = new Set();
    for (let k = 0; k < ev.f.length; k++) { if (ev.n[k] === a) A.add(ev.f[k]); if (ev.n[k] === b) B.add(ev.f[k]); }
    return new Set(fibres.filter((f) => A.has(f) && B.has(f)));
  };
  return { d, fires };
}

const LO = 1, HI = 4000, STEPS = 12;

function contactThresholds(L, c, w, fibres) {
  // upper bracket: 4 mA, or 0.4 mA for the fibres that a very strong cathode no longer sends through (block by the virtual
  // anodes next to the cathode, at high current)
  const top4 = L.fires(c, -HI, w, fibres), top04 = L.fires(c, -HI / 10, w, fibres);
  const top = new Set([...top4, ...top04]);
  const lo = {}, hi = {};
  for (const f of fibres) { lo[f] = Math.log(LO); hi[f] = Math.log(top04.has(f) ? HI / 10 : HI); }
  const live = fibres.filter((f) => top.has(f));
  for (let s = 0; s < STEPS; s++) {
    const groups = new Map();                       // trial current (rounded) -> fibres
    for (const f of live) { const m = Math.exp((lo[f] + hi[f]) / 2), key = m.toPrecision(4); if (!groups.has(key)) groups.set(key, []); groups.get(key).push(f); }
    for (const [key, fs] of groups) { const ok = L.fires(c, -Number(key), w, fs); for (const f of fs) { if (ok.has(f)) hi[f] = Math.log(Number(key)); else lo[f] = Math.log(Number(key)); } }
  }
  return Object.fromEntries(fibres.map((f) => [f, top.has(f) ? Math.exp(hi[f]) : null]));
}

if (!isMainThread) {
  const L = load();
  parentPort.on('message', (t) => parentPort.postMessage({ c: t.c, th: contactThresholds(L, t.c, t.w, t.fibres) }));
} else {
  const nW = +(process.argv[2] || 4), W_US = +(process.env.W || 100), STEP = +(process.env.STEP || 3);
  const L = load(), { d } = L;
  const fibres = [...Array(d.nFibres).keys()].filter((f) => f % STEP === 0);
  const contacts = process.env.CONTACTS ? process.env.CONTACTS.split(',').map(Number) : d.contacts.slice();
  console.log(`${contacts.length} contacts, ${fibres.length} fibres, pulse ${W_US} us, ${nW} workers`);
  const res = {}, t0 = Date.now(); let next = 0, done = 0;
  const finish = () => {
    const tag = `thresholds_${W_US}us`, dir = path.join(ROOT, 'results', 'viewer', 'UA01');
    const lines = ['contact,fibre,fascicle,threshold_uA'], sum = ['contact,fascicle,n_fibres,first_uA,median_uA,all_uA,n_above_4mA'];
    const q = (v, p) => { const s = v.slice().sort((a, b) => a - b); return s[Math.min(s.length - 1, Math.ceil(p * s.length) - 1)]; };
    for (const c of contacts) {
      const byF = {};
      for (const f of fibres) { const th = res[c][f]; lines.push([c, f, d.fascicle[f], th == null ? '' : th.toFixed(2)].join(',')); (byF[d.fascicle[f]] = byF[d.fascicle[f]] || []).push(th); }
      const all = Object.values(byF).flat();
      for (const [k, v] of [...Object.entries(byF), ['all', all]]) {
        const ok = v.filter((x) => x != null), n = v.length;
        sum.push([c, k, n, ok.length ? Math.min(...ok).toFixed(1) : '', ok.length >= n / 2 ? q(ok, 0.5 * n / ok.length).toFixed(1) : '', ok.length === n ? Math.max(...ok).toFixed(1) : '', n - ok.length].join(','));
      }
    }
    fs.writeFileSync(path.join(dir, tag + '.csv'), lines.join('\n') + '\n');
    fs.writeFileSync(path.join(dir, tag + '_summary.csv'), sum.join('\n') + '\n');
    console.log('wrote', path.join(dir, tag + '_summary.csv'));
  };
  for (let w = 0; w < Math.min(nW, contacts.length); w++) {
    const Wk = new Worker(__filename);
    const feed = () => { if (next < contacts.length) Wk.postMessage({ c: contacts[next++], w: W_US, fibres }); else Wk.terminate(); };
    Wk.on('message', (m) => {
      res[m.c] = m.th; done++;
      const el = (Date.now() - t0) / 1000; console.log(`contact ${m.c} done (${done}/${contacts.length}, ${el.toFixed(0)} s)`);
      if (done === contacts.length) finish();
      feed();
    });
    feed();
  }
}
