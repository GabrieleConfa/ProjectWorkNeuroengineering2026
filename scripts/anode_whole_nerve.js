// anode_whole_nerve.js - how much DC anode current blocks the APs of the WHOLE nerve toward the brain (the antidromic block the
// device is meant for)? Same engine, pulse shapes, timing and classification as the viewer (Stimulate, anode return = local).
//
// Stimulus A: every contact of the muscle-side stations (z +4.3 ... +10.3 mm, contacts 25-48) at I_A (default -15 uA, 100 us),
// which fires every fibre of the nerve. Anodes B on the brain side, each with its local return (same lead, next station toward the
// brain, opposite current): one contact of station 1 (z -8.3 mm, contacts 7-12), the ring of station 1, the rings of stations 1 + 2.
// B: trapezoid from 0.2 ms, ramp 2 ms; A 4 ms into the plateau; B held until 1.4 ms after A. Every 3rd fibre (as the viewer).
// Per fibre that A alone sends to the brain end (node at -29 mm): excite (B alone arrives there in the window), pass, block
// (A + B fires >= 3 nodes within 4 mm of a cathode and does not arrive), silent.
// Output: results/block/anode_whole_nerve.csv (config, anodes, I_anode_uA, fascicle, n, pass, block, silent, excite)
// SET=infasc: single anodes with the tip inside a fascicle instead (-> anode_whole_nerve_infasc.csv).
// Run: node scripts/anode_whole_nerve.js [workers]     (I_A=-20 to change the stimulus)
const fs = require('fs'), path = require('path'), zlib = require('zlib'), vm = require('vm');
const { Worker, isMainThread, parentPort, workerData } = require('worker_threads');
const ROOT = path.join(__dirname, '..');

function load() {
  const MRG = require(path.join(ROOT, 'viewer', 'mrg_fibre.js'));
  const html = fs.readFileSync(path.join(ROOT, 'viewer', 'index.html'), 'utf8');
  const shapeFn = new Function(html.slice(html.indexOf('function shapeFn(sh)'), html.indexOf('const LIVE_WORKER_SRC')) + '; return shapeFn;')();
  let d = null; vm.runInNewContext(fs.readFileSync(path.join(ROOT, 'results', 'viewer', 'UA01', 'fibres.js'), 'utf8'), { NV: { setFibres: (x) => { d = x; } } });
  const raw = zlib.gunzipSync(Buffer.from(d.data, 'base64'));
  const q = new Int16Array(raw.buffer, raw.byteOffset, raw.byteLength / 2), row = {}; d.contacts.forEach((c, k) => { row[c] = k; });
  const prof = (cur) => { const n = d.nFibres * d.nZ, out = new Float32Array(n); for (const [id, I] of Object.entries(cur)) { const b = row[id] * n, k = d.scale[row[id]] * I * 1e-6; for (let i = 0; i < n; i++) out[i] += q[b + i] * k; } return out; };
  const sim = (profs, shapes, tStop, fibres) => MRG.run({ nFibres: d.nFibres, nNodes: d.nNodes, tStop_ms: tStop, diam_um: d.diam_um, zProf_mm: d.zProf_mm,
    zFirstNode_mm: d.zFirstNode_mm, fibres, maxAmps: profs.map(() => 1), channels: profs.map((p, i) => ({ prof: p, amp: shapeFn(shapes[i]), hf: false })) }).events;
  const nodeAt = (z) => d.z_nodes_mm.reduce((b, zz, i) => (Math.abs(zz - z) < Math.abs(d.z_nodes_mm[b] - z) ? i : b), 0);
  return { d, prof, sim, nodeAt, row };
}

const TB = 0.2, RAMP = 2, DELAY = 4, WA = 0.1, TA = TB + RAMP + DELAY, HOLD = DELAY + 1.4 + WA, TSTOP = TB + 2 * RAMP + HOLD + 0.5;
const IA = +(process.env.I_A || -15);
const CATH = Object.fromEntries(Array.from({ length: 24 }, (_, k) => [25 + k, IA]));
const shA = { type: 'rect', t0: TA, w: WA }, shB = { type: 'trap', t0: TB, rise: RAMP, hold: HOLD, fall: RAMP };

function runTask(L, t) {
  const { d, prof, sim, nodeAt } = L;
  const end = nodeAt(-29), zc = Object.keys(CATH).map((c) => d.contact_z_mm[L.row[c]]);
  const near = new Set(d.z_nodes_mm.map((z, n) => (zc.some((x) => Math.abs(z - x) < 4) ? n : -1)).filter((n) => n >= 0));
  const pA = prof(CATH), pB = prof(t.B);
  const a = sim([pA], [shA], TSTOP, t.fibres), b = sim([pB], [shB], TSTOP, t.fibres), ab = sim([pA, pB], [shA, shB], TSTOP, t.fibres);
  const at = (e, f) => { for (let k = 0; k < e.f.length; k++) if (e.f[k] === f && e.n[k] === end && e.t[k] >= TA && e.t[k] < TA + 1.2) return true; return false; };
  const fired = (e, f) => { const s = new Set(); for (let k = 0; k < e.f.length; k++) if (e.f[k] === f && e.t[k] >= TA && e.t[k] < TA + 0.4 && near.has(e.n[k])) s.add(e.n[k]); return s.size; };
  const res = {};
  for (const f of t.fibres) {
    if (!at(a, f)) continue;
    const r = (res[d.fascicle[f]] = res[d.fascicle[f]] || { n: 0, pass: 0, block: 0, silent: 0, excite: 0 });
    r.n++;
    if (at(b, f)) r.excite++; else if (at(ab, f)) r.pass++; else if (fired(ab, f) >= 3) r.block++; else r.silent++;
  }
  return res;
}

if (!isMainThread) {
  const L = load();
  parentPort.on('message', (t) => parentPort.postMessage({ id: t.id, res: runTask(L, t) }));
} else {
  const nW = +(process.argv[2] || 4);
  const L = load(), { d } = L;
  const fibres = [...Array(d.nFibres).keys()].filter((f) => f % 3 === 0);
  const tasks = [];
  const withReturns = (anodes) => {          // local return: same lead, next station toward the brain not used by A or B
    const B = { ...anodes };
    for (const id of Object.keys(anodes).map(Number)) {
      const s = Math.floor((id - 1) / 6), k = (id - 1) % 6;
      for (let s2 = s - 1; s2 >= 0; s2--) { const r = 6 * s2 + k + 1; if (anodes[r] === undefined && CATH[r] === undefined) { B[r] = (B[r] || 0) - anodes[id]; break; } }
    }
    return B;
  };
  if (process.env.FIRST) tasks.push({ config: `single AS${process.env.FIRST}`, anodes: { [+process.env.FIRST]: 160 }, I: 160 });
  const INF = process.env.SET === 'infasc';   // SET=infasc: single anodes whose tip is inside a fascicle (13 F3, 19 F3, 20 F7, 22 F1)
  if (INF) for (const I of [40, 80, 160, 320]) for (const c of [13, 19, 20, 22]) tasks.push({ config: `single AS${c} (in a fascicle)`, anodes: { [c]: I }, I });
  if (!INF) for (const I of [40, 80, 160, 320, 640, 1000]) for (let c = 7; c <= 12; c++) tasks.push({ config: `single AS${c}`, anodes: { [c]: I }, I });
  if (!INF) for (const I of [20, 40, 80, 160, 320]) tasks.push({ config: 'ring z -8.3 (AS7-12)', anodes: Object.fromEntries([7, 8, 9, 10, 11, 12].map((c) => [c, I])), I });
  if (!INF) for (const I of [20, 40, 80, 160, 320]) tasks.push({ config: 'rings z -8.3 and -6.3 (AS7-18)', anodes: Object.fromEntries([7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18].map((c) => [c, I])), I });
  if (process.env.LIMIT) tasks.splice(+process.env.LIMIT);
  tasks.forEach((t, i) => { t.id = i; t.B = withReturns(t.anodes); t.fibres = fibres; });
  console.log(`stimulus ${IA} uA on contacts 25-48; ${tasks.length} configurations, ${fibres.length} fibres, ${nW} workers`);
  const out = [], t0 = Date.now(); let next = 0, done = 0;
  const write = () => {
    const lines = ['config,anodes,I_anode_uA,I_stimulus_uA,fascicle,n,pass,block,silent,excite'];
    for (const { t, res } of out.sort((x, y) => x.t.id - y.t.id)) {
      const all = { n: 0, pass: 0, block: 0, silent: 0, excite: 0 };
      for (const [k, r] of Object.entries(res)) { lines.push([`"${t.config}"`, `"${Object.entries(t.B).map(([c, I]) => `${c}:${I}`).join(' ')}"`, t.I, IA, k, r.n, r.pass, r.block, r.silent, r.excite].join(',')); for (const x in all) all[x] += r[x]; }
      lines.push([`"${t.config}"`, `"${Object.entries(t.B).map(([c, I]) => `${c}:${I}`).join(' ')}"`, t.I, IA, 'all', all.n, all.pass, all.block, all.silent, all.excite].join(','));
    }
    fs.writeFileSync(path.join(ROOT, 'results', 'block', INF ? 'anode_whole_nerve_infasc.csv' : 'anode_whole_nerve.csv'), lines.join('\n') + '\n');
  };
  for (let w = 0; w < nW; w++) {
    const W = new Worker(__filename);
    const feed = () => { if (next < tasks.length) W.postMessage(tasks[next++]); else W.terminate(); };
    W.on('message', (m) => {
      out.push({ t: tasks[m.id], res: m.res }); done++;
      const el = (Date.now() - t0) / 1000; console.log(`${done}/${tasks.length}  ${el.toFixed(0)} s`);
      if (done === tasks.length || done % 6 === 0) write();
      feed();
    });
    feed();
  }
}
