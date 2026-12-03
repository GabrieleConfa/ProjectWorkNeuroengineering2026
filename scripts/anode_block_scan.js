// anode_block_scan.js - when does a DC anode block the AP of a stimulus? Scan with the engine of the viewer (viewer/mrg_fibre.js,
// MRG fibre on the FEM potentials of results/viewer/UA01/fibres.js), the same pulse shapes and the same superposition of contacts.
//
// For each cathode (stimulus A, one 100 us pulse) the fibres that A alone fires are simulated again with anodes B (a trapezoid:
// ramp, plateau, ramp) and alone with B. B starts at 0.2 ms, A comes `delay` ms after the plateau of B starts, B stays on until
// 1.5 ms after A (the APs have left the 70 mm nerve). Each fibre and each direction (muscle +29 mm, brain -29 mm) where A alone
// arrives is classified:
//   excite : B alone sends an AP to that end in the same window (tA ... tA+1.2 ms): the anodes fire the fibre themselves during the plateau
//            (virtual cathodes on the flanks of the anode), so no clean block whatever A does
//   pass   : with A + B an AP arrives at that end in tA ... tA+1.2 ms
//   block  : A fires the fibre at the cathode (AP at >= 3 nodes within 4 mm of the cathode, tA ... tA+0.4 ms) and it does not arrive
//   silent : A does not even fire the fibre (the anodes raised the threshold under the cathode, or the fibre is refractory after
//            the switch-on volley of the anodes)
// Anode sets: the 6 contacts of one station (ring), the 2 contacts of the cathode's lead and its neighbour at that station (pair),
// the contact of the cathode's lead at that station (single). Currents per contact.
// With SCAN=local every anode gets a local return (same lead, next station away from the cathode, opposite current; the viewer's
// default), ramp 2 ms, stimulus 4 ms into the plateau.
// With SCAN=cuff the anodes are the 2 cuff pads of a station (contacts 5-6 of each station, on the nerve surface) at 40-640 uA.
// Output: results/block/anode_scan.csv, anode_scan_cuff.csv (one line per configuration and fascicle).
// Run: node scripts/anode_block_scan.js [workers]      SCAN=cuff node scripts/anode_block_scan.js [workers]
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

const TB = 0.2, WA = 0.1;

function runTask(L, t) {
  const { d, prof, sim, nodeAt } = L;
  const ends = { muscle: nodeAt(29), brain: nodeAt(-29) };
  const zc = d.contact_z_mm[L.row[t.cathode]];
  const near = d.z_nodes_mm.map((z, n) => (Math.abs(z - zc) < 4 ? n : -1)).filter((n) => n >= 0);
  const tA = TB + t.ramp + t.delay, hold = t.delay + 1.5, tStop = TB + 2 * t.ramp + hold + 0.5;
  const shA = { type: 'rect', t0: tA, w: WA }, shB = { type: 'trap', t0: TB, rise: t.ramp, hold, fall: t.ramp };
  const pA = prof({ [t.cathode]: t.I_A }), pB = prof(t.anodes);
  const a = sim([pA], [shA], tStop, t.fibres), b = sim([pB], [shB], tStop, t.fibres), ab = sim([pA, pB], [shA, shB], tStop, t.fibres);
  const at = (e, f, n, lo, hi) => { for (let k = 0; k < e.f.length; k++) if (e.f[k] === f && e.n[k] === n && e.t[k] >= lo && e.t[k] < hi) return true; return false; };
  const fired = (e, f) => { const s = new Set(); for (let k = 0; k < e.f.length; k++) if (e.f[k] === f && e.t[k] >= tA && e.t[k] < tA + 0.4 && near.includes(e.n[k])) s.add(e.n[k]); return s.size; };
  const res = {};
  for (const f of t.fibres) {
    const k = d.fascicle[f];
    for (const [dir, n] of Object.entries(ends)) {
      if (!at(a, f, n, tA, tA + 1.2)) continue;
      const r = (res[k] = res[k] || { muscle: { n: 0, pass: 0, block: 0, silent: 0, excite: 0 }, brain: { n: 0, pass: 0, block: 0, silent: 0, excite: 0 } })[dir];
      r.n++;
      if (at(b, f, n, tA, tA + 1.2)) r.excite++;          // B alone fires the fibre during the plateau (its switch-on volley is earlier: see silent)
      else if (at(ab, f, n, tA, tA + 1.2)) r.pass++;
      else if (fired(ab, f) - fired(b, f) >= 3 || fired(ab, f) >= 3) r.block++;
      else r.silent++;
    }
  }
  return res;
}

if (!isMainThread) {
  const L = load();
  parentPort.on('message', (t) => parentPort.postMessage({ id: t.id, res: runTask(L, t) }));
} else {
  const nW = +(process.argv[2] || 3);
  const L = load(), { d } = L;
  const station = (c) => Math.floor((c - 1) / 6), idx = (c) => (c - 1) % 6;
  const CATH = [[20, -70], [2, -70], [25, -100]];
  const CUFF = process.env.SCAN === 'cuff', LOCAL = process.env.SCAN === 'local';   // SCAN=local: every anode with a local return (as the viewer)               // SCAN=cuff: anodes = the 2 cuff pads (surface) of a station, or of all stations on one side
  const CUR = CUFF ? [40, 80, 160, 320, 640] : LOCAL ? [20, 40, 80, 160, 320] : [10, 20, 40, 80, 160], RAMP = LOCAL ? [2] : [0.3, 5], DELAY = LOCAL ? [4] : [1.3, 4];
  const tasks = [];
  for (const [c, IA] of CATH) {
    // fibres that A alone fires (one pulse at 1.2 ms), all 392 fibres
    const ev = L.sim([L.prof({ [c]: IA })], [{ type: 'rect', t0: 1.2, w: WA }], 4.5, null);
    const all = [...new Set(ev.f)].sort((x, y) => x - y), step = Math.max(1, Math.ceil(all.length / 40));
    const fibres = all.filter((_, i) => i % step === 0);                 // at most 40 fibres per cathode (every n-th of those A fires)
    console.log(`cathode ${c} (${IA} uA): fires ${all.length} fibres, ${fibres.length} simulated`);
    for (let s = 0; s < 8; s++) {
      if (s === station(c)) continue;
      const base = 6 * s + 1, same = base + idx(c), nb = base + ((idx(c) + 1) % 6);
      const sets = CUFF ? { cuff2: [base + 4, base + 5] } : LOCAL ? { single_local: [same], pair_local: [same, nb] } : { single: [same], pair: [same, nb], ring: [0, 1, 2, 3, 4, 5].map((k) => base + k) };
      for (const [kind, ids] of Object.entries(sets)) for (const I of CUR) for (const ramp of RAMP) for (const delay of DELAY)
      {
        const anodes = Object.fromEntries(ids.map((i) => [i, I]));
        if (LOCAL) {                          // return of each anode: same lead, next station away from the cathode, opposite current (viewer rule)
          const dir = d.contact_z_mm[L.row[base]] >= d.contact_z_mm[L.row[c]] ? 1 : -1;
          // same rule as the viewer: never between the cathode and the anode; else shared by the free contacts at the anode's
          // station or beyond; else monopolar
          const isFree = (cc) => anodes[cc] === undefined && ids.indexOf(cc) < 0 && cc !== c;
          const ret = {};
          for (const id of ids) {
            let r = null;
            for (let s2 = s + dir; s2 >= 0 && s2 <= 7; s2 += dir) { const cc = 6 * s2 + idx(id) + 1; if (isFree(cc)) { r = cc; break; } }
            if (r) { ret[r] = (ret[r] || 0) - I; continue; }
            const cand = []; for (let cc = 1; cc <= 48; cc++) if (isFree(cc) && (Math.floor((cc - 1) / 6) - s) * dir >= 0) cand.push(cc);
            for (const cc of cand) ret[cc] = (ret[cc] || 0) - I / cand.length;
          }
          for (const [r, v] of Object.entries(ret)) anodes[r] = (anodes[r] || 0) + v;
        }
        tasks.push({ id: tasks.length, cathode: c, I_A: IA, station: s, z_anode_mm: d.contact_z_mm[L.row[base]], kind, anodes, I, ramp, delay, fibres });
      }
    }
  }
  if (process.env.LIMIT) tasks.splice(+process.env.LIMIT);
  console.log(`${tasks.length} configurations, ${nW} workers`);
  const out = [], t0 = Date.now(); let next = 0, done = 0;
  const csv = path.join(ROOT, 'results', 'block', CUFF ? 'anode_scan_cuff.csv' : LOCAL ? 'anode_scan_local.csv' : 'anode_scan.csv');
  const write = () => {
    const head = 'cathode,I_cathode_uA,anode_station,z_anode_mm,z_cathode_mm,anodes,n_anodes,I_anode_uA,ramp_ms,delay_ms,fascicle,direction,n,pass,block,silent,excite';
    const lines = [head];
    for (const { t, res } of out.sort((x, y) => x.t.id - y.t.id)) for (const [k, r] of Object.entries(res)) for (const dir of ['muscle', 'brain']) {
      const v = r[dir]; if (!v.n) continue;
      lines.push([t.cathode, t.I_A, t.station, t.z_anode_mm, d.contact_z_mm[L.row[t.cathode]], t.kind, Object.keys(t.anodes).length, t.I, t.ramp, t.delay, k, dir, v.n, v.pass, v.block, v.silent, v.excite].join(','));
    }
    fs.writeFileSync(csv, lines.join('\n') + '\n');
  };
  for (let w = 0; w < nW; w++) {
    const W = new Worker(__filename);
    const feed = () => { if (next < tasks.length) W.postMessage(tasks[next++]); else W.terminate(); };
    W.on('message', (m) => {
      out.push({ t: tasks[m.id], res: m.res }); done++;
      if (done % 20 === 0 || done === tasks.length) { const el = (Date.now() - t0) / 1000; console.log(`${done}/${tasks.length}  ${el.toFixed(0)} s, ~${((tasks.length - done) * el / done / 60).toFixed(0)} min left`); write(); }
      feed();
    });
    feed();
  }
}
