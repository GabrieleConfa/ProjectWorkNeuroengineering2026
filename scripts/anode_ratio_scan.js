// anode_ratio_scan.js - one cathode, one anode: how does the outcome depend on the anode/cathode current ratio?
//
// Question (from the lab): with a single cathode and a single anode, an AP can appear beyond the anode once the anode current is
// roughly 1.5-2 times the cathode current. Where and when does it start, and what sets the ratio?
//
// Model: the engine of the viewer (viewer/mrg_fibre.js, MRG 10 um fibre, double cable) on the FEM potentials of
// results/viewer/UA01/fibres.js (1 uA per contact, superposed; the return is the grounded outer boundary, so with a ratio != 1 the
// net current (r - 1) * Ic leaves through the grounded boundary, i.e. out of the cuff ends).
//
// Pairs: cathode at station -1 (z = -4.3 mm) and an anode on the same lead at -6.3 / -8.3 / -10.3 mm (2 / 4 / 6 mm, toward the
// brain) or at +4.3 mm (8.6 mm, toward the muscle, across the centre of the device). Two contact types: shank (intraneural) and
// cuff pad (nerve surface).
// Timing paradigms (cathode: one 0.1 ms pulse at tA in every case):
//   P  anode pulse 0.1 ms, simultaneous with the cathode (plain bipolar pulse with unequal currents)
//   W  anode pulse 0.5 ms, starting with the cathode (the anode outlasts the transit of the AP under it)
//   D  DC anode as in the viewer: 2 ms ramp, the cathode 4 ms into the plateau
// Cathode currents: the currents at which the cathode alone recruits 10 / 25 / 50 / 75 % of the fibres (from the thresholds).
//
// Per fibre, the APs of the combined run are traced back to the node where each one started (a node whose AP is not preceded
// by an AP at a neighbouring node within ORIGIN_MS). The AP that reaches each end of the fibre is labelled by its origin:
//   pass     it started at the cathode (within ZONE_MM = 2.5 mm, and nearer to the cathode than to the anode)
//   anode    it started near the anode: virtual cathode on the anode's flank (during the pulse) or anode break (after it)
//   cuff_end it started at a cuff opening (12 <= |z| <= 19.5 mm): the net current leaving the cuff
//   ongoing  DC anode only: it started before the cathode pulse, or the anode alone sends an AP to that end within 0.5 ms of
//            it (the DC anode fires the fibre repetitively during the plateau)
//   other    anywhere else
//   block    nothing arrives although the cathode fired the fibre
//   none     nothing arrives and the cathode did not fire the fibre
// The start time of a non-cathodic AP is compared with the end of the anode pulse (during / after = anode break).
// Independently of what reaches the end, cath_past_anode says whether the AP of the cathode got 2.5 mm beyond the anode
// (local conduction block = the cathode fired the fibre and its AP did not get past the anode).
// Thresholds: per fibre, by bisection (12 steps, log scale), any AP: cathode alone (0.1 ms) and anode alone (0.1 and 0.5 ms).
//
// Output: results/anode_ratio/thresholds.csv, results/anode_ratio/ratio_scan.csv (one line per fibre and configuration).
// Run: node scripts/anode_ratio_scan.js [workers]          (every 3rd fibre: 131 of 392; FIBRE_STEP=1 for all)
const fs = require('fs'), path = require('path');
const { Worker, isMainThread, parentPort } = require('worker_threads');
const { load, byFibre, ROOT } = require('./fibre_sim.js');
const OUT = path.join(ROOT, 'results', 'anode_ratio');
const FIBRE_STEP = +(process.env.FIBRE_STEP || 3);
const RATIOS = [0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2, 2.5, 3, 4, 5, 6];
const RECRUIT = [0.10, 0.25, 0.50, 0.75];
const ORIGIN_MS = 0.2, T_A = 0.5, W_A = 0.1, ZONE_MM = 2.5;
const PARADIGMS = {
  P: { anode: { type: 'rect', t0: T_A, w: 0.1 }, tA: T_A, end: T_A + 0.1, tStop: T_A + 3.5 },
  W: { anode: { type: 'rect', t0: T_A, w: 0.5 }, tA: T_A, end: T_A + 0.5, tStop: T_A + 4.0 },
  D: { anode: { type: 'trap', t0: 0.2, rise: 2, hold: 5.5, fall: 2 }, tA: 6.2, end: 7.9, tStop: 9.2 },
};
// [type, cathode, anode] - stations: 1-6 at -10.3, 7-12 at -8.3, 13-18 at -6.3, 19-24 at -4.3, 25-30 at +4.3 mm; ids 5-6 of each
// station are the cuff pads, 1-4 the shanks
const PAIRS = [
  ['shank', 20, 14], ['shank', 20, 8], ['shank', 20, 2], ['shank', 20, 26],
  ['cuff', 23, 17], ['cuff', 23, 11], ['cuff', 23, 5], ['cuff', 23, 29],
];

// origin of every AP event: an event continues the AP of a node up to 3 nodes away that crossed shortly before it (0.2 ms for a
// neighbour, 0.3 ms across a gap: nodes held depolarised or hyperpolarised by the field may not cross the detection level),
// otherwise it starts a new AP there
function origins(list) {
  const org = new Array(list.length);
  for (let k = 0; k < list.length; k++) {
    const [n, t] = list[k]; let best = -1, bestGap = 9;
    for (let j = k - 1; j >= 0 && t - list[j][1] <= ORIGIN_MS + 0.1; j--) {
      const [n2, t2] = list[j], gap = Math.abs(n2 - n);
      if (gap >= 1 && gap <= 3 && t - t2 <= (gap === 1 ? ORIGIN_MS : ORIGIN_MS + 0.1) && gap < bestGap) { best = j; bestGap = gap; }
    }
    org[k] = best >= 0 ? org[best] : { n, t };
  }
  return org;
}

// per-fibre threshold of one contact alone (any AP: >= 3 nodes), bisection on a log scale between 1 and 4000 uA
function threshold(L, contact, sign, shape, tStop, fibres) {
  const lo = new Map(fibres.map((f) => [f, 1])), hi = new Map(fibres.map((f) => [f, 4000]));
  const base = L.prof({ [contact]: sign });
  const fires = (amp) => {
    const p = base.slice(), nZ = L.d.nZ;
    for (const f of fibres) { const s = amp.get(f); for (let j = 0; j < nZ; j++) p[f * nZ + j] *= s; }
    const m = byFibre(L.sim([p], [shape], tStop, fibres)), out = new Map();
    for (const f of fibres) out.set(f, new Set((m.get(f) || []).map(([n]) => n)).size >= 3);
    return out;
  };
  const top = fires(hi);
  for (let it = 0; it < 12; it++) {
    const mid = new Map(fibres.map((f) => [f, Math.sqrt(lo.get(f) * hi.get(f))]));
    const r = fires(mid);
    for (const f of fibres) (r.get(f) ? hi : lo).set(f, mid.get(f));
  }
  return new Map(fibres.map((f) => [f, top.get(f) ? hi.get(f) : Infinity]));
}

function runCombo(L, t) {
  const { d, prof, sim } = L, P = PARADIGMS[t.paradigm];
  const zc = d.contact_z_mm[L.row[t.cathode]], za = d.contact_z_mm[L.row[t.anode]], toward = Math.sign(za - zc);
  const ends = { anode_side: L.nodeAt(29 * toward), other_side: L.nodeAt(-29 * toward) };
  const shC = { type: 'rect', t0: P.tA, w: W_A };
  const profs = [prof({ [t.cathode]: -t.Ic })], shapes = [shC];
  if (t.ratio > 0) { profs.push(prof({ [t.anode]: t.ratio * t.Ic })); shapes.push(P.anode); }
  const m = byFibre(sim(profs, shapes, P.tStop, t.fibres));
  // DC anode: the anode alone may fire the fibres repetitively during the plateau; its arrivals at each end, to recognise them
  const mB = t.paradigm === 'D' && t.ratio > 0 ? byFibre(sim([profs[1]], [shapes[1]], P.tStop, t.fibres)) : null;
  const rows = [], zOf = (n) => d.z_nodes_mm[n];
  // where an AP started: at the cathode or at the anode (the nearer one, within ZONE_MM), at a cuff opening, elsewhere
  const zone = (o) => {
    const z = zOf(o.n), dc = Math.abs(z - zc), da = Math.abs(z - za);
    if (Math.min(dc, da) <= ZONE_MM) return dc <= da ? 'cathode' : 'anode';
    if (Math.abs(z) >= 12 && Math.abs(z) <= 19.5) return 'cuff_end';
    return 'other';
  };
  for (const f of t.fibres) {
    // origins on the whole run (an AP that is travelling when the cathode fires keeps its own origin), scored from tA on
    const list = m.get(f) || [], org = origins(list);
    const isCath = (o) => zone(o) === 'cathode' && o.t >= P.tA - 0.01 && o.t <= P.tA + 0.6;
    const cathFired = org.some(isCath);
    // did the AP of the cathode get past the anode (a node >= ZONE_MM beyond the anode, away from the cathode)?
    const past = list.some(([n], k) => isCath(org[k]) && (zOf(n) - za) * toward >= ZONE_MM);
    const starts = new Set(org.filter((o) => o.t >= P.tA - 0.05).map((o) => o.n + ':' + o.t)).size;
    const r = { f, cathFired: +cathFired, past: +past, starts };
    for (const [side, nE] of Object.entries(ends)) {
      const k = list.findIndex(([n, tt]) => n === nE && tt >= P.tA);
      if (k < 0) { r[side] = cathFired ? 'block' : 'none'; r[side + '_z0'] = ''; r[side + '_t0'] = ''; r[side + '_tArr'] = ''; continue; }
      const o = org[k], zn = zone(o);
      let lab;
      const tE = list[k][1], byB = mB && (mB.get(f) || []).some(([n, tt]) => n === nE && Math.abs(tt - tE) <= 0.5);
      if (zn === 'cathode' && o.t >= P.tA - 0.01 && o.t <= P.tA + 0.6) lab = 'pass';
      else if (o.t < P.tA - 0.05 || byB) lab = 'ongoing';      // DC anode: fired by the anode alone too (repetitive firing)
      else if (zn === 'anode') lab = o.t <= P.end + 0.05 ? 'anode' : 'anode_break';
      else lab = zn;
      r[side] = lab; r[side + '_z0'] = zOf(o.n).toFixed(2); r[side + '_t0'] = (o.t - P.tA).toFixed(3); r[side + '_tArr'] = (list[k][1] - P.tA).toFixed(3);
    }
    rows.push(r);
  }
  return rows;
}

if (!isMainThread) {
  const L = load();
  parentPort.on('message', (t) => {
    if (t.kind === 'thr') {
      const thr = threshold(L, t.contact, t.sign, t.shape, t.tStop, t.fibres);
      parentPort.postMessage({ id: t.id, res: [...thr.entries()] });
    } else parentPort.postMessage({ id: t.id, res: runCombo(L, t) });
  });
} else {
  const nW = +(process.argv[2] || 7);
  const L = load(), { d } = L;
  fs.mkdirSync(OUT, { recursive: true });
  const fibres = [...Array(d.nFibres).keys()].filter((f) => f % FIBRE_STEP === 0);
  const pool = (tasks, onDone) => new Promise((resolve) => {
    let next = 0, done = 0; const t0 = Date.now();
    if (!tasks.length) return resolve();
    for (let w = 0; w < Math.min(nW, tasks.length); w++) {
      const W = new Worker(__filename);
      const feed = () => { if (next < tasks.length) W.postMessage(tasks[next++]); else W.terminate(); };
      W.on('message', (m) => {
        onDone(tasks[m.id], m.res); done++;
        if (done % 25 === 0 || done === tasks.length) { const el = (Date.now() - t0) / 1000; console.log(`  ${done}/${tasks.length}  ${el.toFixed(0)} s, ~${((tasks.length - done) * el / done / 60).toFixed(1)} min left`); }
        if (done === tasks.length) resolve();
        feed();
      });
      feed();
    }
  });
  (async () => {
    // 1. thresholds
    const contacts = new Set(); PAIRS.forEach(([, c, a]) => { contacts.add('c' + c); contacts.add('a' + a); });
    const thrTasks = [];
    for (const key of contacts) {
      const c = +key.slice(1), cath = key[0] === 'c';
      const widths = cath ? [W_A] : [0.1, 0.5];
      for (const w of widths) thrTasks.push({ id: thrTasks.length, kind: 'thr', contact: c, sign: cath ? -1 : 1, width: w, shape: { type: 'rect', t0: 0.2, w }, tStop: 0.2 + w + 2.5, fibres });
    }
    console.log(`thresholds: ${thrTasks.length} bisections on ${fibres.length} fibres, ${nW} workers`);
    const thr = {};
    await pool(thrTasks, (t, res) => { thr[`${t.sign < 0 ? 'c' : 'a'}${t.contact}_${t.width}`] = new Map(res); });
    const tl = ['contact,polarity,width_ms,fibre,fascicle,x_mm,y_mm,threshold_uA'];
    for (const t of thrTasks) for (const f of fibres) { const v = thr[`${t.sign < 0 ? 'c' : 'a'}${t.contact}_${t.width}`].get(f); tl.push([t.contact, t.sign < 0 ? 'cathodic' : 'anodic', t.width, f, d.fascicle[f], d.x_mm[f], d.y_mm[f], Number.isFinite(v) ? v.toFixed(2) : ''].join(',')); }
    fs.writeFileSync(path.join(OUT, 'thresholds.csv'), tl.join('\n') + '\n');
    // 2. cathode currents: recruitment quantiles of the cathode's thresholds
    const IcOf = {};
    for (const c of new Set(PAIRS.map(([, c]) => c))) {
      const v = [...thr[`c${c}_${W_A}`].values()].filter(Number.isFinite).sort((a, b) => a - b);
      IcOf[c] = RECRUIT.map((p) => +(v[Math.min(v.length - 1, Math.ceil(p * fibres.length) - 1)] * 1.001).toFixed(1));
      console.log(`cathode ${c}: Ic for ${RECRUIT.map((p) => p * 100 + '%').join('/')} recruitment = ${IcOf[c].join(' / ')} uA`);
    }
    // 3. ratio scan
    const tasks = [];
    for (const [type, cathode, anode] of PAIRS) for (const [ri, Ic] of IcOf[cathode].entries()) for (const paradigm of Object.keys(PARADIGMS)) for (const ratio of RATIOS) {
      if (ratio === 0 && paradigm !== 'P') continue;                       // ratio 0 = cathode alone: once
      tasks.push({ id: tasks.length, kind: 'combo', type, cathode, anode, recruit: RECRUIT[ri], Ic, paradigm, ratio, fibres });
    }
    console.log(`ratio scan: ${tasks.length} runs`);
    const lines = ['type,cathode,anode,z_cathode_mm,z_anode_mm,dist_mm,recruit,Ic_uA,paradigm,ratio,Ia_uA,fibre,fascicle,x_mm,y_mm,thr_cath_uA,thr_anode_0.1_uA,thr_anode_0.5_uA,cath_fired,cath_past_anode,n_starts,' +
      'anode_side,anode_side_z0,anode_side_t0,anode_side_tArr,other_side,other_side_z0,other_side_t0,other_side_tArr'];
    const fmt = (v) => (Number.isFinite(v) ? v.toFixed(2) : '');
    await pool(tasks, (t, rows) => {
      const zc = d.contact_z_mm[L.row[t.cathode]], za = d.contact_z_mm[L.row[t.anode]];
      for (const r of rows) lines.push([t.type, t.cathode, t.anode, zc, za, Math.abs(za - zc).toFixed(1), t.recruit, t.Ic, t.paradigm, t.ratio, (t.ratio * t.Ic).toFixed(1), r.f, d.fascicle[r.f], d.x_mm[r.f], d.y_mm[r.f],
        fmt(thr[`c${t.cathode}_${W_A}`].get(r.f)), fmt(thr[`a${t.anode}_0.1`].get(r.f)), fmt(thr[`a${t.anode}_0.5`].get(r.f)), r.cathFired, r.past, r.starts,
        r.anode_side, r.anode_side_z0, r.anode_side_t0, r.anode_side_tArr, r.other_side, r.other_side_z0, r.other_side_t0, r.other_side_tArr].join(','));
    });
    fs.writeFileSync(path.join(OUT, 'ratio_scan.csv'), lines.join('\n') + '\n');
    fs.writeFileSync(path.join(OUT, 'scan_info.json'), JSON.stringify({ fibre_step: FIBRE_STEP, n_fibres: fibres.length, ratios: RATIOS, recruit: RECRUIT, Ic_uA: IcOf, pairs: PAIRS, paradigms: PARADIGMS, origin_window_ms: ORIGIN_MS }, null, 1));
    console.log(`written ${OUT}`);
  })();
}
