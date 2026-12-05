// pattern_study.js - which contact patterns work best, (1) to stimulate one fascicle, (2) to block the APs toward one end.
//
// The lab drives one cathode and one anode. The device has 48 contacts (8 stations x 4 shank + 2 cuff pads), so the question is
// whether patterns with more contacts are worth the added complexity. Model: the viewer's fibre (viewer/mrg_fibre.js, MRG 10 um)
// on the FEM potentials of results/viewer/UA01/fibres.js, every 3rd fibre (131 of 392; FIBRE_STEP=1 for all).
//
// 1. Selective stimulation. One 0.1 ms pulse, all contacts of a pattern with the same waveform, currents in fixed ratios. A fibre
//    is recruited when its AP reaches the muscle end (z = +29 mm). Per fibre, the threshold of the pattern (amplitude A of its
//    main cathode) by bisection. Selectivity index for target fascicle T at amplitude A:
//        SI(A) = f_T(A) - max_{k != T} f_k(A)        f_k = fraction of the simulated fibres of fascicle k recruited
//    reported at its best A within the charge limit of the contact (A <= A_SAFE = 80 uA: 8 nC per phase on 0.2 x 0.2 mm,
//    20 uC/cm2) and without the limit (A <= 300 uA).
//    Patterns: every single cathode; then, for each fascicle, around its 2 best single cathodes (main, weight -1):
//      steer   + one anode of the same station, +0.5        (field steering away from the anode)
//      pair    + a second cathode of the same station, -1   (two cathodes, each at A)
//      bipolar + an anode on the same lead, next station away from the centre, +1  (one cathode + one anode, net 0: the lab)
//      guard   + anodes on the same lead one station on each side, +0.5 each   (tripolar, net 0)
// 2. Block toward the brain (DC anodes, the viewer's protocol: 2 ms ramp, plateau, stimulus 4 ms into it, 2 ms ramp down).
//    Stimulus: the 6 contacts of station -4.3 mm (AS19-24), -60 uA each, 0.1 ms. Anodes at station -6.3 or -8.3 mm (between the
//    stimulus and the brain end), total anodic current 40-640 uA shared equally by the anodes of the configuration:
//      single  one shank anode on the lead of AS20 (AS14 / AS8)
//      ring6   the 6 contacts of the station;  ring4  its 4 shanks;  pads  its 2 cuff pads
//    and two returns: 'split' (each anode returns half to the contact of its lead 1 and 2 stations further from the stimulus;
//    one station only if there is just one; net 0, as the viewer) or 'ground' (monopolar, return = grounded outer boundary).
//    Targets: fibres whose stimulus AP reaches the brain end without anodes. In the run with anodes each target is
//      pass    its stimulus AP arrives at the brain end (within 0.15 ms of the time without anodes)
//      block   nothing arrives at the brain end until 1 ms after that time; 'clean' if the anodes alone do not fire that fibre
//              from 1 ms before to 1.5 ms after the stimulus (otherwise the AP may only have met a refractory fibre)
//      other   something else arrives (an AP started elsewhere: re-excitation beyond the anodes, or the anodes' own firing)
//    plus, over all simulated fibres, how many the anodes fire by themselves (run without the stimulus: during the ramp up, on the
//    plateau, at or after the switch-off), and how many targets still reach the muscle end (the block must be one-sided).
// Output: results/patterns/stim_thresholds.csv, stim_selectivity.csv, block.csv.  Run: node scripts/pattern_study.js [workers]
//   (PART=stim: part 1 only; PART=block: part 2 only)
const fs = require('fs'), path = require('path');
const { Worker, isMainThread, parentPort } = require('worker_threads');
const { load, byFibre, ROOT } = require('./fibre_sim.js');
const OUT = path.join(ROOT, 'results', 'patterns');
const FIBRE_STEP = +(process.env.FIBRE_STEP || 3);
const A_SAFE = 80, A_MAX = 300, PW = 0.1, T_STIM = 0.2, T_STOP = 1.8;
const Z_MUSCLE = 29, Z_BRAIN = -29;
const BLOCK = { anode: { type: 'trap', t0: 0.2, rise: 2, hold: 5.5, fall: 2 }, tA: 6.2, tStop: 10.5, stim: { 19: -60, 20: -60, 21: -60, 22: -60, 23: -60, 24: -60 } };
const BLOCK_I = [40, 80, 160, 320, 640];
const station = (id) => Math.floor((id - 1) / 6), index = (id) => (id - 1) % 6, idOf = (st, ix) => 6 * st + ix + 1;
const Z_ST = [-10.3, -8.3, -6.3, -4.3, 4.3, 6.3, 8.3, 10.3];

// ---- worker side ------------------------------------------------------------------------------------------------------------
function thresholds(L, pattern, fibres) {
  // per-fibre threshold of the pattern (amplitude of the main cathode, uA): the lowest amplitude that sends an AP to the muscle end.
  // First a scan upward on a log grid from 2 to A_MAX (ratio 1.23), then 6 bisection steps inside the bracket. A plain bisection
  // between 2 and a high upper bound is wrong here: the fibres closest to the cathode are blocked at high current (cathodic block,
  // the AP does not leave the depolarised region), so they fail at the upper bound although they fire at a few tens of uA.
  const { d } = L, nZ = d.nZ, base = L.prof(pattern), nM = L.nodeAt(Z_MUSCLE);
  const fires = (amp) => {
    const p = base.slice();
    for (const f of fibres) { const s = amp.get(f); for (let j = 0; j < nZ; j++) p[f * nZ + j] *= s; }
    const ev = L.sim([p], [{ type: 'rect', t0: T_STIM, w: PW }], T_STOP, fibres), hit = new Set();
    for (let k = 0; k < ev.f.length; k++) if (ev.n[k] === nM) hit.add(ev.f[k]);
    return hit;
  };
  const G = 25, grid = Array.from({ length: G }, (_, i) => 2 * (A_MAX / 2) ** (i / (G - 1)));
  const lo = new Map(), hi = new Map();
  for (let i = 0; i < G && hi.size < fibres.length; i++) {
    const r = fires(new Map(fibres.map((f) => [f, grid[i]])));
    for (const f of r) if (!hi.has(f)) { hi.set(f, grid[i]); lo.set(f, i ? grid[i - 1] : 1); }
  }
  const found = fibres.filter((f) => hi.has(f));
  for (let it = 0; it < 6 && found.length; it++) {
    const mid = new Map(fibres.map((f) => [f, hi.has(f) ? Math.sqrt(lo.get(f) * hi.get(f)) : 0])), r = fires(mid);
    for (const f of found) (r.has(f) ? hi : lo).set(f, mid.get(f));
  }
  return fibres.map((f) => (hi.has(f) ? +hi.get(f).toFixed(2) : Infinity));
}

function blockRun(L, cfg, fibres) {
  const { d } = L, nB = L.nodeAt(Z_BRAIN), nM = L.nodeAt(Z_MUSCLE), P = BLOCK;
  const pS = L.prof(P.stim), pB = L.prof(cfg.cur), shS = { type: 'rect', t0: P.tA, w: PW };
  const arr = (m, f, node) => (m.get(f) || []).filter(([n, t]) => n === node && t >= P.tA - 0.05).map(([, t]) => t);
  const mA = byFibre(L.sim([pS], [shS], P.tStop, fibres));
  const mAB = byFibre(L.sim([pS, pB], [shS, P.anode], P.tStop, fibres));
  const mB = byFibre(L.sim([pB], [P.anode], P.tStop, fibres));
  const c = { targets: 0, pass: 0, block: 0, clean: 0, other: 0, muscle: 0, firedByB: 0, onB: 0, plateauB: 0, offB: 0 };
  const a = P.anode, tUp = a.t0 + a.rise, tOff = a.t0 + a.rise + a.hold;
  for (const f of fibres) {
    const lb = mB.get(f) || [];
    if (new Set(lb.map(([n]) => n)).size >= 3) {
      c.firedByB++;
      if (lb.some(([, t]) => t < tUp + 0.5)) c.onB++;
      if (lb.some(([, t]) => t >= tUp + 0.5 && t < tOff)) c.plateauB++;
      if (lb.some(([, t]) => t >= tOff)) c.offB++;
    }
    const ref = arr(mA, f, nB)[0];
    if (ref === undefined) continue;
    c.targets++;
    const got = arr(mAB, f, nB).filter((t) => t <= ref + 1.0);
    if (got.some((t) => Math.abs(t - ref) <= 0.15)) c.pass++;
    else if (!got.length) { c.block++; if (!lb.some(([, t]) => t > P.tA - 1.0 && t < P.tA + 1.5)) c.clean++; }
    else c.other++;
    if (arr(mAB, f, nM).length) c.muscle++;
  }
  return c;
}

if (!isMainThread) {
  const L = load();
  parentPort.on('message', (t) => {
    const res = t.kind === 'thr' ? thresholds(L, t.pattern, t.fibres) : blockRun(L, t.cfg, t.fibres);
    parentPort.postMessage({ id: t.id, res });
  });
} else {
  const nW = +(process.argv[2] || 7);
  const L = load(), { d } = L;
  fs.mkdirSync(OUT, { recursive: true });
  const fibres = [...Array(d.nFibres).keys()].filter((f) => f % FIBRE_STEP === 0);
  const fas = fibres.map((f) => d.fascicle[f]), FAS = [...new Set(fas)].sort((a, b) => a - b);
  const pool = (tasks, label) => new Promise((resolve) => {
    const out = new Array(tasks.length); let next = 0, done = 0; const t0 = Date.now();
    if (!tasks.length) return resolve(out);
    for (let w = 0; w < Math.min(nW, tasks.length); w++) {
      const W = new Worker(__filename);
      const feed = () => { if (next < tasks.length) { const i = next++; W.postMessage(Object.assign({ id: i }, tasks[i])); } else W.terminate(); };
      W.on('message', (m) => {
        out[m.id] = m.res; done++;
        if (done % 20 === 0 || done === tasks.length) { const el = (Date.now() - t0) / 1000; console.log(`  ${label} ${done}/${tasks.length}  ${el.toFixed(0)} s, ~${((tasks.length - done) * el / done / 60).toFixed(1)} min left`); }
        if (done === tasks.length) resolve(out);
        feed();
      });
      feed();
    }
  });
  const key = (p) => Object.entries(p).sort((a, b) => a[0] - b[0]).map(([id, w]) => `${id}:${+(+w).toFixed(2)}`).join(' ');
  // best selectivity of a pattern for fascicle T from the per-fibre thresholds
  const selectivity = (thr, T, aMax) => {
    const As = [...new Set(thr.filter((x) => x <= aMax))].sort((a, b) => a - b);
    let best = { SI: 0, A: null, fT: 0, worst: null, fWorst: 0 };
    for (const A of As) {
      const fr = {}; FAS.forEach((k) => { fr[k] = 0; });
      const nk = {}; FAS.forEach((k) => { nk[k] = 0; });
      fas.forEach((k, i) => { nk[k]++; if (thr[i] <= A) fr[k]++; });
      let worst = null, fw = 0;
      for (const k of FAS) { fr[k] /= nk[k]; if (k !== T && fr[k] > fw) { fw = fr[k]; worst = k; } }
      const SI = fr[T] - fw;
      if (SI > best.SI + 1e-9) best = { SI, A, fT: fr[T], worst, fWorst: fw };
    }
    return best;
  };
  (async () => {
    const t0 = Date.now();
    if (process.env.PART !== 'block') {                               // PART=block: only part 2 (the block runs do not use the thresholds)
    // 1a. single cathodes
    const singles = d.contacts.map((c) => ({ [c]: -1 }));
    const thrS = await pool(singles.map((p) => ({ kind: 'thr', pattern: p, fibres })), 'single cathodes');
    const results = singles.map((p, i) => ({ type: 'single', pattern: p, thr: thrS[i] }));
    // 1b. multi-contact patterns around the 2 best single cathodes of every fascicle
    const cand = new Map();
    for (const T of FAS) {
      const mains = results.map((r) => ({ r, s: selectivity(r.thr, T, A_SAFE) })).sort((a, b) => b.s.SI - a.s.SI || (a.s.A || 1e9) - (b.s.A || 1e9)).slice(0, 2);
      for (const { r } of mains) {
        const m = +Object.keys(r.pattern)[0], st = station(m), ix = index(m);
        const add = (type, p) => { const k = key(p); if (!cand.has(k)) cand.set(k, { type, pattern: p }); };
        for (let j = 0; j < 6; j++) if (j !== ix) { add('steer', { [m]: -1, [idOf(st, j)]: 0.5 }); add('pair', { [m]: -1, [idOf(st, j)]: -1 }); }
        const away = st < 4 ? st - 1 : st + 1, toward = st < 4 ? st + 1 : st - 1;            // stations further from / closer to the centre
        if (away >= 0 && away <= 7) add('bipolar', { [m]: -1, [idOf(away, ix)]: 1 });
        if (away >= 0 && away <= 7 && toward >= 0 && toward <= 7 && (st < 4) === (toward < 4)) add('guard', { [m]: -1, [idOf(away, ix)]: 0.5, [idOf(toward, ix)]: 0.5 });
      }
    }
    const multi = [...cand.values()];
    const thrM = await pool(multi.map((c) => ({ kind: 'thr', pattern: c.pattern, fibres })), 'patterns');
    multi.forEach((c, i) => results.push(Object.assign(c, { thr: thrM[i] })));
    fs.writeFileSync(path.join(OUT, 'stim_thresholds.csv'), ['type,pattern,' + fibres.map((f) => 'f' + f).join(',')]
      .concat(results.map((r) => [r.type, key(r.pattern), ...r.thr.map((x) => (Number.isFinite(x) ? x : ''))].join(','))).join('\n') + '\n');
    const sel = ['target,type,pattern,SI_safe,A_safe_uA,fT_safe,worst_safe,fWorst_safe,SI_free,A_free_uA,fT_free,worst_free,fWorst_free,n_target'];
    for (const T of FAS) for (const r of results) {
      const a = selectivity(r.thr, T, A_SAFE), b = selectivity(r.thr, T, A_MAX);
      if (a.SI <= 0 && b.SI <= 0) continue;
      sel.push([T, r.type, key(r.pattern), a.SI.toFixed(3), a.A ?? '', a.fT.toFixed(3), a.worst ?? '', a.fWorst.toFixed(3),
        b.SI.toFixed(3), b.A ?? '', b.fT.toFixed(3), b.worst ?? '', b.fWorst.toFixed(3), fas.filter((k) => k === T).length].join(','));
    }
    fs.writeFileSync(path.join(OUT, 'stim_selectivity.csv'), sel.join('\n') + '\n');
    }
    // 2. block toward the brain (PART=stim skips it: the block runs do not use the thresholds)
    if (process.env.PART === 'stim') return console.log(`written ${OUT} (stimulation only) in ${((Date.now() - t0) / 60000).toFixed(1)} min`);
    const blockCfg = [];
    for (const st of [2, 1]) {                                        // station -6.3 mm (ids 13-18), -8.3 mm (ids 7-12)
      const geo = { single: [1], ring6: [0, 1, 2, 3, 4, 5], ring4: [0, 1, 2, 3], pads: [4, 5] };
      for (const [g, ixs] of Object.entries(geo)) for (const ret of ['split', 'ground']) for (const I of BLOCK_I) {
        const cur = {}, per = I / ixs.length;
        for (const ix of ixs) {
          cur[idOf(st, ix)] = (cur[idOf(st, ix)] || 0) + per;
          if (ret === 'split') { const beh = [st - 1, st - 2].filter((s) => s >= 0); for (const b of beh) cur[idOf(b, ix)] = (cur[idOf(b, ix)] || 0) - per / beh.length; }
        }
        blockCfg.push({ z: Z_ST[st], geometry: g, ret, I, cur });
      }
    }
    const bres = await pool(blockCfg.map((cfg) => ({ kind: 'block', cfg, fibres })), 'block');
    fs.writeFileSync(path.join(OUT, 'block.csv'), ['anode_z_mm,geometry,return,I_total_uA,contacts,targets,pass,block,clean_block,other,targets_reaching_muscle,fired_by_anodes_alone,at_switch_on,on_plateau,at_switch_off,of']
      .concat(blockCfg.map((c, i) => { const r = bres[i]; return [c.z, c.geometry, c.ret, c.I, key(c.cur).replace(/ /g, ';'), r.targets, r.pass, r.block, r.clean, r.other, r.muscle, r.firedByB, r.onB, r.plateauB, r.offB, fibres.length].join(','); })).join('\n') + '\n');
    console.log(`written ${OUT} in ${((Date.now() - t0) / 60000).toFixed(1)} min`);
  })();
}
