// anode_count_study.js - one fixed stimulating cathode, blocked toward the brain by 1, 2, 3, 4 or 6 DC anodes of one station, at
// several currents. Outcome per fascicle and why the AP stops (under the anodes or under their returns).
//
// Stimulus (always the same): cathode AS20 (station -1, z = -4.3 mm), one 0.1 ms pulse, at -70 uA (the viewer's preset: 14 of the
// 131 simulated fibres) or -120 uA (126 of 131). It is given 4 ms into the plateau of a DC trapezoid (2 ms ramps), as in the viewer.
// Anodes: one station toward the brain, 2 mm from the cathode (z = -6.3 mm, ids 13-18) or 4 mm (z = -8.3 mm, ids 7-12); growing
// sets around the contact of the cathode's lead (index 1 of the station: AS14 / AS8):
//   1  index 1          2  indices 1, 2          3  indices 0, 1, 2
//   4  indices 0-3 (the 4 shanks of the lead)    6  indices 0-5 (the whole station: 4 shanks + 2 cuff pads)
// Total anodic current 20-640 uA, shared equally by the anodes (same total charge for every set). Return of each anode as in the
// viewer ('split'): half to the contact of its lead one station further from the stimulus, half two stations further (all of it
// to -10.3 mm for anodes at -8.3 mm, the last station); net current 0. A return collects current: for the DC it is a cathode.
//
// Targets: fibres whose stimulus AP reaches the brain end (z = -29 mm) with the stimulus alone (arrival time t1). With the DC on:
//   pass         an AP arrives within 0.15 ms of t1 (the same AP, not delayed)
//   late         an AP arrives later, up to t1 + 2.5 ms: the stimulus AP stopped and a new AP started further on (restart)
//   block        the stimulus fired the fibre (an AP within 1.5 mm of the cathode, within 0.6 ms of the pulse) and nothing arrives
//                up to t1 + 2.5 ms
//   silent       the stimulus did not fire the fibre at all: the anodes' DC (and its returns) moved the membrane under the cathode
//                so that the same pulse is no longer above threshold. Not a conduction block: nothing goes to the muscle either.
//                silent_hyper / silent_depol: the node nearest the cathode sits below -85 mV / above -70 mV just before the pulse
//   fired_by_dc  the DC alone fires this fibre from 1 ms before to 1.5 ms after the stimulus: the outcome cannot be attributed
//                (the AP may only have met a refractory fibre); not counted in the three classes above
// For block and late, the first node toward the brain that stays silent is classed by its membrane voltage just before the stimulus:
//   at_anode  below -85 mV (hyperpolarised by an anode);  at_return  above -70 mV (depolarised: under the returns, Na+ inactivated)
// muscle_ok: targets whose stimulus AP still reaches the muscle end (+29 mm) on time (the block must be one-sided).
// APs: upward crossing of -20 mV at a node, rising at >= 100 mV/ms (as in the viewer).
// Output: results/anode_count/outcomes.csv (one row per cathode current, anode set, current and fascicle; fascicle 0 = all).
// Run: node scripts/anode_count_study.js [workers]   (160 configurations, about 20 min on 7 cores), then python scripts/plot_anode_count.py
const fs = require('fs'), path = require('path');
const { Worker, isMainThread, parentPort } = require('worker_threads');
const { load, byFibre, ROOT } = require('./fibre_sim.js');
const OUT = path.join(ROOT, 'results', 'anode_count');
const T_A = 6.2, T_STOP = 11, PW = 0.1;
const DC = { type: 'trap', t0: 0.2, rise: 2, hold: 5.5, fall: 2 }, PULSE = { type: 'rect', t0: T_A, w: PW };
const CATHODE = 20, CATHODE_UA = [70, 120], CURRENTS = [20, 40, 80, 120, 160, 240, 320, 640];
const SETS = { 1: [1], 2: [1, 2], 3: [0, 1, 2], 4: [0, 1, 2, 3], 6: [0, 1, 2, 3, 4, 5] }, STATIONS = { '-6.3': 2, '-8.3': 1 };
const Z_STIM = -4.3;

function configs() {
  const out = [];
  for (const Ic of CATHODE_UA) for (const [za, st] of Object.entries(STATIONS)) for (const [n, ixs] of Object.entries(SETS)) for (const I of CURRENTS) {
    const cur = {}, per = I / ixs.length, ids = ixs.map((ix) => 6 * st + ix + 1), behind = [st - 1, st - 2].filter((b) => b >= 0);
    for (const ix of ixs) {
      const id = 6 * st + ix + 1; cur[id] = (cur[id] || 0) + per;
      for (const b of behind) { const r = 6 * b + ix + 1; cur[r] = (cur[r] || 0) - per / behind.length; }
    }
    out.push({ Ic, za: +za, n: +n, ids, I, cur });
  }
  return out;
}

function analyse(L, cfg, fibres, ctrl) {
  const { d } = L, z = d.z_nodes_mm, nN = d.nNodes, nB = L.nodeAt(-29), nM = L.nodeAt(29), nC = L.nodeAt(Z_STIM);
  const pS = L.prof({ [CATHODE]: -cfg.Ic }), pB = L.prof(cfg.cur);
  const rAB = L.sim([pS, pB], [PULSE, DC], T_STOP, fibres, { probe: { t_ms: T_A - 0.01, nodes: [...Array(nN).keys()] } });
  const evAB = byFibre(rAB), evB = byFibre(L.sim([pB], [DC], T_STOP, fibres));
  const vm = new Map();
  for (let k = 0; k < rAB.probe.f.length; k++) vm.set(rAB.probe.f[k] * 1000 + rAB.probe.n[k], rAB.probe.v[k]);
  const towardBrain = z.map((zz, n) => n).filter((n) => z[n] < Z_STIM).sort((p, q) => z[q] - z[p]);
  const zero = () => ({ targets: 0, pass: 0, late: 0, block: 0, silent: 0, silent_hyper: 0, silent_depol: 0, fired_by_dc: 0, stop_at_anode: 0, stop_at_return: 0, stop_other: 0, muscle_ok: 0 });
  const by = { 0: zero() };
  for (const f of fibres) {
    const t1 = ctrl.brain.get(f); if (t1 === undefined) continue;
    const F = d.fascicle[f]; by[F] = by[F] || zero();
    const add = (k) => { by[0][k]++; by[F][k]++; };
    add('targets');
    const e = evAB.get(f) || [];
    const tm = ctrl.muscle.get(f);
    if (tm !== undefined && e.some(([n, t]) => n === nM && Math.abs(t - tm) <= 0.15)) add('muscle_ok');
    if ((evB.get(f) || []).some(([, t]) => t > T_A - 1 && t < T_A + 1.5)) { add('fired_by_dc'); continue; }
    const arr = e.filter(([n, t]) => n === nB && t >= T_A && t <= t1 + 2.5).map(([, t]) => t);
    let cls;
    const fired = e.some(([n, t]) => Math.abs(z[n] - Z_STIM) <= 1.5 && t >= T_A && t <= T_A + 0.6);
    if (arr.some((t) => Math.abs(t - t1) <= 0.15)) cls = 'pass'; else if (arr.length) cls = 'late'; else cls = fired ? 'block' : 'silent';
    add(cls);
    if (cls === 'silent') { const vc = vm.get(f * 1000 + nC); if (vc < -85) add('silent_hyper'); else if (vc > -70) add('silent_depol'); }
    if (cls === 'pass' || cls === 'silent') continue;
    // first node toward the brain that the stimulus AP does not reach in order (walk from the stimulus while every node fires,
    // each one not earlier than the previous one)
    const first = new Map(); for (const [n, t] of e) if (t >= T_A && t < T_A + 2.5 && !first.has(n)) first.set(n, t);
    let k = 0;
    while (k < towardBrain.length && first.has(towardBrain[k]) && (k === 0 || first.get(towardBrain[k]) >= first.get(towardBrain[k - 1]) - 0.01)) k++;
    if (k === towardBrain.length) { add('stop_other'); continue; }
    const v = vm.get(f * 1000 + towardBrain[k]);
    add(v < -85 ? 'stop_at_anode' : v > -70 ? 'stop_at_return' : 'stop_other');
  }
  return by;
}

if (!isMainThread) {
  const L = load(), ctrl = {};
  parentPort.on('message', ({ id, cfg, fibres }) => {
    if (!ctrl[cfg.Ic]) {
      const ev = L.sim([L.prof({ [CATHODE]: -cfg.Ic })], [PULSE], T_STOP, fibres), nB = L.nodeAt(-29), nM = L.nodeAt(29);
      const c = { brain: new Map(), muscle: new Map() };
      for (let k = 0; k < ev.f.length; k++) {
        if (ev.t[k] < T_A) continue;
        if (ev.n[k] === nB && !c.brain.has(ev.f[k])) c.brain.set(ev.f[k], ev.t[k]);
        if (ev.n[k] === nM && !c.muscle.has(ev.f[k])) c.muscle.set(ev.f[k], ev.t[k]);
      }
      ctrl[cfg.Ic] = c;
    }
    parentPort.postMessage({ id, res: analyse(L, cfg, fibres, ctrl[cfg.Ic]) });
  });
} else {
  const L = load(), { d } = L, nW = +(process.argv[2] || 7);
  const fibres = [...Array(d.nFibres).keys()].filter((f) => f % 3 === 0), res = [];
  const cfgs = process.env.QUICK ? configs().filter((c) => c.Ic === 120 && c.I === 160 && c.za === -6.3) : configs();   // QUICK=1: 5 configurations, a smoke test
  fs.mkdirSync(OUT, { recursive: true });
  let next = 0, done = 0; const t0 = Date.now();
  for (let w = 0; w < Math.min(nW, cfgs.length); w++) {
    const W = new Worker(__filename);
    const feed = () => (next < cfgs.length ? W.postMessage({ id: next, cfg: cfgs[next++], fibres }) : W.terminate());
    W.on('message', ({ id, res: r }) => {
      res[id] = r; done++;
      const a = r[0], c = cfgs[id];
      console.log(`  cathode ${c.Ic} uA, anodes at ${c.za} mm, ${c.n} anode(s), ${c.I} uA: targets ${a.targets} pass ${a.pass} late ${a.late} block ${a.block} silent ${a.silent} (hyper ${a.silent_hyper}, depol ${a.silent_depol}) stops (anode ${a.stop_at_anode}, returns ${a.stop_at_return}) fired_by_dc ${a.fired_by_dc} muscle_ok ${a.muscle_ok}  (${done}/${cfgs.length}, ${((Date.now() - t0) / 1000).toFixed(0)} s)`);
      if (done === cfgs.length) {
        const keys = Object.keys(res[0][0]), rows = ['cathode_uA,anode_z_mm,n_anodes,anodes,I_total_uA,I_per_anode_uA,fascicle,' + keys.join(',')];
        cfgs.forEach((c, i) => Object.keys(res[i]).map(Number).sort((p, q) => p - q).forEach((F) =>
          rows.push([c.Ic, c.za, c.n, c.ids.map((x) => 'AS' + x).join(';'), c.I, +(c.I / c.n).toFixed(2), F, ...keys.map((k) => res[i][F][k])].join(','))));
        fs.writeFileSync(path.join(OUT, 'outcomes.csv'), rows.join('\n') + '\n');
        console.log(`written ${OUT}/outcomes.csv in ${((Date.now() - t0) / 60000).toFixed(1)} min`);
      }
      feed();
    });
    feed();
  }
}
