// anode_block_mechanism.js - where and why the stimulus AP stops (or not) when a DC anode is on, for different places of the return.
//
// Protocol of the viewer and of scripts/pattern_study.js: the 6 contacts of station -4.3 mm at -60 uA, 0.1 ms, 4 ms into the plateau
// of a DC trapezoid (2 ms ramps). DC anode: the shank contact AS14 at -6.3 mm (or the ring of station -6.3 mm), toward the brain end.
// Return of the anodic current:
//   split   half to the contact of the same lead one station behind the anode, half two stations behind (AS8 -8.3 mm, AS2 -10.3 mm):
//           the viewer's default, net current 0
//   muscle  all to the contact of the same lead at the muscle end of the device (AS44, +10.3 mm), net current 0, far from the anode
//   ground  monopolar: the grounded outer boundary (the net current leaves the cuff through its openings)
// For every fibre that the stimulus alone sends to the brain end, the fate of its AP toward the brain with the DC on:
//   through   the AP travels node after node to the brain end
//   restart   the AP stops, and a new AP starts further on and reaches the brain end
//   block_hyper / block_depol / block_other   the AP stops and nothing reaches the brain end; the class is the membrane voltage, just
//             before the stimulus, of the first node that stays silent: below -85 mV (hyperpolarised by the anode), above -70 mV
//             (depolarised: fast Na+ channels inactivated, h_inf < 0.3), or in between
//   fired_by_dc  the DC alone fires the fibre around the time of the stimulus (from 1 ms before to 1.5 ms after): no conclusion
// and the mean membrane voltage along the nerve just before the stimulus (all simulated fibres).
// Output: results/anode_block/fates.csv, profile.csv.  Run: node scripts/anode_block_mechanism.js [workers]  (about 10 min)
const fs = require('fs'), path = require('path');
const { Worker, isMainThread, parentPort } = require('worker_threads');
const { load, byFibre, ROOT } = require('./fibre_sim.js');
const OUT = path.join(ROOT, 'results', 'anode_block');
const T_A = 6.2, T_STOP = 10.5, PW = 0.1;
const DC = { type: 'trap', t0: 0.2, rise: 2, hold: 5.5, fall: 2 }, PULSE = { type: 'rect', t0: T_A, w: PW };
const STIM = { 19: -60, 20: -60, 21: -60, 22: -60, 23: -60, 24: -60 };
const Z_ANODE = -6.3, CURRENTS = [40, 80, 160, 320, 640];

function configs() {
  const out = [];
  for (const I of CURRENTS) {
    out.push({ name: 'single split', I, cur: { 14: I, 8: -I / 2, 2: -I / 2 } });
    out.push({ name: 'single muscle', I, cur: { 14: I, 44: -I } });
    out.push({ name: 'single ground', I, cur: { 14: I } });
    const ring = {};
    for (let ix = 0; ix < 6; ix++) { ring[13 + ix] = I / 6; ring[7 + ix] = -I / 12; ring[1 + ix] = -I / 12; }
    out.push({ name: 'ring6 split', I, cur: ring });
  }
  return out;
}

function analyse(L, cfg, fibres, evA) {
  const { d } = L, z = d.z_nodes_mm, nN = d.nNodes, nBrain = L.nodeAt(-29);
  const pS = L.prof(STIM), pB = L.prof(cfg.cur);
  const rAB = L.sim([pS, pB], [PULSE, DC], T_STOP, fibres, { probe: { t_ms: T_A - 0.01, nodes: [...Array(nN).keys()] } });
  const evAB = byFibre(rAB), evB = byFibre(L.sim([pB], [DC], T_STOP, fibres));
  const vm = new Map();
  for (let k = 0; k < rAB.probe.f.length; k++) { const f = rAB.probe.f[k]; if (!vm.has(f)) vm.set(f, new Float64Array(nN)); vm.get(f)[rAB.probe.n[k]] = rAB.probe.v[k]; }
  const towardBrain = z.map((zz, n) => n).filter((n) => z[n] < -4.3).sort((p, q) => z[q] - z[p]);
  const c = { n: 0, through: 0, restart: 0, block_hyper: 0, block_depol: 0, block_other: 0, fired_by_dc: 0, died_before_anode: 0 };
  for (const f of fibres) {
    if (!(evA.get(f) || []).some(([n, t]) => n === nBrain && t >= T_A)) continue;
    c.n++;
    if ((evB.get(f) || []).some(([, t]) => t > T_A - 1 && t < T_A + 1.5)) { c.fired_by_dc++; continue; }
    const first = new Map();
    for (const [n, t] of evAB.get(f) || []) if (t >= T_A && t < T_A + 2.5 && !first.has(n)) first.set(n, t);
    // walk from the stimulus toward the brain while every node fires, each one after the previous one
    let k = 0;
    while (k < towardBrain.length && first.has(towardBrain[k]) && (k === 0 || first.get(towardBrain[k]) >= first.get(towardBrain[k - 1]) - 0.01)) k++;
    if (k === towardBrain.length) { c.through++; continue; }
    if (first.has(nBrain)) { c.restart++; continue; }
    const silent = towardBrain[k], v = vm.get(f)[silent];
    if (z[silent] > Z_ANODE) c.died_before_anode++;
    if (v < -85) c.block_hyper++; else if (v > -70) c.block_depol++; else c.block_other++;
  }
  const profile = z.map((zz, n) => [zz, fibres.reduce((s, f) => s + vm.get(f)[n], 0) / fibres.length]);
  return { counts: c, profile };
}

if (!isMainThread) {
  const L = load();
  let evA = null;
  parentPort.on('message', ({ id, cfg, fibres }) => {
    if (!evA) evA = byFibre(L.sim([L.prof(STIM)], [PULSE], T_STOP, fibres));
    parentPort.postMessage({ id, res: analyse(L, cfg, fibres, evA) });
  });
} else {
  const L = load(), { d } = L, nW = +(process.argv[2] || 7);
  const fibres = [...Array(d.nFibres).keys()].filter((f) => f % 3 === 0), cfgs = configs(), res = new Array(cfgs.length);
  fs.mkdirSync(OUT, { recursive: true });
  let next = 0, done = 0; const t0 = Date.now();
  for (let w = 0; w < Math.min(nW, cfgs.length); w++) {
    const W = new Worker(__filename);
    const feed = () => (next < cfgs.length ? W.postMessage({ id: next, cfg: cfgs[next++], fibres }) : W.terminate());
    W.on('message', ({ id, res: r }) => {
      res[id] = r; done++;
      console.log(`  ${cfgs[id].name} ${cfgs[id].I} uA: ${JSON.stringify(r.counts)}  (${done}/${cfgs.length}, ${((Date.now() - t0) / 1000).toFixed(0)} s)`);
      if (done === cfgs.length) {
        const keys = Object.keys(res[0].counts);
        fs.writeFileSync(path.join(OUT, 'fates.csv'), ['config,I_uA,' + keys.join(',')]
          .concat(cfgs.map((c, i) => [c.name, c.I, ...keys.map((k) => res[i].counts[k])].join(','))).join('\n') + '\n');
        fs.writeFileSync(path.join(OUT, 'profile.csv'), ['config,I_uA,z_mm,vm_mV']
          .concat(cfgs.flatMap((c, i) => res[i].profile.map(([zz, v]) => [c.name, c.I, zz.toFixed(3), v.toFixed(2)].join(',')))).join('\n') + '\n');
        console.log(`written ${OUT}`);
      }
      feed();
    });
    feed();
  }
}
