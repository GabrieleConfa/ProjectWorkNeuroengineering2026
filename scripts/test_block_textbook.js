// test_block_textbook.js - the textbook DC-block check of notebooks/block_model_check.ipynb (part A, run in NEURON on 2026-11-27),
// repeated on the fibre the viewer actually runs (viewer/mrg_fibre.js), so that the conclusions of that check also hold for the
// live simulation.
//
// Set-up (Bhadra & Kilgore 2004, IEEE TNSRE 12:313): one 10 um MRG fibre along z in an infinite homogeneous medium
// (sigma = 0.571 S/m, endoneurium longitudinal); point electrodes, V(z) = I / (4 pi sigma r).
//   - launch cathode at z ~ -20 mm, 0.5 mm from the fibre, 50 us at 2x its threshold: starts an AP towards the muscle end;
//   - DC electrode at z ~ +5 mm, distance d = 0.25 / 0.5 / 1 mm, anode or cathode, trapezoid: ramp, plateau while the launched AP
//     passes, ramp down. Ramp 0.01 ms ("abrupt") or 5 ms.
// Currents are in units of the cathodic 50 us threshold of the DC electrode at the same distance (I_c50(d)).
// Same protocol and definitions as the notebook: DC electrode on at 0.2 ms (abrupt or 5 ms ramp), plateau 0.3 ms before the launch and
// 2.0 ms in all, same ramp down; factors 0.3-100 x I_c50 in 18 log steps. Per setting two runs, DC alone and launch + DC.
//   blocked  no AP at the muscle-end node from 0.3 ms before to 1.0 ms after the arrival time of the launched AP without DC
//   fired    the DC electrode alone gives any AP crossing during the run
//   block_from / fires_from: lowest factor that blocks / fires;  clean block: blocked and not fired
// Expected (Bhadra & Kilgore 2004, and the NEURON run of the notebook, docs/block.md section 5, fifth round):
//   1. both polarities block the launched AP at some current;
//   2. the anode with an abrupt switch-on fires the fibre at or below the current that blocks it (no clean block);
//   3. the cathode fires the fibre at 1x or less, never after it blocks it (an AP lost by collision counts as blocked, as in the notebook);
//   4. the 5 ms ramp does not open a clean block window (MRG has no slow Na+ inactivation: Miles et al. 2007).
// NEURON values of the notebook (compared, not asserted): abrupt anode blocks from 2.3x and fires from 1.2-1.7x; ramped cathode
// blocks from 4.6x and fires from 0.6x.
// Run: node scripts/test_block_textbook.js   (about 1 min; exit code 1 if a check fails)
const path = require('path');
const MRG = require(path.join(__dirname, '..', 'viewer', 'mrg_fibre.js'));

const SIGMA = 0.571, DIAM = 10, DX = 1.15, N_NODES = 59;           // S/m, um, mm (MRG internode of a 10 um fibre), nodes
const Z0 = -(N_NODES - 1) * DX / 2;                                // first node [mm]
const zNode = (k) => Z0 + k * DX, nodeAt = (z) => Math.round((z - Z0) / DX);
const NZ = Math.round((N_NODES - 1) * DX / 0.01) + 1, ZP = Float64Array.from({ length: NZ }, (_, i) => Z0 + i * 0.01);   // 10 um samples
const Z_LAUNCH = zNode(nodeAt(-20)), Z_DC = zNode(nodeAt(5)), NODE_MUSCLE = N_NODES - 4;
const D_LIST = [0.25, 0.5, 1.0], RAMPS = [0, 5];                    // mm, ms
const FACTORS = Array.from({ length: 18 }, (_, i) => 0.3 * Math.pow(100 / 0.3, i / 17));   // np.geomspace(0.3, 100, 18)
const T0 = 0.2, HOLD_PRE = 0.3, HOLD = 0.3 + 1.5 + 0.5, W = 0.05;  // ms

// potential [V] along the fibre for +1 uA at (z_e, distance d) [mm]
const pointV = (ze, d) => Float32Array.from(ZP, (z) => 1e-6 / (4 * Math.PI * SIGMA * Math.hypot(z - ze, d) * 1e-3));
const scaled = (p, k) => Float32Array.from(p, (x) => x * k);
const rect = (t0, w) => (t) => (t > t0 && t <= t0 + w ? 1 : 0);
const trap = (t0, ramp, hold) => (t) => (t <= t0 ? 0 : t < t0 + ramp ? (t - t0) / ramp : t <= t0 + ramp + hold ? 1 : t < t0 + 2 * ramp + hold ? (t0 + 2 * ramp + hold - t) / ramp : 0);
const firstAt = (ev, node) => Math.min(...ev.t.filter((_, k) => ev.n[k] === node));
function run(chans, tStop) {
  return MRG.run({ nFibres: 1, nNodes: N_NODES, diam_um: DIAM, zProf_mm: ZP, zFirstNode_mm: Z0, tStop_ms: tStop, channels: chans }).events;
}
const fires = (ev) => ev.t.length > 0;
// cathodic 50 us threshold [uA] of a point electrode (log bisection)
function threshold(prof) {
  let lo = 1, hi = 5000;
  for (let i = 0; i < 18; i++) { const m = Math.sqrt(lo * hi); if (fires(run([{ prof: scaled(prof, -m), amp: rect(0.2, 0.05) }], 1.5))) hi = m; else lo = m; }
  return hi;
}

const pL = pointV(Z_LAUNCH, 0.5), IL = 2 * threshold(pL), rows = [];
const DELAY = firstAt(run([{ prof: scaled(pL, -IL), amp: rect(0.5, W) }], 4.5), NODE_MUSCLE) - 0.5;
console.log(`launch cathode z ${Z_LAUNCH.toFixed(2)} mm, 2 x threshold = ${IL.toFixed(1)} uA; DC electrode z ${Z_DC.toFixed(2)} mm; ` +
  `muscle node z ${zNode(NODE_MUSCLE).toFixed(2)} mm, reached ${DELAY.toFixed(2)} ms after the launch`);
for (const d of D_LIST) {
  const pD = pointV(Z_DC, d), Ic = threshold(pD);
  for (const pol of [+1, -1]) for (const ramp of RAMPS) {
    const tL = T0 + ramp + HOLD_PRE, tStop = T0 + 2 * ramp + HOLD + 1.0, tArr = tL + DELAY, r = Math.max(ramp, 1e-6);
    let blockFrom = null, firesFrom = null, clean = 0;
    for (const f of FACTORS) {
      const dc = { prof: scaled(pD, pol * f * Ic), amp: trap(T0, r, HOLD) };
      const alone = run([dc], tStop), both = run([dc, { prof: scaled(pL, -IL), amp: rect(tL, W) }], tStop);
      const blocked = !both.t.some((t, k) => both.n[k] === NODE_MUSCLE && t > tArr - 0.3 && t < tArr + 1.0), fired = fires(alone);
      if (firesFrom === null && fired) firesFrom = +f.toFixed(2);
      if (blockFrom === null && blocked) blockFrom = +f.toFixed(2);
      if (blocked && !fired) clean++;
    }
    rows.push({ d, pol: pol > 0 ? 'anode' : 'cathode', ramp, Ic_uA: +Ic.toFixed(1), blockFrom, firesFrom, clean });
  }
}
console.table(rows);

let failed = 0;
const chk = (name, ok, info) => { console.log(`${ok ? 'PASS' : 'FAIL'} ${name}${info ? '  [' + info + ']' : ''}`); if (!ok) failed++; };
const sel = (pol, ramp) => rows.filter((r) => r.pol === pol && r.ramp === ramp);
const fmt = (rs, k) => rs.map((r) => `d ${r.d}: ${r[k] ?? '-'}`).join(', ');
chk('both polarities block the launched AP at some current', ['anode', 'cathode'].every((p) => rows.some((r) => r.pol === p && r.blockFrom !== null)),
  'anode abrupt ' + fmt(sel('anode', 0), 'blockFrom') + ' | cathode ramp ' + fmt(sel('cathode', 5), 'blockFrom'));
chk('abrupt anode: fires the fibre at or below the current that blocks it (no clean block)', sel('anode', 0).every((r) => r.firesFrom !== null && (r.blockFrom === null || r.firesFrom <= r.blockFrom)),
  'fires ' + fmt(sel('anode', 0), 'firesFrom'));
chk('cathode: fires the fibre at 1x or less, never after it blocks', rows.filter((r) => r.pol === 'cathode').every((r) => r.firesFrom !== null && r.firesFrom <= 1 && (r.blockFrom === null || r.firesFrom <= r.blockFrom)),
  'fires ' + fmt(sel('cathode', 0), 'firesFrom'));
// against NEURON, within one step of the factor grid (x 1.41)
const STEP = Math.pow(100 / 0.3, 1 / 17), gi = (x) => Math.round(Math.log(x / 0.3) / Math.log(STEP));   // index on the factor grid
const near = (x, lo, hi) => x !== null && gi(x) >= gi(lo) - 1 && gi(x) <= gi(hi) + 1;
chk('same values as NEURON within one grid step: abrupt anode blocks from 2.3x and fires from 1.2-1.7x, ramped cathode fires from 0.6x',
  sel('anode', 0).every((r) => near(r.blockFrom, 2.3, 2.3) && near(r.firesFrom, 1.2, 1.7)) && sel('cathode', 5).every((r) => near(r.firesFrom, 0.6, 0.6)),
  'anode block ' + fmt(sel('anode', 0), 'blockFrom') + ' | cathode ramp fires ' + fmt(sel('cathode', 5), 'firesFrom'));
chk('5 ms ramp: no clean block window', sel('anode', 5).concat(sel('cathode', 5)).every((r) => r.clean === 0), 'clean settings ' + rows.filter((r) => r.ramp === 5).map((r) => r.clean).join(','));
console.log('NEURON (notebook, 2026-11-27): abrupt anode blocks from 2.3x, fires from 1.2-1.7x; ramped cathode blocks from 4.6x, fires from 0.6x');
process.exit(failed ? 1 : 0);
