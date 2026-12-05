// Tests of the optional slow processes of the fibre model (viewer/mrg_fibre.js, opts.slow): Kv7 (M-current), Ih, Na+/K+ pump and
// perinodal K+ accumulation. Independent of the FEM: a point source in a homogeneous medium 1 mm from a straight 10 um fibre.
// Checks:
//  1. with opts.slow absent the model is unchanged (same AP events as the validated version kept in git, run on the same input)
//  2. with slow processes on and no stimulus the fibre stays at rest (-80 mV, Ko0, Na0) for 100 ms
//  3. single 100 us pulse: threshold unchanged (< 2 %) - the slow processes do not touch the validated single-pulse behaviour
//  4. accommodation to a long subthreshold depolarisation (threshold electrotonus, depolarising): the threshold of a test pulse rises
//     between 2 ms and 100 ms of conditioning (MRG's own slow K+, gate s, tau ~30 ms) and stays so with the slow processes on
//  5. Ih: during a long hyperpolarising current the threshold of a test pulse rises less late than early with Ih (the S3 phase of
//     hyperpolarising threshold electrotonus, small with the assumed conductance)
//  6. K+ accumulation: a 500 Hz train raises [K+] of the perinodal space by more than 0.5 mM
//  7. pump: over 1 s of 100 Hz firing the axonal [Na+] rises by less than 0.1 mM (the pump matters over seconds to minutes)
//  8. calibration of the perinodal space (theta_nm): with the defaults a 300 Hz train is followed 1:1 for 300 ms and a 500 Hz train
//     for 300 ms (mammalian myelinated axons do so), while with the squid value (30 nm) a 200 Hz train is not followed - why the default
//     is not the squid value. APs scored as in the viewer: upward crossing of -20 mV at 100 mV/ms or faster (at 500 Hz the peak drops
//     to about -3 mV: a 0 mV level would miss them and report a failure that is not there)
// Run: node scripts/test_slow_processes.js   (about 1-2 min; exit code 1 if a check fails)
const path = require('path'), { execSync } = require('child_process');
const MRG = require(path.join(__dirname, '..', 'viewer', 'mrg_fibre.js'));
let OLD = null;
try {                                                   // the version before the slow processes (commit 9b1bfdb), for check 1
  const src = execSync('git show 9b1bfdb:viewer/mrg_fibre.js', { cwd: path.join(__dirname, '..') }).toString();
  const m = { exports: {} }; new Function('module', 'exports', src)(m, m.exports); OLD = m.exports;
} catch (e) { console.log('(git version not available: check 1 skipped)'); }

const nNodes = 41, dNode = 1.15, z0 = -(nNodes - 1) / 2 * dNode, zP = [], prof = [];
for (let z = z0 - 0.5; z <= -z0 + 0.5 + 1e-9; z += 0.05) { zP.push(+z.toFixed(4)); prof.push(1e-6 / (4 * Math.PI * 0.3 * Math.hypot(z * 1e-3, 1e-3))); }   // V per uA
const P = Float32Array.from(prof), mid = (nNodes - 1) / 2, far = 3;           // node under the source, node used to score a propagated AP
const run = (amp, tStop, slow, lib = MRG, trace, det = {}) => lib.run(Object.assign({ nFibres: 1, nNodes, tStop_ms: tStop, diam_um: 10, zProf_mm: zP, zFirstNode_mm: z0,
  fibres: [0], maxAmps: [1e3], channels: [{ prof: P, amp, hf: false }], slow, traceNodes: trace ? [mid] : undefined, traceEvery: trace || 10 }, det)).events;
const pulse = (t0, w, I) => (t) => (t > t0 && t <= t0 + w ? I : 0);
const fires = (ev, tMin) => ev.f.some((f, k) => ev.n[k] === far && ev.t[k] >= tMin);
function threshold(cond, tTest, tStop, slow) {          // test pulse (100 us cathodic) on top of a conditioning current cond(t) [uA]
  let lo = 1, hi = 2000;
  for (let i = 0; i < 14; i++) { const I = Math.sqrt(lo * hi), ev = run((t) => cond(t) + (t > tTest && t <= tTest + 0.1 ? -I : 0), tStop, slow); if (fires(ev, tTest)) hi = I; else lo = I; }
  return hi;
}
const T = [], chk = (name, ok, info) => { T.push(ok); console.log((ok ? 'PASS ' : 'FAIL ') + name + (info ? '  [' + info + ']' : '')); };
const ON = {};

// 1
if (OLD) {
  const a = run(pulse(0.5, 0.1, -400), 4, undefined), b = run(pulse(0.5, 0.1, -400), 4, undefined, OLD);
  chk('slow processes absent: AP events identical to the validated model', JSON.stringify(a) === JSON.stringify(b) && a.f.length > 0, `${a.f.length} events`);
}
// 2
{ const ev = run(() => 0, 100, ON, MRG, 200), v = ev.trace.v[0], K = ev.trace.K[0], Na = ev.trace.Na[0];
  const dv = Math.max(...v.map((x) => Math.abs(x + 80)));
  chk('rest with slow processes on: stays at -80 mV, Ko0 and Na0 for 100 ms', dv < 0.5 && Math.abs(K[K.length - 1] - K[0]) < 0.01 && Math.abs(Na[Na.length - 1] - 10) < 1e-3, `max |v+80| ${dv.toFixed(3)} mV`); }
// 3
const th0 = threshold(() => 0, 0.5, 3, undefined), th1 = threshold(() => 0, 0.5, 3, ON);
chk('single 100 us pulse: threshold unchanged by the slow processes (< 2 %)', Math.abs(th1 / th0 - 1) < 0.02, `${th0.toFixed(1)} vs ${th1.toFixed(1)} uA`);
// 4: conditioning = 20 % of the pulse threshold, DC cathodic from t = 1 ms
const cond = (t) => (t > 1 ? -0.2 * th0 : 0);
const early0 = threshold(cond, 3, 6, undefined), late0 = threshold(cond, 101, 104, undefined);
const early1 = threshold(cond, 3, 6, ON), late1 = threshold(cond, 101, 104, ON);
const acc0 = late0 / early0, acc1 = late1 / early1;
chk('depolarising conditioning (100 ms): the threshold rises (accommodation, MRG slow K+), also with the slow processes on', acc0 > 1.03 && acc1 > 1.03,
  `without ${early0.toFixed(1)} -> ${late0.toFixed(1)} uA (x${acc0.toFixed(3)}), with ${early1.toFixed(1)} -> ${late1.toFixed(1)} uA (x${acc1.toFixed(3)})`);
// 5: hyperpolarising (anodal) conditioning at 50 % of the pulse threshold: threshold of a test pulse at 20 ms and at 300 ms
{ const hyp = (t) => (t > 1 ? 0.5 * th0 : 0), only = { ih: true, kcnq: false, pump: false, kacc: false };
  const e0 = threshold(hyp, 20, 23, undefined), l0 = threshold(hyp, 300, 303, undefined), e1 = threshold(hyp, 20, 23, only), l1 = threshold(hyp, 300, 303, only);
  chk('Ih: during a long hyperpolarisation it lowers the late threshold (late/early ratio smaller with Ih)', l1 / e1 < l0 / e0,
    `without ${e0.toFixed(1)} -> ${l0.toFixed(1)} uA (x${(l0 / e0).toFixed(4)}), with Ih ${e1.toFixed(1)} -> ${l1.toFixed(1)} uA (x${(l1 / e1).toFixed(4)})`); }
// 6: 500 Hz train, 20 ms
{ const train = (t) => { const p = (t - 1) % 2; return t > 1 && p < 0.1 ? -2 * th0 : 0; };
  const e = run(train, 21, ON, MRG, 20); const Kmax = e.slow.K, Ko0 = e.trace.K[0][0];
  chk('K+ accumulation: a 500 Hz train raises perinodal [K+] by more than 0.5 mM', Kmax - Ko0 > 0.5, `${Ko0.toFixed(2)} -> ${Kmax.toFixed(2)} mM`); }
// 7: 100 Hz for 1 s
{ const train = (t) => { const p = (t - 1) % 10; return t > 1 && p < 0.1 ? -2 * th0 : 0; };
  const e = run(train, 1000, ON, MRG, 2000);
  chk('pump: 1 s of 100 Hz firing changes axonal [Na+] by less than 0.1 mM', e.slow.Na - 10 < 0.1 && e.f.length > 50, `max Na ${e.slow.Na.toFixed(4)} mM, ${e.f.length} events`); }
// 8
{ const tr = (rate, n) => (t) => { const per = 1000 / rate, k = Math.floor((t - 1) / per); return t > 1 && k < n && t - 1 - k * per < 0.1 ? -1.5 * th0 : 0; };
  const cnt = (e) => e.f.filter((f, k) => e.n[k] === far).length;
  const det = { vThr_mV: -20, dvdtMin_mV_ms: 100 };
  const a = cnt(run(tr(300, 90), 304, ON, MRG, 0, det)), a5 = cnt(run(tr(500, 150), 304, ON, MRG, 0, det)), b = cnt(run(tr(200, 40), 204, { theta_nm: 30 }, MRG, 0, det));
  chk('perinodal space: defaults follow 300 Hz x 90 and 500 Hz x 150 pulses 1:1; the squid value (30 nm) does not follow 200 Hz', a === 90 && a5 === 150 && b < 20,
    `default ${a}/90 at 300 Hz, ${a5}/150 at 500 Hz; theta 30 nm ${b}/40 at 200 Hz`); }
process.exit(T.every(Boolean) ? 0 : 1);
