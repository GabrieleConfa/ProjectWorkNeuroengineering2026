// mrg_driver.js - run viewer/mrg_fibre.js from Python (scripts/validate_mrg_js.py) on the same potentials as NEURON.
// Usage: node scripts/mrg_driver.js <input.json> <output.json>
// Input: { nNodes, nZ, diam, zProf_mm: [nZ], zFirstNode_mm, profiles: {name: [nFibres*nZ]}, jobs: [...] }
//   job "threshold": { profile, fibre, onset_ms, width_ms, tStop_ms, startA, maxA, tol }  -> cathodic threshold [A]
//   job "run":       { drives: [{profile, pulses: [[t_on, t_off, amp_A], ...]}], fibre, tStop_ms } -> AP events
const fs = require('fs');
const path = require('path');
const MRG = require(path.join(__dirname, '..', 'viewer', 'mrg_fibre.js'));
const inp = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));
const nZ = inp.nZ;
const prof = {};
for (const k of Object.keys(inp.profiles)) prof[k] = Float32Array.from(inp.profiles[k]);
function simulate(drives, fibre, tStop, dt, vThr, tr) {
  const channels = drives.map((d) => ({
    prof: prof[d.profile].subarray(fibre * nZ, (fibre + 1) * nZ),
    amp: (t) => {
      let a = 0;
      for (const [on, off, A] of (d.pulses || [])) if (t >= on && t < off) a += A;
      if (d.sine && t >= d.sine.t_on && t < d.sine.t_off) {            // high-frequency sinusoid with linear ramps (ms) at both ends
        const q = d.sine, env = Math.min(1, (t - q.t_on) / (q.ramp_ms || 1e-9), (q.t_off - t) / (q.ramp_ms || 1e-9));
        a += q.amp * env * Math.sin(2 * Math.PI * q.f_kHz * (t - q.t_on));
      }
      return a;
    },
  }));
  return MRG.run({ nFibres: 1, nNodes: inp.nNodes, channels, tStop_ms: tStop, diam_um: inp.diam, zProf_mm: inp.zProf_mm,
                   zFirstNode_mm: inp.zFirstNode_mm, maxAmps: drives.map(() => 1), dt_ms: dt, vThr_mV: vThr, traceNodes: tr });
}
const out = [];
for (const j of inp.jobs) {
  if (j.kind === 'threshold') {
    const fires = (A) => simulate([{ profile: j.profile, pulses: [[j.onset_ms, j.onset_ms + j.width_ms, -A]] }], j.fibre, j.tStop_ms).events.t.length > 0;
    let lo = 0, hi = j.startA;
    while (!fires(hi)) { lo = hi; hi *= 2; if (lo >= j.maxA) { hi = NaN; break; } }
    let guard = 0;
    if (!Number.isNaN(hi)) while (hi - lo > j.tol * hi && guard++ < 40) { const mid = 0.5 * (lo + hi); if (fires(mid)) hi = mid; else lo = mid; }
    out.push(hi);
  } else if (j.kind === 'run') {
    out.push(simulate(j.drives, j.fibre, j.tStop_ms, j.dt_ms, j.vThr_mV, j.traceNodes).events);
  }
}
fs.writeFileSync(process.argv[3], JSON.stringify(out));
