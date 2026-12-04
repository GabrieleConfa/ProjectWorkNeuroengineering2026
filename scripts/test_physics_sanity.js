// Physical sanity checks of the live fibre simulation on the real FEM field of patient UA01 (no browser; same data and engine as the
// viewer: results/viewer/UA01/fibres.js and viewer/mrg_fibre.js). They look for results that would mean "fibres depolarised where they
// should not be" or the opposite, independently of the viewer's own counting:
//  1. recruitment is nested: a fibre fired at a current is fired at every higher current (single cathodic pulse, 10 ... 140 uA)
//  2. the AP starts under the cathode: the first node to fire is within 3 mm (in z) of the contact
//  3. the fibres with the largest activating function fire first: rank correlation between the peak AF of each fibre and its threshold
//     (bisection, 2-400 uA, 2 % resolution) is strongly negative (Spearman < -0.7)
//  4. the APs travel at the conduction velocity of a 10 um MRG fibre (about 51 m/s): 45 ... 57 m/s from the initiation site to both ends
//  5. no fibre fires with zero current, and the brain and muscle ends are reached by the same fibres for a single cathode (both ways)
// Run: node scripts/test_physics_sanity.js   (about 3 min; exit code 1 if a check fails)
const fs = require('fs'), path = require('path'), zlib = require('zlib'), vm = require('vm');
const ROOT = path.join(__dirname, '..');
const MRG = require(path.join(ROOT, 'viewer', 'mrg_fibre.js'));
let d = null; vm.runInNewContext(fs.readFileSync(path.join(ROOT, 'results', 'viewer', 'UA01', 'fibres.js'), 'utf8'), { NV: { setFibres: (x) => { d = x; } } });
const raw = zlib.gunzipSync(Buffer.from(d.data, 'base64')), q = new Int16Array(raw.buffer, raw.byteOffset, raw.byteLength / 2);
const row = {}; d.contacts.forEach((c, k) => { row[c] = k; });
const nZ = d.nZ, nF = d.nFibres;
const prof1 = (id) => { const out = new Float32Array(nF * nZ), b = row[id] * nF * nZ, k = d.scale[row[id]] * 1e-6; for (let i = 0; i < nF * nZ; i++) out[i] = q[b + i] * k; return out; };   // V at +1 uA
const fibres = []; for (let i = 0; i < nF; i += 3) fibres.push(i);
const t0 = 0.2, w = 0.1, tStop = 3.2;
const run = (P, I, list = fibres) => MRG.run({ nFibres: nF, nNodes: d.nNodes, tStop_ms: tStop, diam_um: d.diam_um, zProf_mm: d.zProf_mm, zFirstNode_mm: d.zFirstNode_mm, fibres: list,
  maxAmps: [Math.abs(I)], channels: [{ prof: P, amp: (t) => (t > t0 && t <= t0 + w ? I : 0), hf: false }] }).events;
const threshold = (P, f) => { let lo = 2, hi = 400; if (fired(run(P, -hi, [f])).size === 0) return Infinity;
  for (let i = 0; i < 9; i++) { const I = Math.sqrt(lo * hi); if (fired(run(P, -I, [f])).size) hi = I; else lo = I; } return hi; };
const byFibre = (e) => { const m = new Map(); for (let k = 0; k < e.f.length; k++) { if (!m.has(e.f[k])) m.set(e.f[k], []); m.get(e.f[k]).push([e.n[k], e.t[k]]); } return m; };
const fired = (e) => new Set([...byFibre(e)].filter(([, a]) => a.length >= 4).map(([f]) => f));
const nodeAt = (z) => d.z_nodes_mm.reduce((b, zz, i) => (Math.abs(zz - z) < Math.abs(d.z_nodes_mm[b] - z) ? i : b), 0);
const nM = nodeAt(29), nB = nodeAt(-29);
const T = [], chk = (name, ok, info) => { T.push(ok); console.log((ok ? 'PASS ' : 'FAIL ') + name + (info ? '  [' + info + ']' : '')); };
const ranks = (a) => { const o = a.map((x, i) => [x, i]).sort((p, r) => p[0] - r[0]), rk = new Array(a.length); let i = 0;
  while (i < o.length) { let j = i; while (j + 1 < o.length && o[j + 1][0] === o[i][0]) j++; for (let k = i; k <= j; k++) rk[o[k][1]] = (i + j) / 2; i = j + 1; } return rk; };
const spearman = (a, b) => { const ra = ranks(a), rb = ranks(b), n = a.length, ma = ra.reduce((x, y) => x + y) / n, mb = rb.reduce((x, y) => x + y) / n;
  let s = 0, sa = 0, sb = 0; for (let i = 0; i < n; i++) { s += (ra[i] - ma) * (rb[i] - mb); sa += (ra[i] - ma) ** 2; sb += (rb[i] - mb) ** 2; } return s / Math.sqrt(sa * sb); };

const LADDER = [10, 20, 40, 70, 140];
for (const id of [2, 20, 29]) {
  const P = prof1(id), zc = d.contact_z_mm[row[id]];
  const sets = LADDER.map((I) => ({ I, e: run(P, -I) }));
  sets.forEach((s) => { s.f = fired(s.e); });
  // 1 nesting
  let viol = 0; for (let k = 1; k < sets.length; k++) for (const f of sets[k - 1].f) if (!sets[k].f.has(f)) viol++;
  chk(`AS${id}: recruitment nested over ${LADDER.join(', ')} uA`, viol === 0, sets.map((s) => `${s.I}uA:${s.f.size}`).join(' ') + (viol ? `, ${viol} fibres lost at a higher current` : ''));
  // 2 initiation site (70 uA)
  const s70 = sets[3], bf = byFibre(s70.e); let far = 0, worst = 0;
  for (const f of s70.f) { const ev = bf.get(f).slice().sort((a, b) => a[1] - b[1]); const dz = Math.abs(d.z_nodes_mm[ev[0][0]] - zc); worst = Math.max(worst, dz); if (dz > 3) far++; }
  chk(`AS${id}: every AP at 70 uA starts within 3 mm of the cathode (z ${zc} mm)`, far === 0 && s70.f.size > 0, `${s70.f.size} fibres, farthest first node ${worst.toFixed(2)} mm`);
  // 3 activating function vs threshold (fibres fired within the ladder)
  const nodesZ = d.z_nodes_mm, Pn = (f, z) => { let j = 0; while (j < nZ - 2 && z > d.zProf_mm[j + 1]) j++; const a = (z - d.zProf_mm[j]) / (d.zProf_mm[j + 1] - d.zProf_mm[j]); return P[f * nZ + j] * (1 - a) + P[f * nZ + j + 1] * a; };
  const af = [], th = [];
  for (const f of fibres) {
    const t = threshold(P, f); if (!Number.isFinite(t)) continue;
    let mx = -Infinity; for (let n = 1; n < nodesZ.length - 1; n++) mx = Math.max(mx, -(Pn(f, nodesZ[n - 1]) - 2 * Pn(f, nodesZ[n]) + Pn(f, nodesZ[n + 1])));
    af.push(mx); th.push(t);
  }
  const rho = spearman(af, th);
  const thS = th.slice().sort((a, b) => a - b);
  chk(`AS${id}: fibres with a larger activating function have a lower threshold (Spearman < -0.7)`, rho < -0.7, `rho ${rho.toFixed(2)} over ${af.length} fibres, thresholds ${thS[0].toFixed(0)}-${thS[thS.length - 1].toFixed(0)} uA, median ${thS[Math.floor(thS.length / 2)].toFixed(0)}`);
  // 4 conduction velocity and 5 both ends
  const vel = []; let both = 0, one = 0;
  for (const f of s70.f) {
    const ev = bf.get(f), first = ev.slice().sort((a, b) => a[1] - b[1])[0], zi = d.z_nodes_mm[first[0]];
    const m = ev.find((x) => x[0] === nM), b = ev.find((x) => x[0] === nB);
    if (m && b) both++; else one++;
    if (m && m[1] - first[1] > 0.1) vel.push((d.z_nodes_mm[nM] - zi) / (m[1] - first[1]));
    if (b && b[1] - first[1] > 0.1) vel.push((zi - d.z_nodes_mm[nB]) / (b[1] - first[1]));
  }
  vel.sort((a, b) => a - b); const med = vel[Math.floor(vel.length / 2)];
  chk(`AS${id}: conduction velocity 45-57 m/s (median of ${vel.length})`, med > 45 && med < 57, `median ${med.toFixed(1)} m/s, range ${vel[0].toFixed(1)}-${vel[vel.length - 1].toFixed(1)}`);
  chk(`AS${id}: a single cathode sends every fired fibre's AP to both ends`, one === 0, `${both} both ends, ${one} one end only`);
}
{ const e = run(prof1(20), 0); chk('no current: no fibre fires', e.f.length === 0, `${e.f.length} events`); }
process.exit(T.every(Boolean) ? 0 : 1);
