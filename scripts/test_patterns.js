// test_patterns.js - direct runs that check the claims of docs/pattern_study.md and of the anode block analysis
// (scripts/anode_block_mechanism.js), on the fibre the viewer runs (viewer/mrg_fibre.js), every 3rd fibre line.
// A fibre is recruited when its AP reaches the muscle end (z = +29 mm), as in scripts/pattern_study.js.
//   1-4. single cathodes with SI = 1: at the amplitude of the study only the target fascicle reaches the muscle, all of it
//   5.   the window is narrow: a little above it (AS18 at 21 uA) another fascicle joins F8
//   6.   clip 05 (AS32 + AS34 at -16 uA each): F7 4/4 and F1 2/38, SI 0.95
//   7.   cathodic block: a fibre recruited by AS32 + AS34 at 15.5 uA does not reach the muscle at 1000 uA (why the thresholds are
//        searched upward from 2 uA and not by bisection from a high bound)
//   8.   DC anode AS14 at 160 uA with split returns (the viewer's default): no AP gets through; the APs that stop do so at nodes
//        depolarised by the returns (Na+ inactivated), not at nodes hyperpolarised by the anode
//   9.   AP detection (-20 mV, rise >= 100 mV/ms): in the preset Anode -> muscle the AP of F7 is seen at every node from the brain
//        end to +2 mm (it stops before the anode at +6.3 mm), also where the DC holds the nodes near -70 mV and its peak stays below
//        0 mV (a 0 mV level missed the nodes from -8 to -4.5 mm and from -3.4 to +2.4 mm)
//   10.  fixed cathode (docs/pattern_study.md, scripts/anode_count_study.js): a 20 uA DC anode 4 mm away (AS8, return AS2) raises
//        the threshold of cathode AS20 by more than 10 % (fibre 33: about 107 -> 124 uA), so a fibre fired at 115 uA is silenced:
//        not fired at all, toward either end, rather than blocked
// Run: node scripts/test_patterns.js   (about 1 min; exit code 1 if a check fails)
const { load, byFibre } = require('./fibre_sim.js');
const L = load(), { d } = L, nM = L.nodeAt(29), nB = L.nodeAt(-29), z = d.z_nodes_mm;
const fibres = [...Array(d.nFibres).keys()].filter((f) => f % 3 === 0);
const nFas = {}; fibres.forEach((f) => { nFas[d.fascicle[f]] = (nFas[d.fascicle[f]] || 0) + 1; });
let failed = 0;
const chk = (name, ok, info) => { console.log(`${ok ? 'PASS' : 'FAIL'} ${name}${info ? '  [' + info + ']' : ''}`); if (!ok) failed++; };

// fibres recruited at the muscle end by one 0.1 ms pulse, counted per fascicle
const recruited = (cur) => {
  const ev = L.sim([L.prof(cur)], [{ type: 'rect', t0: 0.2, w: 0.1 }], 1.8, fibres), by = {}, s = new Set();
  for (let k = 0; k < ev.f.length; k++) if (ev.n[k] === nM) s.add(ev.f[k]);
  for (const f of s) by[d.fascicle[f]] = (by[d.fascicle[f]] || 0) + 1;
  return { by, set: s };
};
const only = (by, T) => Object.keys(by).length === 1 && by[T] === nFas[T];
const fmt = (by) => Object.entries(by).map(([k, v]) => `F${k}:${v}/${nFas[k]}`).join(' ');

for (const [T, c, A] of [[8, 18, 14.1], [7, 20, 15.4], [10, 6, 14.4], [1, 22, 48.6]]) {
  const r = recruited({ [c]: -A });
  chk(`F${T}: AS${c} at ${A} uA recruits all of F${T} and nothing else`, only(r.by, T), fmt(r.by));
}
{ const r = recruited({ 18: -21 }); chk('F8: AS18 at 21 uA (above the window) also recruits another fascicle', Object.keys(r.by).length > 1, fmt(r.by)); }
{ const r = recruited({ 32: -16, 34: -16 }); chk('clip 05: AS32 + AS34 at 16 uA recruit F7 4/4 and F1 2/38', r.by[7] === 4 && r.by[1] === 2 && Object.keys(r.by).length === 2, fmt(r.by)); }
{
  const lo = recruited({ 32: -15.5, 34: -15.5 }).set, hi = recruited({ 32: -1000, 34: -1000 }).set;
  const lost = [...lo].filter((f) => !hi.has(f));
  chk('cathodic block: fibres recruited at 15.5 uA do not reach the muscle at 1000 uA', lost.length > 0, `fibres ${lost.join(', ')}`);
}
{
  // anode AS14 +160 uA, returns AS8 and AS2 -80 uA each: protocol of the viewer (DC trapezoid, stimulus 4 ms into the plateau)
  const tA = 6.2, dc = { type: 'trap', t0: 0.2, rise: 2, hold: 5.5, fall: 2 }, pulse = { type: 'rect', t0: tA, w: 0.1 };
  const pS = L.prof({ 19: -60, 20: -60, 21: -60, 22: -60, 23: -60, 24: -60 }), pB = L.prof({ 14: 160, 8: -80, 2: -80 });
  const evA = byFibre(L.sim([pS], [pulse], 10.5, fibres)), evB = byFibre(L.sim([pB], [dc], 10.5, fibres));
  const rAB = L.sim([pS, pB], [pulse, dc], 10.5, fibres, { probe: { t_ms: tA - 0.01, nodes: [...Array(d.nNodes).keys()] } }), evAB = byFibre(rAB);
  const vm = new Map(); for (let k = 0; k < rAB.probe.f.length; k++) vm.set(rAB.probe.f[k] * 1000 + rAB.probe.n[k], rAB.probe.v[k]);
  const order = z.map((zz, n) => n).filter((n) => z[n] < -4.3).sort((p, q) => z[q] - z[p]);
  let through = 0, depol = 0, hyper = 0;
  for (const f of fibres) {
    if (!(evA.get(f) || []).some(([n, t]) => n === nB && t >= tA)) continue;
    if ((evB.get(f) || []).some(([, t]) => t > tA - 1 && t < tA + 1.5)) continue;
    const first = new Map(); for (const [n, t] of evAB.get(f) || []) if (t >= tA && t < tA + 2.5 && !first.has(n)) first.set(n, t);
    let k = 0; while (k < order.length && first.has(order[k]) && (k === 0 || first.get(order[k]) >= first.get(order[k - 1]) - 0.01)) k++;
    if (k === order.length) { through++; continue; }
    const v = vm.get(f * 1000 + order[k]);
    if (v > -70) depol++; else if (v < -85) hyper++;
  }
  chk('anode AS14 160 uA, split returns: no AP passes unchanged; it stops at nodes depolarised by the returns',
    through === 0 && depol > 5 * hyper, `through ${through}, stopped at depolarised nodes ${depol}, at hyperpolarised nodes ${hyper}`);
}
{
  const tA = 6.2, dc = { type: 'trap', t0: 0.2, rise: 2, hold: 5.5, fall: 2 }, pulse = { type: 'rect', t0: tA, w: 0.1 };
  const f7 = fibres.filter((f) => d.fascicle[f] === 7), nS = L.nodeAt(2);
  const ev = byFibre(L.sim([L.prof({ 20: -70 }), L.prof({ 32: 80, 38: -40, 44: -40 })], [pulse, dc], 10.5, f7));
  const gaps = [];
  for (const f of f7) {
    const fired = new Set((ev.get(f) || []).filter(([, t]) => t >= tA && t < tA + 2.5).map(([n]) => n));
    for (let n = nB; n <= nS; n++) if (!fired.has(n)) gaps.push(`f${f}:${z[n].toFixed(1)}`);
  }
  chk('detection: AP of F7 seen at every node from the brain end to +2 mm in the preset Anode -> muscle', gaps.length === 0,
    gaps.length ? 'silent nodes ' + gaps.slice(0, 8).join(' ') : `${f7.length} fibres, no gap`);
}
{
  const tA = 6.2, dc = { type: 'trap', t0: 0.2, rise: 2, hold: 5.5, fall: 2 }, pulse = { type: 'rect', t0: tA, w: 0.1 };
  const pDC = L.prof({ 8: 20, 2: -20 }), pNone = L.prof({ 8: 1e-4 }), nM = L.nodeAt(29);
  const reaches = (I, b, node) => { const ev = L.sim([L.prof({ 20: -I }), b], [pulse, dc], 9.5, [33]); return ev.f.some((x, k) => ev.n[k] === node && ev.t[k] >= tA); };
  const thr = (b) => { let lo = 40, hi = 200; for (let i = 0; i < 10; i++) { const m = (lo + hi) / 2; if (reaches(m, b, nB)) hi = m; else lo = m; } return hi; };
  const t0 = thr(pNone), t1 = thr(pDC), silent = !reaches(115, pDC, nB) && !reaches(115, pDC, nM) && reaches(115, pNone, nB);
  chk('fixed cathode: a 20 uA DC anode 4 mm away raises the threshold of AS20 by > 10 % and silences a fibre fired at 115 uA (both ends)',
    t1 > 1.1 * t0 && silent, `fibre 33: ${t0.toFixed(1)} -> ${t1.toFixed(1)} uA (x${(t1 / t0).toFixed(2)}), at 115 uA silent: ${silent}`);
}
process.exit(failed ? 1 : 0);
