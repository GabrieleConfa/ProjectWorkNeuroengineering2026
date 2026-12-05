// anode_ratio_controls.js - controls for scripts/anode_ratio_scan.js: is the AP beyond the anode caused by the anode itself or by
// the net current leaving the cuff?
//   A. same anode current, net current 0 or not: cathode AS20 and anode AS14 with ratio 1 (net 0) at increasing currents, against
//      ratio 2-3 (net > 0); and an anode pulse longer than the cathodic one (ratio 1 but net != 0 after the cathode ends)
//   B. the same unequal pair with the excess current returned inside the cuff by a third contact (AS26, +4.3 mm, on the other
//      side of the cathode): net 0, so nothing has to leave through the cuff openings
// For each run: fibres fired, fibres whose first AP is at a cuff opening (12 <= |z| <= 19.5 mm), fibres reaching the brain end.
// Every 3rd fibre (131). Output: results/anode_ratio/controls.csv.  Run: node scripts/anode_ratio_controls.js
const fs = require('fs'), path = require('path');
const { load, byFibre, ROOT } = require('./fibre_sim.js');
const L = load(), { d, prof } = L;
const fibres = [...Array(d.nFibres).keys()].filter((f) => f % 3 === 0);

// channels: [{cur: {contact: uA}, w: pulse width ms}], all pulses start at 0.5 ms
function run(channels) {
  const m = byFibre(L.sim(channels.map((c) => prof(c.cur)), channels.map((c) => ({ type: 'rect', t0: 0.5, w: c.w })), 4, fibres));
  let opening = 0; const brain = new Set();
  for (const [f, l] of m) {
    const z = d.z_nodes_mm[l[0][0]];
    if (Math.abs(z) >= 12 && Math.abs(z) <= 19.5) opening++;
    if (l.some(([n]) => Math.abs(d.z_nodes_mm[n] + 29) < 0.7)) brain.add(f);
  }
  return { fired: m.size, opening, brain };
}

const rows = ['control,cathode_uA,cathode_ms,anode_uA,anode_ms,return_uA,ratio,net_uA,fired,first_AP_at_opening,targets,targets_reaching_brain,of'];
const add = (ctl, Ic, wc, Ia, wa, ret, target) => {
  const ch = [{ cur: { 20: -Ic }, w: wc }, { cur: { 14: Ia }, w: wa }];
  if (ret) ch.push({ cur: { 26: -ret }, w: wa });
  const r = run(ch), tg = [...target], reach = tg.filter((f) => r.brain.has(f)).length;
  rows.push([ctl, Ic, wc, Ia, wa, ret || 0, (Ia / Ic).toFixed(2), Ia - Ic - (ret || 0), r.fired, r.opening, tg.length, reach, fibres.length].join(','));
  console.log(rows[rows.length - 1]);
};
const target01 = run([{ cur: { 20: -90 }, w: 0.1 }]).brain, target05 = run([{ cur: { 20: -90 }, w: 0.5 }]).brain;
// A. net current
for (const [Ic, Ia] of [[90, 180], [90, 270], [180, 180], [270, 270], [540, 540]]) add('A_net', Ic, 0.1, Ia, 0.1, 0, target01);
add('A_net', 90, 0.1, 90, 0.5, 0, target01);                                    // ratio 1, anode outlasts the cathode
for (const [Ic, Ia] of [[90, 90], [270, 270], [90, 180]]) add('A_net', Ic, 0.5, Ia, 0.5, 0, target05);
// B. excess current returned inside the cuff
for (const w of [0.1, 0.5]) for (const r of [1.5, 2, 3, 4]) {
  add('B_unbalanced', 90, w, r * 90, w, 0, w === 0.1 ? target01 : target05);
  add('B_local_return', 90, w, r * 90, w, (r - 1) * 90, w === 0.1 ? target01 : target05);
}
fs.writeFileSync(path.join(ROOT, 'results', 'anode_ratio', 'controls.csv'), rows.join('\n') + '\n');
