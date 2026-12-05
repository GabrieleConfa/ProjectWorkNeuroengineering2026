// anode_ratio_profiles.js - extracellular potential and activating function along the fibres for the contact pairs of
// scripts/anode_ratio_scan.js, 1 uA per contact (FEM, results/viewer/UA01/fibres.js). Used by scripts/plot_anode_ratio.py to split
// the field of "cathode Ic + anode r*Ic" into a balanced bipolar part, Ic * (V_anode - V_cathode), and the net part,
// (r - 1) * Ic * V_anode, which with the return on the grounded outer boundary leaves the insulating cuff through its two openings.
// Output: results/anode_ratio/profiles.csv (contact, fibre, z_mm, V_uV_per_uA): every 3rd fibre.
// Run: node scripts/anode_ratio_profiles.js
const fs = require('fs'), path = require('path');
const { load, ROOT } = require('./fibre_sim.js');
const { d, prof } = load();
const CONTACTS = [20, 14, 8, 2, 26, 23, 17, 11, 5, 29];
const lines = ['contact,fibre,z_mm,V_uV_per_uA'];
for (const c of CONTACTS) {
  const p = prof({ [c]: 1 });                                          // V for 1 uA
  for (let f = 0; f < d.nFibres; f += 3) for (let j = 0; j < d.nZ; j++) lines.push(`${c},${f},${d.zProf_mm[j].toFixed(4)},${(p[f * d.nZ + j] * 1e6).toFixed(3)}`);
}
fs.mkdirSync(path.join(ROOT, 'results', 'anode_ratio'), { recursive: true });
fs.writeFileSync(path.join(ROOT, 'results', 'anode_ratio', 'profiles.csv'), lines.join('\n') + '\n');
console.log(`${lines.length - 1} samples written`);
