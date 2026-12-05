// check_viewer_live.js - runs the live-simulation path of viewer/index.html in Node (same fibres.js, same shapeFn, same engine
// and the same block analysis), to test presets without a browser.  Usage: node scripts/check_viewer_live.js "<A>" "<B>" dc|hf f_kHz tB rB hold tA wA_us [stride]
const fs = require('fs'), path = require('path'), zlib = require('zlib'), vm = require('vm');
const ROOT = path.join(__dirname, '..');
const MRG = require(path.join(ROOT, 'viewer', 'mrg_fibre.js'));
const html = fs.readFileSync(path.join(ROOT, 'viewer', 'index.html'), 'utf8');
const src = html.slice(html.indexOf('function shapeFn(sh)'), html.indexOf('const LIVE_WORKER_SRC'));
const shapeFn = new Function(src + '; return shapeFn;')();            // the page's own function
let NVobj = {}; const NV = { setFibres: (d) => { NVobj = d; } };
vm.runInNewContext(fs.readFileSync(path.join(ROOT, 'results', 'viewer', 'UA01', 'fibres.js'), 'utf8'), { NV });
const d = NVobj, raw = zlib.gunzipSync(Buffer.from(d.data, 'base64'));
const q = new Int16Array(raw.buffer, raw.byteOffset, raw.byteLength / 2), row = {}; d.contacts.forEach((c, k) => { row[c] = k; });
const [A_, B_, mode, f, tB, rB, hold, tA, wA, str] = process.argv.slice(2);
const parse = (t) => { const o = {}; (t || '').split(/[,;\s]+/).filter(Boolean).forEach((s) => { const [i, I] = s.split(':').map(Number); if (row[i] !== undefined && I) o[i] = I; }); return o; };
const prof = (cur) => { const n = d.nFibres * d.nZ, out = new Float32Array(n); for (const [id, I] of Object.entries(cur)) { const b = row[id] * n, k = d.scale[row[id]] * I * 1e-6; for (let i = 0; i < n; i++) out[i] += q[b + i] * k; } return out; };
const A = parse(A_), B = parse(B_), hf = mode === 'hf', stride = +(str || 3);
const shA = { type: 'rect', t0: +tA, w: +wA / 1000 }, shB = hf ? { type: 'sine', t0: +tB, rise: +rB, hold: +hold, f: +f } : { type: 'trap', t0: +tB, rise: +rB, hold: +hold, fall: +rB };
const end = Math.max(+tA + +wA / 1000, +tB + 2 * +rB + +hold), tStop = end + 2.5;
const fibres = []; for (let i = 0; i < d.nFibres; i += stride) fibres.push(i);
const sim = (profs, shapes) => MRG.run({ nFibres: d.nFibres, nNodes: d.nNodes, channels: profs.map((p, i) => ({ prof: p, amp: shapeFn(shapes[i]), hf: shapes[i].type === 'sine' })),
  tStop_ms: tStop, diam_um: d.diam_um, zProf_mm: d.zProf_mm, zFirstNode_mm: d.zFirstNode_mm, fibres, maxAmps: profs.map(() => 1), dt_ms: hf ? 0.002 : undefined, vThr_mV: hf ? 20 : -20, dvdtMin_mV_ms: hf ? 0 : 100 }).events;
const nodeAt = (z) => d.z_nodes_mm.reduce((b, zz, i) => (Math.abs(zz - z) < Math.abs(d.z_nodes_mm[b] - z) ? i : b), 0);
const nM = nodeAt(29), nBr = nodeAt(-29);
const tMin = Object.keys(B).length ? +tA : -Infinity;
const set = (e, n, a = tMin, b = Infinity) => { const s = new Set(); for (let k = 0; k < e.f.length; k++) if (e.n[k] === n && e.t[k] >= a && e.t[k] < b) s.add(e.f[k]); return s; };
const pA = prof(A), ref = sim([pA], [shA]);
const ev = Object.keys(B).length ? sim([pA, prof(B)], [shA, shB]) : ref;
const onsetM = Object.keys(B).length ? set(ev, nM, -Infinity, +tA) : new Set();
const rm = set(ref, nM), em = set(ev, nM), rb = set(ref, nBr), eb = set(ev, nBr);
const fas = [...new Set(fibres.map((f) => d.fascicle[f]))].sort((a, b) => a - b);
console.log('fascicle: A alone -> muscle | with B | extra (fired by B) | brain A alone -> with B');
let tot = [0, 0];
for (const k of fas) { let n = 0, s = 0, x = 0, b0 = 0, b1 = 0, on = 0, nt = 0; fibres.forEach((f) => { if (d.fascicle[f] !== k) return; nt++; if (onsetM.has(f)) on++; if (rm.has(f)) { n++; if (em.has(f)) s++; } else if (em.has(f)) x++; if (rb.has(f)) { b0++; if (eb.has(f)) b1++; } });
  tot[0] += n; tot[1] += s; if (n || x || b0 || on) console.log(`  F${k}: ${n} | ${s} | ${x} | ${b0} -> ${b1}   onset ${on}/${nt}`); }
console.log(`TOTAL fibres to the muscle: A alone ${tot[0]}, with B ${tot[1]}; ${fibres.length} fibres simulated, ${new Set(ev.f).size} fire at least once`);
if (process.env.DEBUG_NODE) {
  const f0 = fibres[0]; const by = {}; for (let k = 0; k < ev.f.length; k++) if (ev.f[k] === f0) (by[ev.n[k]] = by[ev.n[k]] || []).push(ev.t[k]);
  console.log('fibre', f0, 'nM', nM, 'nodes with events', Object.keys(by).length, 'of', d.nNodes, '; events at nM', by[nM], 'nB', by[nBr]);
  const p = prof(B), nz = d.nZ; let mx = 0; for (let n = 0; n < nz; n++) if (d.zProf_mm[n] > 28 && d.zProf_mm[n] < 30) mx = Math.max(mx, Math.abs(p[f0 * nz + n])); console.log('max |potential| at z=28..30 mm for B at full amplitude [mV]', mx * 1e3);
}
