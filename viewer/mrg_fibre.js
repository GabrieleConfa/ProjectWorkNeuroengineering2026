/* mrg_fibre.js - the MRG myelinated fibre (McIntyre, Richardson & Grill 2002) driven by the FEM extracellular potential,
   in JavaScript: runs in the browser (viewer/index.html, live simulation) and in Node (scripts/validate_mrg_js.py).

   Why it exists
     The viewer lets the user choose ANY pattern of contacts (cathodes, anodes, pulse timing) and see which fascicles fire and
     where the action potentials (APs) stop. NEURON cannot run in a web page and the pre-computed NEURON runs (volley_*.js) cover
     only a few settings, so the same fibre is solved here.

   What it is: a line-by-line port of src/block/mrg_fibre.py (itself MRGaxon.hoc of ModelDB 3810), i.e. the same equations NEURON
   integrates, not a simplification:
     - the double cable: for every compartment (node of Ranvier, MYSA, FLUT, 6 STIN, FLUT, MYSA ... 11 per internode) two voltages,
       the transmembrane voltage v and the potential w of the periaxonal space (NEURON's "extracellular" layer, with its
       longitudinal resistance xraxial and the myelin xg / xc to the outer medium, whose potential e is the FEM potential);
     - nodes: fast Na+, persistent Na+, slow K+ and leak channels of AXNODE.mod (rest -80 mV, Q10 at 37 C);
       paranodes / internodes: passive (g_pas, e_pas = -80 mV);
     - integration: backward Euler with dt = 5 us (like NEURON's default fixed step), channel gates by exponential Euler,
       the block-tridiagonal system of the 2 voltages solved at every step.
   Differences from NEURON: only the integration details (NEURON uses its own cnexp / sparse solver); validation on the FEM
   potentials of this nerve: scripts/validate_mrg_js.py (conduction velocity, thresholds of 240 fibre/contact pairs, anodal block).

   Inputs (viewer units: ms, mV, V, A)
     opts.diam_um     fibre diameter (MRG table: 5.7 ... 16)
     opts.nFibres, opts.nNodes (nodes of Ranvier of the fibre), opts.fibres (optional list of fibre indices to simulate;
                      events keep the true index)
     opts.zProf_mm    z of the nZ samples of the potential profile (ascending, mm); opts.zFirstNode_mm  z of the first node (mm)
     opts.channels    [{ prof: Float32Array(nFibres*nZ)  potential [V] along each fibre at the samples zProf_mm, for the channel
                         at full scale (the contacts' currents already included),
                         amp: function t_ms -> scale factor (0..1 or any) }]
                      the potential at every compartment centre is interpolated linearly between the samples (as
                      src/block/mrg_fibre.py does with the 50 um FEM profile)
     opts.tStop_ms, opts.dt_ms (default 0.005)
     opts.vThr_mV, opts.dvdtMin_mV_ms   AP detection: upward crossing of vThr_mV (default 0) at a node, rising at dvdtMin_mV_ms or
                      faster (default 0: no condition). The viewer uses -20 mV and 100 mV/ms: an AP whose peak stays below 0 mV
                      where a DC holds the nodes partly inactivated is still seen (its upstroke at -20 mV: 270-2400 mV/ms), and a
                      node pushed slowly above -20 mV by a DC is not (20-30 mV/ms)
   Output: { events: {f, n, t} }   AP events: fibre, node, time [ms]
*/
(function (root, factory) {
  const api = factory();
  api.workerSource = '(' + factory.toString() + ')';        // lets the page start Web Workers from this very code
  if (typeof module === 'object' && module.exports) module.exports = api;
  else root.MRGFibre = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  // MRGaxon.hoc table: fiberD -> [g, axonD, nodeD, paraD1, paraD2, deltax, paralength2, nl]
  const MRG = {
    5.7: [0.605, 3.4, 1.9, 1.9, 3.4, 500, 35, 80], 7.3: [0.630, 4.6, 2.4, 2.4, 4.6, 750, 38, 100],
    8.7: [0.661, 5.8, 2.8, 2.8, 5.8, 1000, 40, 110], 10.0: [0.690, 6.9, 3.3, 3.3, 6.9, 1150, 46, 120],
    11.5: [0.700, 8.1, 3.7, 3.7, 8.1, 1250, 50, 130], 12.8: [0.719, 9.2, 4.2, 4.2, 9.2, 1350, 54, 135],
    14.0: [0.739, 10.4, 4.7, 4.7, 10.4, 1400, 56, 140], 15.0: [0.767, 11.5, 5.0, 5.0, 11.5, 1450, 58, 145],
    16.0: [0.791, 12.7, 5.5, 5.5, 12.7, 1500, 60, 150]
  };
  const NODE_L = 1.0, MYSA_L = 3.0, SP1 = 0.002, SP2 = 0.004, SPI = 0.004;   // um
  const RHOA = 0.7e6;                                                        // Ohm um
  const MY_CM = 0.1, MY_GM = 0.001;                                          // per lamella membrane (uF/cm2, S/cm2)
  const CELSIUS = 37;

  // ---- AXNODE.mod: rates, tabulated every 0.05 mV between -140 and +100 mV ------------------------------------------------
  const Q1 = Math.pow(2.2, (CELSIUS - 20) / 10), Q2 = Math.pow(2.9, (CELSIUS - 20) / 10), Q3 = Math.pow(3.0, (CELSIUS - 36) / 10);
  const ex = (x) => (x < -100 ? 0 : Math.exp(x));
  const vt = (x, A, B, C) => { const y = (x + B) / C; return Math.abs(y) < 1e-6 ? A * C : (A * (x + B)) / (1 - ex(-y)); };
  const vtn = (x, A, B, C) => { const y = (x + B) / C; return Math.abs(y) < 1e-6 ? A * C : (A * (-(x + B))) / (1 - ex(y)); };
  function rates(v) { // [mp_inf, tau_mp, m_inf, tau_m, h_inf, tau_h, s_inf, tau_s]
    let a = Q1 * vt(v, 0.01, 27, 10.2), b = Q1 * vtn(v, 0.00025, 34, 10);
    const mpI = a / (a + b), mpT = 1 / (a + b);
    a = Q1 * vt(v, 1.86, 21.4, 10.3); b = Q1 * vtn(v, 0.086, 25.7, 9.16);
    const mI = a / (a + b), mT = 1 / (a + b);
    a = Q2 * vtn(v, 0.062, 114.0, 11.0); b = Q2 * 2.3 / (1 + ex(-(v + 31.8) / 13.4));
    const hI = a / (a + b), hT = 1 / (a + b);
    const v2 = v + 80;
    a = Q3 * 0.3 / (ex((v2 - 27) / -5) + 1); b = Q3 * 0.03 / (ex((v2 + 10) / -1) + 1);
    return [mpI, mpT, mI, mT, hI, hT, a / (a + b), 1 / (a + b)];
  }
  const V0 = -140, V1 = 100, DV = 0.05, NT = Math.round((V1 - V0) / DV) + 1;
  const TAB = new Float64Array(NT * 8);
  for (let i = 0; i < NT; i++) { const r = rates(V0 + i * DV); for (let k = 0; k < 8; k++) TAB[i * 8 + k] = r[k]; }
  function lookup(v, out) {
    let x = (Math.min(Math.max(v, V0), V1 - 1e-9) - V0) / DV; const i = Math.floor(x); x -= i; const o = i * 8;
    for (let k = 0; k < 8; k++) out[k] = TAB[o + k] * (1 - x) + TAB[o + 8 + k] * x;
  }

  // ---- geometry: the compartments of the fibre, as built by src/block/mrg_fibre.py ----------------------------------------
  // returns arrays over the compartments: C [uF], g [mS] (passive), Cx [uF], Gx [mS], Gi [mS] to the next compartment,
  // Gp [mS] to the next compartment, kind (0 node, 1 other), z (um, relative to the first node), and the node indices.
  function build(diam, nNodes) {
    const t = MRG[diam]; if (!t) throw new Error('MRG diameter ' + diam + ' not available');
    const [, axonD, nodeD, paraD1, paraD2, deltax, paralength2, nl] = t, D = diam, PI = Math.PI;
    const Rpn0 = (RHOA * 0.01) / (PI * (Math.pow(nodeD / 2 + SP1, 2) - Math.pow(nodeD / 2, 2)));
    const Rpn1 = (RHOA * 0.01) / (PI * (Math.pow(paraD1 / 2 + SP1, 2) - Math.pow(paraD1 / 2, 2)));
    const Rpn2 = (RHOA * 0.01) / (PI * (Math.pow(paraD2 / 2 + SP2, 2) - Math.pow(paraD2 / 2, 2)));
    const Rpx = (RHOA * 0.01) / (PI * (Math.pow(axonD / 2 + SPI, 2) - Math.pow(axonD / 2, 2)));
    const interlength = (deltax - NODE_L - 2 * MYSA_L - 2 * paralength2) / 6;
    const xgMy = MY_GM / (nl * 2), xcMy = MY_CM / (nl * 2);
    const secs = [];                                                  // {L, diam, Ra, cm, gpas, rpx, xg, xc, node}
    const node = () => ({ kind: 0, L: NODE_L, diam: nodeD, Ra: RHOA / 1e4, cm: 2, gpas: 0, rpx: Rpn0, xg: 1e10, xc: 0, node: true });
    const mysa = () => ({ kind: 1, L: MYSA_L, diam: D, Ra: RHOA * (1 / Math.pow(paraD1 / D, 2)) / 1e4, cm: 2 * paraD1 / D, gpas: 0.001 * paraD1 / D, rpx: Rpn1, xg: xgMy, xc: xcMy, node: false });
    const flut = () => ({ kind: 2, L: paralength2, diam: D, Ra: RHOA * (1 / Math.pow(paraD2 / D, 2)) / 1e4, cm: 2 * paraD2 / D, gpas: 0.0001 * paraD2 / D, rpx: Rpn2, xg: xgMy, xc: xcMy, node: false });
    const stin = () => ({ kind: 3, L: interlength, diam: D, Ra: RHOA * (1 / Math.pow(axonD / D, 2)) / 1e4, cm: 2 * axonD / D, gpas: 0.0001 * axonD / D, rpx: Rpx, xg: xgMy, xc: xcMy, node: false });
    secs.push(node());
    for (let i = 0; i < nNodes - 1; i++) { secs.push(mysa(), flut(), stin(), stin(), stin(), stin(), stin(), stin(), flut(), mysa(), node()); }
    const N = secs.length;
    const C = new Float64Array(N), gp = new Float64Array(N), Cx = new Float64Array(N), Gx = new Float64Array(N);
    const Gi = new Float64Array(N), Gpp = new Float64Array(N), isNode = new Uint8Array(N), zc = new Float64Array(N), kind = new Uint8Array(N), Area = new Float64Array(N);
    const nodeIdx = [], areaNode = PI * nodeD * NODE_L * 1e-8;
    let zs = 0;
    for (let k = 0; k < N; k++) {
      const s = secs[k], area = PI * s.diam * s.L * 1e-8;                        // cm2
      C[k] = s.cm * area; gp[k] = s.gpas * area * 1e3; Cx[k] = s.xc * area; Gx[k] = s.xg * area * 1e3; // uF, mS, uF, mS
      isNode[k] = s.node ? 1 : 0; if (s.node) nodeIdx.push(k); kind[k] = s.kind; Area[k] = area;
      zc[k] = zs + s.L / 2; zs += s.L;
      if (k < N - 1) {
        const n = secs[k + 1];
        const rhalf = (q) => q.Ra * (q.L / 2 * 1e-4) / (PI * Math.pow(q.diam / 2 * 1e-4, 2));   // Ohm
        Gi[k] = 1e3 / (rhalf(s) + rhalf(n));                                                      // mS
        Gpp[k] = 1e-3 / (s.rpx * (s.L / 2 * 1e-4) + n.rpx * (n.L / 2 * 1e-4));                    // xraxial MOhm/cm * cm -> MOhm; mS
      }
    }
    const z0 = zc[nodeIdx[0]];
    for (let k = 0; k < N; k++) zc[k] -= z0;
    return { N, C, gp, Cx, Gx, Gi, Gpp, isNode, zc, nodeIdx, areaNode, deltax, nodeD, kind, Area, axonD, interlength };
  }

  // ---- slow processes (OPTIONAL, opts.slow; off by default) ---------------------------------------------------------------------
  // MRG's slowest process is the nodal slow K+ (gate s, tau about 29 ms at rest). These four add the slower processes of a real myelinated axon. Their FORM is the
  // standard one (Hodgkin-Huxley gates, Goldman-free Nernst, saturable pump); their VALUES are assumptions of this project, chosen
  // in the ranges reported for mammalian/human axons, not fitted to data: treat their results as qualitative.
  //  kcnq : an EXTRA slow K+ (Kv7 / M-current) at the nodes, OFF by default: MRG's own slow K+ (gate s, tau about 30 ms at rest) already
  //         is the nodal IKs (Kv7 family), so turning this on adds a second, slower component (tau_q) for exploration only.
  //         I = gq q (v - EK),  dq/dt = (q_inf - q)/tau_q,  q_inf = 1/(1+exp(-(v - q_v)/q_k))
  //  ih   : HCN (Ih) on the internodal axolemma (STIN)    I = gh r (v - Eh),  dr/dt = (r_inf - r)/tau_r,  r_inf = 1/(1+exp((v - r_v)/r_k))
  //  pump : Na+/K+ pump driven by the axonal [Na+]i      I = Ip (f(Na) - f(Na0)),  f = (Na/(Na+Km))^3, 3 Na+ out per net charge;
  //         d[Na]/dt = (-(I_Naf + I_Nap) - 3 I_pump) / (F V_ax),  V_ax = axoplasm of one internode; Ip from the recovery time pumpTau_s
  //  kacc : K+ accumulation in the perinodal space       d[K]s/dt = I_K / (F V_s) - ([K]s - Ko0)/tauK,  V_s = node area x theta,
  //         EK = (RT/F) ln([K]s/Ki) used by every K current of the node (MRG slow K and Kv7)
  // The resting fluxes (K+ out through the open K channels, Na+ in through the persistent Na+ channels at -80 mV) are taken as balanced
  // by the resting pump and clearance: only the change from rest moves [K]s and [Na]i.
  // At rest (-80 mV, gates at steady state, Na = Na0, K = Ko0) every added current is cancelled by a constant holding current, so
  // the resting state, the thresholds of single pulses and all the validated results of MRG are unchanged when nothing slow happens.
  const SLOW_DEFAULTS = {
    kcnq: false, gq: 0.02, q_v: -50, q_k: 7, q_tau: 80,                 // S/cm2, mV, mV, ms   (assumed)
    ih: true, gh: 0.0003, r_v: -95, r_k: 8, r_tau: 150, Eh: -30,        // S/cm2, mV, mV, ms, mV (assumed)
    pump: true, Na0: 10, Km: 10, pumpTau_s: 20,                         // mM, mM, s           (assumed)
    kacc: true, Ki: 140, theta_nm: 100, tauK: 1.0                       // mM, nm, ms          (Ki, tauK assumed; Ko0 from EK = -90 mV)
    // theta_nm is the effective thickness of the perinodal space (its volume = node area x theta). It is not measured: with the
    // Frankenhaeuser-Hodgkin squid value (30 nm) the fibre stops conducting after 3-4 APs at 200 Hz, which mammalian myelinated axons
    // do not do (human tactile afferents of the median nerve follow vibration 1:1 at a few hundred Hz). 100 nm is the round value
    // for which 300 Hz and 500 Hz trains are followed 1:1 for 300 ms (test 8 of scripts/test_slow_processes.js; at 500 Hz the AP peak
    // drops to about -3 mV, so it is seen only with the -20 mV detection level). Above that the refractory period of MRG limits the rate
    // anyway. From 300 nm up the accumulation has no effect on conduction. The panel lets you change it.
  };
  const F_C = 96485, RT_F = 26.73;                                      // C/mol; mV at 37 C

  // ---- simulation --------------------------------------------------------------------------------------------------------------
  function run(opts) {
    const nF = opts.nFibres, nN = opts.nNodes, dt = opts.dt_ms || 0.005, tStop = opts.tStop_ms;
    const G = build(opts.diam_um || 10, nN), N = G.N, nodeIdx = G.nodeIdx;
    const gna = 3.0, gnap = 0.01, gk = 0.08, gl = 0.007, ena = 50, ek = -90, el = -90, epas = -80;   // mho/cm2, mV
    const chans = opts.channels, nC = chans.length, nSteps = Math.round(tStop / dt);
    // slow processes: parameters, state and the constant holding currents that keep the resting state at -80 mV
    const SL = opts.slow ? Object.assign({}, SLOW_DEFAULTS, opts.slow) : null;
    let qg, rg, Na, Ks, compN = 0, compS = 0, Ko0 = 0, VaxL = 0, VsL = 0, IpA = 0, fNa0 = 0, slowMax = null;
    if (SL) {
      qg = new Float64Array(nN); rg = new Float64Array(N); Na = new Float64Array(nN); Ks = new Float64Array(nN);
      Ko0 = SL.Ki * Math.exp(-90 / RT_F);                                // 4.83 mM: EK = -90 mV of MRG at rest
      const qInf = (x) => 1 / (1 + Math.exp(-(x - SL.q_v) / SL.q_k)), rInf = (x) => 1 / (1 + Math.exp((x - SL.r_v) / SL.r_k));
      SL.qInf = qInf; SL.rInf = rInf;
      compN = SL.kcnq ? -SL.gq * qInf(-80) * (-80 - -90) : 0;           // mho/cm2 x mV, per node area
      compS = SL.ih ? -SL.gh * rInf(-80) * (-80 - SL.Eh) : 0;           // per STIN area
      VaxL = Math.PI * Math.pow(G.axonD / 2, 2) * G.deltax * 1e-15;      // L, axoplasm of one internode
      VsL = G.areaNode * SL.theta_nm * 1e-7 * 1e-3;                      // L (cm2 x cm x 1e-3)
      fNa0 = Math.pow(SL.Na0 / (SL.Na0 + SL.Km), 3);
      const dfdNa = 3 * Math.pow(SL.Na0 / (SL.Na0 + SL.Km), 2) * SL.Km / Math.pow(SL.Na0 + SL.Km, 2) * 1e3;   // per M
      IpA = SL.pump ? (F_C * VaxL) / (3 * SL.pumpTau_s * dfdNa) * 1e6 : 0;   // uA: the pump brings an excess of Na back with pumpTau_s
      slowMax = { K: 0, Na: 0, q: 0, rMin: 1 };
      const tmp = new Float64Array(8); lookup(-80, tmp);                  // resting fluxes (uA) that the clearance / pump balance at rest
      SL.IKrest = (gk * tmp[6] + (SL.kcnq ? SL.gq * qInf(-80) : 0)) * (-80 - ek) * G.areaNode * 1e3;
      SL.INarest = (gna * Math.pow(tmp[2], 3) * tmp[4] + gnap * Math.pow(tmp[0], 3)) * (-80 - ena) * G.areaNode * 1e3;
    }
    const events = { f: [], n: [], t: [] };
    const trN = opts.traceNodes || [], trEvery = opts.traceEvery || 10; if (trN.length) events.trace = { t: [], v: trN.map(() => []) };
    // opts.probe = { t_ms, nodes: [node numbers] }: the transmembrane voltage of those nodes of every fibre at the first step at or after t_ms (events.probe.{f,n,v})
    const PR = opts.probe || null; if (PR) events.probe = { f: [], n: [], v: [] };
    const tmp = new Float64Array(8);
    // state
    const v = new Float64Array(N), w = new Float64Array(N);
    const mp = new Float64Array(nN), m = new Float64Array(nN), h = new Float64Array(nN), s = new Float64Array(nN);
    const e = new Float64Array(N), ePrev = new Float64Array(N);          // applied extracellular potential [mV], now and previous step
    const Dv = new Float64Array(N), Dw = new Float64Array(N), r1 = new Float64Array(N), r2 = new Float64Array(N);
    // block-tridiagonal work arrays: D' blocks (a b / b d, symmetric), their inverses and the modified right-hand sides
    const Ia = new Float64Array(N), Ib = new Float64Array(N), Id = new Float64Array(N), R1 = new Float64Array(N), R2 = new Float64Array(N);
    const amps = new Float64Array(nC), ampPrev = new Float64Array(nC);
    const mask = new Uint8Array(nN), hfMask_mV = opts.hfMask_mV === undefined ? 100 : opts.hfMask_mV;   // nodes under a strong kHz field: not scored
    const up = new Uint8Array(nN), vThr = opts.vThr_mV === undefined ? 0 : opts.vThr_mV;   // spike detection level [mV]
    const dvMin = (opts.dvdtMin_mV_ms || 0) * dt, vLast = new Float64Array(nN);          // smallest rise per step [mV] at the crossing
    // linear interpolation weights from the profile samples to the compartment centres
    const zP = opts.zProf_mm, nZ = zP.length, seg = new Int32Array(N), frac = new Float64Array(N);
    for (let k = 0; k < N; k++) {
      const z = opts.zFirstNode_mm + G.zc[k] * 1e-3; let j = 0;
      while (j < nZ - 2 && z > zP[j + 1]) j++;
      seg[k] = j; frac[k] = Math.min(1, Math.max(0, (z - zP[j]) / (zP[j + 1] - zP[j])));
    }
    const list = opts.fibres || Array.from({ length: nF }, (_, i) => i);
    const Pc = new Float64Array(nZ * nC);                                // potential along the fibre, per channel, V
    const eNode = new Float64Array(nZ);
    for (const i of list) {
      let prDone = false;
      // skip fibres that the field cannot excite (potential below 0.05 mV even at the largest scale)
      let big = 0; for (let c = 0; c < nC; c++) { let mx = 0; const p = chans[c].prof; for (let n = 0; n < nZ; n++) mx = Math.max(mx, Math.abs(p[i * nZ + n])); big += mx * (opts.maxAmps ? opts.maxAmps[c] : 1); }
      if (big < 5e-5) continue;
      for (let c = 0; c < nC; c++) for (let n = 0; n < nZ; n++) Pc[c * nZ + n] = chans[c].prof[i * nZ + n];
      // initial state: v = -80 mV everywhere, gates at their steady state, w = 0
      // nodes where a kHz channel (chans[c].hf) is so strong (> hfMask_mV: the membrane then swings by more than 100 mV) that they are not scored: there the potential follows the
      // field (it crosses the detection level at every cycle) and is not an AP; APs are scored outside the field (the far nodes)
      mask.fill(0);
      for (let c = 0; c < nC; c++) if (chans[c].hf) for (let q = 0; q < nN; q++) {
        const k = nodeIdx[q], j = seg[k], a = Pc[c * nZ + j] * (1 - frac[k]) + Pc[c * nZ + j + 1] * frac[k];
        if (Math.abs(a) * 1e3 > hfMask_mV) mask[q] = 1;
      }
      v.fill(-80); w.fill(0); e.fill(0); ePrev.fill(0); ampPrev.fill(0); up.fill(0); vLast.fill(-80);
      lookup(-80, tmp); mp.fill(tmp[0]); m.fill(tmp[2]); h.fill(tmp[4]); s.fill(tmp[6]);
      if (SL) { qg.fill(SL.qInf(-80)); rg.fill(SL.rInf(-80)); Na.fill(SL.Na0); Ks.fill(Ko0); }
      for (let step = 0; step < nSteps; step++) {
        const t1 = (step + 1) * dt;
        for (let c = 0; c < nC; c++) amps[c] = chans[c].amp(t1);
        // applied potential at the new time (backward Euler), mV; interpolated to the compartments
        for (let n = 0; n < nZ; n++) { let x = 0; for (let c = 0; c < nC; c++) x += amps[c] * Pc[c * nZ + n]; eNode[n] = x * 1e3; }
        for (let k = 0; k < N; k++) { const j = seg[k]; e[k] = eNode[j] * (1 - frac[k]) + eNode[j + 1] * frac[k]; }
        // channel conductances and currents at the nodes (state at the start of the step)
        for (let q = 0; q < nN; q++) {
          const k = nodeIdx[q], vn = v[k]; lookup(vn, tmp);
          const gNa = gna * m[q] * m[q] * m[q] * h[q], gNap = gnap * mp[q] * mp[q] * mp[q], gK = gk * s[q];
          const A = G.areaNode * 1e3;                                    // mho/cm2 x cm2 -> mS
          if (!SL) {
            const gt = (gNa + gNap + gK + gl) * A, Iion = ((gNa + gNap) * (vn - ena) + gK * (vn - ek) + gl * (vn - el)) * A; // mS, uA
            Dv[k] = gt; Dw[k] = Iion;                                    // reuse as node conductance / current for this step
          } else {
            const EK = SL.kacc ? RT_F * Math.log(Ks[q] / SL.Ki) : ek, gQ = SL.kcnq ? SL.gq * qg[q] : 0;
            const Ipump = SL.pump ? IpA * (Math.pow(Na[q] / (Na[q] + SL.Km), 3) - fNa0) : 0;       // uA, outward
            const gt = (gNa + gNap + gK + gQ + gl) * A;
            Dv[k] = gt; Dw[k] = ((gNa + gNap) * (vn - ena) + (gK + gQ) * (vn - EK) + gl * (vn - el) + compN) * A + Ipump;
          }
        }
        // assemble and solve the block-tridiagonal system  [v', w'] (2 unknowns per compartment)
        for (let k = 0; k < N; k++) {
          const gL = k > 0 ? G.Gi[k - 1] : 0, gR = k < N - 1 ? G.Gi[k] : 0, pL = k > 0 ? G.Gpp[k - 1] : 0, pR = k < N - 1 ? G.Gpp[k] : 0;
          const gs = gL + gR, ps = pL + pR, cdt = G.C[k] / dt, xdt = G.Cx[k] / dt;
          let gt, i0;
          if (G.isNode[k]) { gt = Dv[k]; i0 = Dw[k]; } else { gt = G.gp[k]; i0 = G.gp[k] * (v[k] - epas); }
          if (SL && SL.ih && G.kind[k] === 3) { const A3 = G.Area[k] * 1e3, gH = SL.gh * rg[k] * A3; gt += gH; i0 += gH * (v[k] - SL.Eh) + compS * A3; }
          // row 1 (internal node): (C/dt + gt + gs) v' + gs w' - Gi (v'_j + w'_j)  = (C/dt + gt) v - Iion
          // row 2 (periaxonal node): gs v' + (Cx/dt + Gx + ps + gs) w' - Gp w'_j - Gi (v'_j + w'_j) = Cx/dt (w - e_old + e_new) + Gx e_new
          const a = cdt + gt + gs, b = gs, d = xdt + G.Gx[k] + ps + gs;
          r1[k] = (cdt + gt) * v[k] - i0;
          r2[k] = xdt * (w[k] - ePrev[k] + e[k]) + G.Gx[k] * e[k];
          // forward elimination with the off-diagonal blocks  O = [[-g, -g], [-g, -(g + p)]]
          let da = a, db = b, dd = d, ra = r1[k], rb = r2[k];
          if (k > 0) {
            const g = gL, p = pL;                                        // block between k-1 and k (symmetric)
            const ia = Ia[k - 1], ib = Ib[k - 1], id = Id[k - 1];        // inverse of D'_{k-1}: [[ia, ib], [ib, id]]
            // W = O * inv(D'_{k-1}) ; O = [[-g, -g], [-g, -(g+p)]]
            const w11 = -g * ia - g * ib, w12 = -g * ib - g * id, w21 = -g * ia - (g + p) * ib, w22 = -g * ib - (g + p) * id;
            // D'_k = D_k - W * O
            da -= w11 * -g + w12 * -g; db -= w11 * -g + w12 * -(g + p);
            const dc = -(w21 * -g + w22 * -g); const dd2 = -(w21 * -g + w22 * -(g + p));
            // D is symmetric analytically; keep db and use the computed dd
            dd += dd2; void dc;
            ra -= w11 * R1[k - 1] + w12 * R2[k - 1]; rb -= w21 * R1[k - 1] + w22 * R2[k - 1];
          }
          const det = da * dd - db * db;
          Ia[k] = dd / det; Ib[k] = -db / det; Id[k] = da / det; R1[k] = ra; R2[k] = rb;
        }
        // back substitution
        {
          const k = N - 1; v[k] = Ia[k] * R1[k] + Ib[k] * R2[k]; w[k] = Ib[k] * R1[k] + Id[k] * R2[k];
          // (v, w hold the NEW values from here on; the old v is no longer needed)
        }
        for (let k = N - 2; k >= 0; k--) {
          const g = G.Gi[k], p = G.Gpp[k];
          const vj = v[k + 1], wj = w[k + 1];
          // x_k = inv(D'_k) (R_k - U_k x_{k+1}),  U_k = O_k = [[-g, -g], [-g, -(g+p)]]
          const ua = R1[k] + g * vj + g * wj, ub = R2[k] + g * vj + (g + p) * wj;
          v[k] = Ia[k] * ua + Ib[k] * ub; w[k] = Ib[k] * ua + Id[k] * ub;
        }
        for (let k = 0; k < N; k++) ePrev[k] = e[k];
        // gates advanced with the NEW voltage (NEURON's staggered scheme: v at the end of the step, states at the half step)
        for (let q = 0; q < nN; q++) {
          lookup(v[nodeIdx[q]], tmp);
          mp[q] += (tmp[0] - mp[q]) * (1 - Math.exp(-dt / tmp[1]));
          m[q] += (tmp[2] - m[q]) * (1 - Math.exp(-dt / tmp[3]));
          h[q] += (tmp[4] - h[q]) * (1 - Math.exp(-dt / tmp[5]));
          s[q] += (tmp[6] - s[q]) * (1 - Math.exp(-dt / tmp[7]));
        }
        if (SL) {
          const A = G.areaNode * 1e3;
          for (let q = 0; q < nN; q++) {
            const vn = v[nodeIdx[q]];
            if (SL.kcnq) qg[q] += (SL.qInf(vn) - qg[q]) * (1 - Math.exp(-dt / SL.q_tau));
            const EK = SL.kacc ? RT_F * Math.log(Ks[q] / SL.Ki) : ek;
            if (SL.kacc) {                                                // K+ leaving the node through its K channels (uA, outward > 0)
              const IK = (gk * s[q] + (SL.kcnq ? SL.gq * qg[q] : 0)) * (vn - EK) * A;
              Ks[q] += ((IK - SL.IKrest) * 1e-6 * dt * 1e-3 / F_C / VsL) * 1e3 - (Ks[q] - Ko0) * dt / SL.tauK;
              if (Ks[q] < 0.1) Ks[q] = 0.1;
              if (Ks[q] > slowMax.K) slowMax.K = Ks[q];
            }
            if (SL.pump) {                                                // Na+ entering through the Na channels (uA, inward < 0), pumped out
              const INa = (gna * m[q] * m[q] * m[q] * h[q] + gnap * mp[q] * mp[q] * mp[q]) * (vn - ena) * A;
              const Ip = IpA * (Math.pow(Na[q] / (Na[q] + SL.Km), 3) - fNa0);
              Na[q] += ((-(INa - SL.INarest) - 3 * Ip) * 1e-6 * dt * 1e-3 / F_C / VaxL) * 1e3;
              if (Na[q] > slowMax.Na) slowMax.Na = Na[q];
            }
            if (SL.kcnq && qg[q] > slowMax.q) slowMax.q = qg[q];
          }
          if (SL.ih) for (let k = 0; k < N; k++) if (G.kind[k] === 3) { rg[k] += (SL.rInf(v[k]) - rg[k]) * (1 - Math.exp(-dt / SL.r_tau)); if (rg[k] < slowMax.rMin) slowMax.rMin = rg[k]; }
        }
        if (trN.length && step % trEvery === 0) {
          events.trace.t.push(+t1.toFixed(4)); trN.forEach((q, a) => events.trace.v[a].push(+v[nodeIdx[q]].toFixed(2)));
          if (SL) { if (!events.trace.K) { events.trace.K = trN.map(() => []); events.trace.Na = trN.map(() => []); events.trace.q = trN.map(() => []); }
            trN.forEach((q, a) => { events.trace.K[a].push(+Ks[q].toFixed(3)); events.trace.Na[a].push(+Na[q].toFixed(5)); events.trace.q[a].push(+qg[q].toFixed(4)); }); }
        }
        if (PR && !prDone && t1 >= PR.t_ms) { prDone = true; for (const q of PR.nodes) { events.probe.f.push(i); events.probe.n.push(q); events.probe.v.push(+v[nodeIdx[q]].toFixed(1)); } }
        for (let q = 0; q < nN; q++) {
          const vq = v[nodeIdx[q]], u = !mask[q] && vq >= vThr ? 1 : 0;
          if (u && !up[q] && vq - vLast[q] >= dvMin) { events.f.push(i); events.n.push(q); events.t.push(+t1.toFixed(4)); }
          up[q] = u; vLast[q] = vq;
        }
      }
    }
    if (SL) events.slow = slowMax;
    return { events };
  }

  return { run, build, MRG, SLOW_DEFAULTS };
});
