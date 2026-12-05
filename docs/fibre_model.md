# From contact current to action potential: the equations of the model

This page explains, with the equations, what the viewer computes when you press Stimulate, which part comes from the literature,
which part was measured here, and which part is an assumption. The complete version, with every rate function, the slow processes, the
rules of the results and a user guide, is `docs/model_equations.pdf` (source `docs/model_equations.html`, made by
`node scripts/make_equations_pdf.js`; also in the viewer: button *Σ equations* or key Q). Code: `src/` (MATLAB, FEM), `viewer/mrg_fibre.js` (fibre), `viewer/index.html`
(patterns, returns, classification, drawing).

## 1. Extracellular field (FEM, MATLAB)

The tissue is a volume conductor. At the frequencies of neural stimulation (pulses of 100 us, kHz blocks) the quasi-static approximation holds,
so the potential `phi` obeys

    div( sigma grad phi ) = - I_source        sigma = conductivity tensor (anisotropic along the nerve axis z)

solved with tetrahedral finite elements, **once per contact at 1 uA** (48 solutions). The perineurium is a thin layer (a jump of potential
across the interface, test `testThinLayerFEM/thinLayerJump`). The PDMS sleeve is an insulator; the ends of the nerve are insulated; the outer
boundary is the return (ground) of a monopolar stimulus. Because the equation is linear, any pattern is a weighted sum:

    phi(x, y, z, t) = sum_k  I_k(t) * phi_k(x, y, z)          (phi_k = field of contact k at 1 uA)

This is why the viewer can change patterns, currents and waveforms in real time without solving the FEM again.
*Source:* standard volume-conductor model; conductivities and geometry in `config/pw6_3d_params.m` (each value is marked as literature or assumed).

## 2. From the field to the fibre: the extracellular potential and the activating function

Along the axis of each fibre the field is sampled (every 50 um in the NEURON scripts; in the viewer at 233 points, every 0.2875 mm = a quarter
of an internode, linearly interpolated to the compartments): `Ve(z, t) = phi(x_fibre, y_fibre, z, t)`. To first order the fibre is
excited where the second spatial derivative of `Ve` is positive (Rattay's activating function):

    AF(z) = d2 Ve / dz2        discrete:  AF_n = ( Ve[n-1] - 2 Ve[n] + Ve[n+1] ) / dz2   (dz = internode)

Under a cathode AF > 0 and the nodes depolarise; under an anode AF < 0 and they hyperpolarise; on the two flanks of an anode AF changes sign
and a *virtual cathode* appears. The activating function only ranks the sites; the decision is taken by the full fibre model of the next section.

## 3. The fibre: MRG double cable (McIntyre, Richardson and Grill 2002)

A myelinated axon of 10 um (axon 6.9 um, node 3.3 um, internode 1150 um, 120 myelin lamellae) is a chain of 11 compartments per internode:
node of Ranvier, MYSA, FLUT, 6 STIN, FLUT, MYSA. Every compartment has two voltages: the transmembrane voltage `v` and the potential `w` of the
periaxonal space under the myelin, both driven by the extracellular potential `e = Ve`:

    Cm dv/dt = - I_ion(v) - g_pas (v - E_pas) + (axial currents to the neighbours, written with v and w)
    myelin:  current  g_my (w - e)  and  C_my d(w - e)/dt   (lamellae in series)

Only the nodes have active channels (AXNODE.mod): fast sodium, persistent sodium, slow potassium and a leak,

    I_Naf = g_Naf * m^3 * h * (v - E_Na)
    I_Nap = g_Nap * mp^3     * (v - E_Na)
    I_K   = g_K   * s        * (v - E_K)
    I_L   = g_L              * (v - E_L)

each gate x in {m, h, mp, s} follows the Hodgkin-Huxley form

    dx/dt = ( x_inf(v) - x ) / tau_x(v),      x_inf = alpha / (alpha + beta),   tau_x = 1 / (alpha + beta)
    alpha, beta = A (v + B) / (1 - exp(-(v + B)/C))   (constants of the paper), rates scaled by Q10 (2.2 m and mp, 2.9 h, 3.0 s) at 37 C

Resting potential -80 mV. Paranodes and internodes are passive. At rest the slow K+ gate `s` has tau about 29 ms: it is the nodal slow
K+ current (Kv7/KCNQ family) and gives MRG a slow accommodation of its own (the threshold rises by about 7 % during a 100 ms subthreshold
depolarisation, `scripts/test_slow_processes.js` check 4). This is a Hodgkin-Huxley-type conductance model with cable structure
(NOT an integrate-and-fire model, which has no channels and therefore no anode-break and no anodal block).

**Integration** (`viewer/mrg_fibre.js`): backward Euler, dt = 5 us (the default fixed step of NEURON); the block-tridiagonal system of the two
voltages is solved at every step; the gates are advanced exactly over the step (`x <- x_inf + (x - x_inf) exp(-dt/tau)`); rates are tabulated every
0.05 mV between -140 and +100 mV. **AP** = upward crossing of a level at a node: 0 mV by default; the viewer and the Node studies use -20 mV
with a rise of at least 100 mV/ms (see 5b). It is a line-by-line port of the Python/NEURON implementation
(`src/block/mrg_fibre.py`, MRGaxon.hoc, ModelDB 3810) and was **validated** against NEURON on the FEM potentials of this nerve:
conduction velocity 51.3 m/s, ratio of thresholds 1.000 over 240 fibre/contact pairs, same anodal block (`scripts/validate_mrg_js.py`).

Shape of the AP at a node (measured here, 150 uA cathode, trace 12 mm away): rest -80 mV, upstroke in about 0.05 ms, peak +28 mV, repolarisation
in about 0.5 ms, slow tail. At 50 m/s that is a front 2.5 mm long and a tail of about 25 mm. The animation of the viewer draws this shape
(table `AP_TMPL` in `viewer/index.html`).

## 4. Cathode, anode, block

* **Cathode** (negative current): AF > 0 under the contact. A fibre fires when the depolarisation reaches the sodium threshold; the AP runs both ways.
  Measured thresholds (100 us, `scripts/viewer_thresholds.js`): first fibre of the nearest fascicle 9-13 uA for a contact with the tip inside a
  fascicle, 15-25 uA (small fascicles) or 50-80 uA (F1, F2) for the whole fascicle; whole nerve about 140 uA.
* **Anode** (positive current): AF < 0 under it. The nodes are hyperpolarised and an AP arriving cannot reach the threshold of the next node: it stops
  (anodal block). The flanks are virtual cathodes: above some current they fire fibres themselves. Measured: ring of 6 anodes (+320 uA, returns behind)
  stops the stimulus AP in 131 of 131 fibres towards one side (`scripts/anode_whole_nerve.js`); counted at the far end of the nerve (viewer, rule of 5b),
  110 of 131 receive nothing and 21 receive an AP 1.3-1.7 ms after the stimulus, started about 12 mm beyond the ring where its DC returns hold the
  membrane near threshold (*late*).
* **Return of an anode**: current must close. It is a DC cathode: placed between the stimulus and the anode it depolarises the stimulus site, so the
  viewer puts it *behind* the anode (rule in `docs/block.md` 6d). Default since 2026-12-04, **split**: the return is shared, half to the contact of the
  same lead one station behind the anode and half to the one two stations behind (net 0, each return carries half). The weaker a return, the less it
  fires the fibres beside it and the less it re-excites the fibre beyond the anode.
  Why: a monopolar anode inside the 30 mm insulating cuff (z -15 ... +15 mm) must send its current out of the cuff ends, and there the field depolarises
  the fibres. Measured (bisection-free scan, stimulus AS20 -70 uA, ring of 6 anodes at +6.3 mm, 131 simulated fibres): with the return on the grounded
  surface, from 10 uA per contact every one of the 131 fibres fires, and all of them first at z = 10 ... 20 mm, i.e. at the cuff end (+15 mm); with 5 uA none
  does. With one full return behind the ring the stimulus AP of F-lines passes in 11 of 14 at 30 uA and still in 1 of 14 at 60 uA; with the split return
  it passes in 4 of 14 at 30 uA and in 0 of 14 at 60 uA, all 14 blocked (not silent). Preset *Anode -> muscle* (AS32 +80 uA): F7 blocked 4 of 4 lines (3 of 4,
  one *late*, with a single return).
  Not solved by any return: in every configuration tried the anodes fire all fibres at their switch-on from about 10-20 uA per contact (the onset volley,
  as in every DC block described in the literature); the block holds after it. The onset is shown separately in the panel ("fired by anodes").
* **Anode break**: when a strong DC anode is switched off the hyperpolarised nodes rebound and fire. The viewer counts the fibres that the anodes fire on
  their own (message in the panel) and does not hide them silently.

## 4b. Slow processes (optional: checkbox "slow processes")

Off by default (then the model is exactly the validated MRG). Their form is standard, their values are assumptions; with no stimulus
holding currents keep the resting state at -80 mV, so single-pulse thresholds do not change.

    Ih (STIN):        I_h = g_h r (v - E_h),   dr/dt = (r_inf - r)/tau_r,  r_inf = 1/(1 + exp((v + 95)/8))      g_h 0.3 mS/cm2, tau_r 150 ms, E_h -30 mV
    Na/K pump:        I_p = Ip [f(Na) - f(Na0)],  f = (Na/(Na + 10 mM))^3;   dNa/dt = (-(I_Na - I_Na,rest) - 3 I_p)/(F V_axon),  recovery 20 s
    K+ accumulation:  d[K]s/dt = (I_K - I_K,rest)/(F A_node theta) - ([K]s - 4.83 mM)/tau_K,   E_K = 26.7 mV ln([K]s/140 mM),  tau_K 1 ms
    extra Kv7 (off):  I_Q = g_Q q (v - E_K),   q_inf = 1/(1 + exp(-(v + 50)/7)),  tau_q 80 ms,  g_Q 20 mS/cm2

`theta` (perinodal width) is calibrated, not measured: with the squid value (30 nm, Frankenhaeuser and Hodgkin 1956) the fibre stops conducting after
3-4 APs at 200 Hz, which mammalian axons do not do; 100 nm (default) follows 300 Hz and 500 Hz 1:1 for 300 ms (at 500 Hz the AP peak drops
from +29 to about -3 mV); above that the refractory period of MRG limits the rate anyway (700 Hz: 151/200 pulses without, 135/200 with the accumulation);
from about 300 nm the accumulation has no effect. Results at 500 Hz and above therefore depend on an assumption. Tests: `node scripts/test_slow_processes.js` (8 checks).

## 5. Power and safety

Charge per pulse `Q = I * width`; density `Q / area_contact`. The viewer compares them with the platinum charge-injection capacity (20 / 100 / 300 uC/cm2)
and with the Shannon limit (`log D = k - log Q`, `k = 1.75`); a DC block is flagged because platinum cannot deliver DC without irreversible reactions.

## 5b. How the results are scored

An AP is an upward crossing of -20 mV at a node rising at 100 mV/ms or faster (+20 mV with a kHz block, no rate condition). At 0 mV the APs whose
peak stays below 0 mV (nodes held near -70 mV by a DC, fast trains with K+ accumulation) were missed; the rate condition rejects nodes that a DC
pushes slowly above -20 mV (20-30 mV/ms, against 270-2400 mV/ms for an AP). An AP counts if the fibre fires at 4 or more nodes. Arrival = the node nearest to -29 mm (brain) or +29 mm (muscle). With a block B the viewer also
runs B alone and A alone: an event within 0.4 ms and 2 nodes of an event of B alone is B's own (switch-on, anode-break) and is hidden unless asked.
Per fibre and end, for the fibres that A alone sends there (arrival t1), with t2 the first arrival with A + B (B's own APs removed):
*fired by anodes* (B alone sends an AP to that end between just before the stimulus and t2 + 0.4 ms), *pass* (t2 exists, at any time before the end of
the run), *late* (a pass with t2 - t1 > 0.3 ms), *blocked* (no arrival, the fibre fired at 3 or more nodes near the cathode), *silent* (the stimulus no
longer fires it).
Why *late* (2026-12-04): the table showed F7 reaching the muscle while the classification, which looked only 1.2 ms after the stimulus, called it blocked.
The membrane traces show what happens: the stimulus AP dies under the anode (peak -102 mV), its electrotonic tail crosses the zone of the DC return
(held at -38 mV, Na+ inactivated) and a new AP starts 4-5 mm beyond, about 0.5 ms later, and reaches the muscle. With the ring at 320 uA a new AP starts
about 12 mm beyond the ring, triggered by the far field of the monopolar stimulus in fibres that the DC returns hold near threshold. In both cases the end
receives an AP caused by the stimulus, so the block fails for that fibre; *late* says it was not a normal crossing.

## 6. Fibres per fascicle and axons (what is computed and what is assumed)

* **Fibre lines**: one line every 100 um inside the endoneurium, at least 10 um from the wall (`config/block_params.m`: `fibreStepXY_m`, `fibreInset_m`, both
  *assumed*). The number per fascicle follows from its area and the pitch (deterministic, no random draw). The viewer simulates every third line.
* **Axons**: the nerve holds about 20 000 myelinated axons (20 428 at one upper-arm level, 20 028 at another; Delgado-Martinez 2016, n = 5). They are shared
  among the fascicles **in proportion to the area** (assumption: equal density; real density varies) and a simulated line stands for
  `axons of the fascicle / lines of the fascicle` axons. The panel shows `recruited axons ~ fraction of lines x axons of the fascicle`.
* **Recruitment** is computed: every fibre is integrated with the equations above; no random number is used anywhere.

## 7. What is literature, what is assumed

| Part | Status |
|---|---|
| Laplace/FEM, activating function, MRG equations and parameters | literature; MRG validated against NEURON here |
| Thresholds, blocks, returns of this report | computed with the model above (not measured on a patient) |
| One fibre diameter (10 um), straight fibres, ideal current sources | assumption |
| Slow processes: values (g_h, pump, tau_K, Kv7); perinodal width theta | assumed; theta calibrated on train following (300 Hz followed 1:1) |
| Geometry of patient UA01 | generated from statistics, not from a scan |
| Conductivities, sleeve, PDMS, gaps | partly assumed (`config/pw6_3d_params.m` marks each) |
| Axons per fascicle (area-proportional) | assumption on literature totals |
| Return rule, pulse timing, block/pass classification rules | design choices |
| Model about 3.5x optimistic against human TIME data (Petrini) | known limit |
