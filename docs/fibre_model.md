# From contact current to action potential: the equations of the model

This page explains, with the equations, what the viewer computes when you press Stimulate, which part comes from the literature,
which part was measured here, and which part is an assumption. Code: `src/` (MATLAB, FEM), `viewer/mrg_fibre.js` (fibre), `viewer/index.html`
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

Along the axis of each fibre the field is sampled every 50 um: `Ve(z, t) = phi(x_fibre, y_fibre, z, t)`. To first order the fibre is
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

Resting potential -80 mV. Paranodes and internodes are passive. This is a Hodgkin-Huxley-type conductance model with cable structure
(NOT an integrate-and-fire model, which has no channels and therefore no anode-break and no anodal block).

**Integration** (`viewer/mrg_fibre.js`): backward Euler, dt = 5 us (the default fixed step of NEURON); the block-tridiagonal system of the two
voltages is solved at every step; the gates are advanced exactly over the step (`x <- x_inf + (x - x_inf) exp(-dt/tau)`); rates are tabulated every
0.05 mV between -140 and +100 mV. **AP** = upward crossing of 0 mV at a node. It is a line-by-line port of the Python/NEURON implementation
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
  blocks 131 of 131 fibres towards one side (`scripts/anode_whole_nerve.js`).
* **Return of an anode**: current must close. It is a DC cathode: placed between the stimulus and the anode it depolarises the stimulus site, so the
  viewer puts it *behind* the anode (rule in `docs/block.md` 6d).
* **Anode break**: when a strong DC anode is switched off the hyperpolarised nodes rebound and fire. The viewer counts the fibres that the anodes fire on
  their own (message in the panel) and does not hide them silently.

## 5. Power and safety

Charge per pulse `Q = I * width`; density `Q / area_contact`. The viewer compares them with the platinum charge-injection capacity (20 / 100 / 300 uC/cm2)
and with the Shannon limit (`k = 1.5`); a DC block is flagged because platinum cannot deliver DC without irreversible reactions.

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
| Geometry of patient UA01 | generated from statistics, not from a scan |
| Conductivities, sleeve, PDMS, gaps | partly assumed (`config/pw6_3d_params.m` marks each) |
| Axons per fascicle (area-proportional) | assumption on literature totals |
| Return rule, pulse timing, block/pass classification rules | design choices |
| Model about 3.5x optimistic against human TIME data (Petrini) | known limit |
