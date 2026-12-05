# One cathode, one anode: the anode/cathode current ratio

## Question

With a single cathode and a single anode on the device, an action potential can appear beyond the anode once the anodic
current exceeds the cathodic one by a factor of roughly 1.5–2 (observation of the lab). We asked, in this model:

1. where and when that action potential starts;
2. what sets the ratio at which it appears, and whether the ratio is a constant;
3. whether, below that ratio, the anode blocks the action potential of the cathode.

All results below are model-derived (FEM field + MRG fibre). None is a measurement.

## Methods

- **Field.** FEM solution of the median nerve UA01 (10 fascicles, 70 mm, insulating cuff 30 mm long centred at z = 0, grounded
  outer boundary, end planes insulated), 1 µA per contact, superposed linearly. With unequal currents the net current
  I_net = I_anode − I_cathode returns through the grounded boundary, i.e. it has to leave the cuff through its two openings
  (z = ±15 mm).
- **Fibres.** MRG double-cable model, 10 µm, 59 nodes (`viewer/mrg_fibre.js`, the engine of the viewer, validated against NEURON in
  `scripts/validate_mrg_js.py`); every third fibre of the 392 of the nerve (131 fibres); an AP is an upward crossing of −20 mV at a node rising at ≥ 100 mV/ms
  (as in the viewer).
- **Pairs.** Cathode at station −1 (z = −4.3 mm); anode on the same lead at −6.3, −8.3, −10.3 mm (2, 4, 6 mm, brain side) or at
  +4.3 mm (8.6 mm, across the centre). Two contact types: shank (intraneural) and cuff pad (nerve surface).
- **Cathode current Ic.** The currents at which the cathode alone recruits 10, 25, 50 and 75 % of the fibres
  (shank: 71, 81, 90, 102 µA; cuff pad: 34, 64, 97, 121 µA).
- **Ratio.** r = I_anode / Ic = 0, 0.25 … 6 (14 values).
- **Timing.** Cathode: one 0.1 ms pulse in every case. Anode:
  **P** 0.1 ms pulse, simultaneous with the cathode;
  **W** 0.5 ms pulse starting with the cathode;
  **D** DC plateau (2 ms ramps), cathode 4 ms into the plateau (the viewer's anodal-block protocol).
- **Origin of each AP.** For every fibre the spikes are traced back node by node: a spike continues the AP of a neighbouring node
  that crossed within 0.2 ms before it, otherwise it starts a new AP at that node. The AP that reaches the end of the nerve on
  the anode's side (z = ±29 mm) is labelled by where it started: *cathode* (pass), *anode* (during the pulse: virtual cathode on
  the anode's flank; after it: anode break), *cuff opening* (12 ≤ |z| ≤ 19.5 mm), *ongoing* (started before the cathodic pulse:
  the DC anode fires the fibre by itself), *block* (the cathode fires the fibre and nothing arrives), *none* (the cathode no
  longer fires the fibre). Target fibres: those whose AP reaches that end with the cathode alone.
- **Thresholds.** Per fibre, by bisection (12 steps): cathode alone (0.1 ms) and anode alone (0.1 and 0.5 ms).
- **Code.** `scripts/anode_ratio_scan.js` (scan, about 25 min on 7 cores), `scripts/anode_ratio_controls.js` (controls),
  `scripts/anode_ratio_profiles.js` (fields along the fibres), `scripts/plot_anode_ratio.py` (figures and tables).
  Output in `results/anode_ratio/`.

## Results

### 1. The AP beyond the anode starts at the cuff openings, not at the anode

Across all pairs, cathode currents and timings, the AP that reaches the anode-side end without coming from the cathode starts
at one of the two cuff openings (z ≈ ±15–17 mm). An AP starting near the anode itself (virtual cathode on its flank, or anode
break at the end of the pulse) is rare: at most 3 % of the target fibres in any configuration, anode break never
(`ratio_origin.png`, `ratio_outcomes_*.png`).

The field explains why (`ratio_field.png`). The anodic current spreads inside the insulating cuff, raises the potential of the
whole intra-cuff segment and, to reach the return, has to leave through the two openings. There the extracellular potential
falls steeply, and the second difference of V_e along the fibre is positive: a virtual cathode at each opening, on every fibre
of the nerve. Its strength depends little on the position of the fibre in the cross-section, which is why the threshold of an
anode alone is almost the same for all fibres (0.1 ms: median 139 µA for a shank anode, 10–90 % 115–169 µA; 148 µA,
91–201 µA, for a cuff pad), while the cathodic thresholds of the same fibres span a factor of ten.

### 2. What matters is the net current, not the ratio

Controls (`controls.csv`, cathode AS20, anode AS14, 0.1 ms pulses):

| cathode | anode | ratio | net current | fibres fired | first AP at an opening |
|---|---|---|---|---|---|
| −90 µA | +180 µA | 2 | +90 µA | 16 | 7 |
| −90 µA | +270 µA | 3 | +180 µA | 112 | 104 |
| −180 µA | +180 µA | 1 | 0 | 34 | 0 |
| −270 µA | +270 µA | 1 | 0 | 96 | 0 |
| −540 µA | +540 µA | 1 | 0 | 131 | 0 |

With equal currents no fibre starts at an opening, even with a 540 µA anode. With unequal currents the openings fire as soon
as the net current reaches their threshold. Returning the excess current (r − 1)·Ic through a third contact inside the cuff
(AS26, on the other side of the cathode) removes the openings' APs completely at every ratio tested (1.5–4, both 0.1 and 0.5
ms).

The same holds for an imbalance in time: a 0.5 ms anode of the same amplitude as a 0.1 ms cathode (ratio 1) makes the openings
fire in 122 of 131 fibres, because for 0.4 ms the whole anodic current is net current.

### 3. The ratio at which it appears: r* ≈ 1 + I_opening / Ic

If the openings fire when the net current reaches their threshold, and that threshold is the threshold of the anode alone, the
ratio at which the AP appears is

    r* ≈ 1 + I_opening / Ic

(both pulses equal in width). Per fibre, the first ratio at which the AP reaching the anode-side end comes from an opening
agrees with this prediction: median error +0.09, 10–90 % from −0.3 to +0.5, on a ratio grid with steps of 0.25–0.5
(`ratio_mechanism.png`, left; 868 shank and 854 cuff fibre-configurations).

Consequences:

- **The ratio is not a constant.** It falls with the cathodic current (`ratio_mechanism.png`, right). With I_opening ≈ 140 µA
  (0.1 ms), r* ≈ 2.6 at Ic = 90 µA, 2.0 at 140 µA, 1.5 at 280 µA, and tends to 1 for large Ic. The value of 1.5–2 observed in
  the lab corresponds, in this model, to Ic between I_opening and 2·I_opening (140–280 µA at 0.1 ms), i.e. 1.5–3 times the
  median cathodic threshold of the shank. Different setups will report different ratios unless the absolute current and the
  pulse widths are stated.
- **It depends on the anodic pulse width**, through I_opening: 50–55 µA at 0.5 ms against 140–150 µA at 0.1 ms. With a 0.5 ms
  anode after a 0.1 ms cathode, the openings fire from r ≈ 0.75–1 (shank) and 0.75–2 (cuff pad).
- **It depends little on the anode–cathode distance** (2–8.6 mm): at 50 % recruitment with 0.1 ms pulses, half of the target
  fibres are re-excited from r = 2.5 for every shank anode and from r = 2–3 for the cuff pads.
- **It depends on where the return is.** The effect requires the excess current to leave the cuff; with the return inside the
  cuff it disappears. It also depends on the cuff (length, insulation, how tightly it closes on the nerve), which shapes the
  current density at the openings. These were not varied here.

### 4. Below r*, the anode does not block: it raises the threshold of the cathode

With pulses (P, W) not a single target fibre was blocked (cathode fired, nothing arriving) at any ratio. Two effects take the
place of the block:

- **Higher threshold.** An anode close to the cathode cancels part of the cathodic field. With 0.1 ms pulses at r = 0.5–1, the
  cathode no longer fires 85–88 % of its target fibres with the anode 2 mm away (shank), 52–72 % at 4 mm, 28–37 % at 6 mm, 21–28 %
  at 8.6 mm. Recruitment drops; propagation is not blocked.
- **Timing.** A 0.1 ms anode is off before the AP of the cathode reaches it. A 0.5 ms anode is still on, but by then its net
  current fires the openings (point 3), and the AP from the opening reaches the far end anyway. In the controls with the excess
  current returned inside the cuff (net 0), the APs still reached the brain end in 61/66 to 131/131 fibres: no block with pulses
  up to 0.5 ms in this geometry.

### 5. DC anode (the viewer's protocol)

With a DC plateau the anode fires the fibres by itself and repetitively, from the openings: during the plateau its whole
current is net current, and about 45 µA (r = 0.5 at Ic ≈ 90 µA) is enough. In the example examined (fibre 0, anode AS26 at 90 µA) the fibre fires at 1.5, 3.6, 5.8 and 8.1 ms, about 450 Hz.
The stimulus then meets fibres that are already firing or refractory. Block of the stimulus' AP appears in a few configurations
(up to 47 % of the target fibres, with a cuff anode 6 mm away; below 10 % in most), never cleanly and not monotonically with the
ratio. At high ratios the cathode no longer fires most fibres. (With the earlier 0 mV detection level the block looked larger, up to
58 % and 81 % in one case: the DC holds the whole fibre partly depolarised, and the APs that the DC fires reached the ends with a
peak below 0 mV, so they were missed and the fibre counted as blocked.)

## Interpretation and suggestions

1. In this model, the "AP after the anode" is a **net-current effect at the cuff openings**. It appears when
   (I_anode − I_cathode) reaches the excitation threshold of the openings, so the critical ratio is r* ≈ 1 + I_opening / Ic and
   decreases with the absolute current. A single critical ratio exists only for a fixed cathodic current and pulse width.
2. **Physiological or artefactual?** Nothing in the mechanism is specific to the model: any insulating cuff whose return
   electrode is outside it forces the net current out through the openings. Whether a given experiment shows it depends on
   where its return is and on the imbalance of the waveform. The local flank of the anode (the classical virtual cathode) is,
   in this geometry, much weaker than the openings. The same mechanism had already appeared in an independent run: in the
   NEURON study of the optimised anodal designs on the earlier 50 mm device (`docs/block.md`, fifth round, part B), every design
   had a net anodic current and fired the target fascicle at the sleeve ends, not near the anodes.
   The fibre model itself behaves as expected in the textbook DC-block test of Bhadra & Kilgore (2004), run both in NEURON
   (`notebooks/block_model_check.ipynb`) and on the fibre used here (`scripts/test_block_textbook.js`, same values within one
   step of the current grid): the effect is not a defect of the fibre model.
3. **Testable predictions.** (a) The critical ratio should fall with the cathodic amplitude as 1 + I_opening / Ic.
   (b) It should be about the same for anodes at different distances from the cathode. (c) Returning the excess current
   through a contact inside the cuff (or using r = 1 with charge-balanced, equal-width phases) should remove the effect.
   (d) The latency at the far end should match an AP starting at the cuff opening on that side, not at the anode.
4. **For anodal block,** a single anode with pulses does not block in this model; it lowers recruitment. A local return (net
   current 0) removes the openings' excitation but adds a cathode that fires fibres by itself. A block without onset firing
   needs a different design (for example tripolar arrangements with a controlled return, or kHz block), not a different ratio.
   The comparison of anode geometries (one anode against rings, with and without returns) is in `docs/pattern_study.md`: with a
   DC anode the best clean block in this model is about half of the fibres, with a single anode next to the stimulus.

## Limitations

- One nerve (UA01), one fibre diameter (10 µm), one sample of 131 fibres; the target groups are small at 10 % recruitment
  (15–16 fibres).
- Linear, quasi-static FEM; grounded outer boundary at a fixed distance. The opening threshold depends on that boundary, on
  the cuff geometry and on the tissue conductivities, which were not varied.
- MRG without slow processes (`opts.slow` off); anode break and accommodation over tens of ms are therefore underrepresented.
- Spike detection: −20 mV with a rise of at least 100 mV/ms (earlier runs at 0 mV are kept in `results/anode_ratio/old_0mV/`).
  Pulsed runs (P, W): the same onset ratios at both levels, and the controls are identical; in the DC runs (D) the 0 mV level missed the APs of the DC itself
  and overstated the block (point 5).
- Ratio grid of 0.25–0.5: the thresholds above are quoted to that resolution.

## Files

| file | content |
|---|---|
| `results/anode_ratio/thresholds.csv` | per-fibre thresholds: cathode 0.1 ms, anode alone 0.1 and 0.5 ms |
| `results/anode_ratio/ratio_scan.csv` | per fibre and configuration: outcome at each end, origin z and time of the arriving AP |
| `results/anode_ratio/ratio_summary.csv`, `ratio_onsets.csv` | fractions per configuration; first ratio with ≥ 10 % re-excited, ≥ 50 % blocked |
| `results/anode_ratio/controls.csv` | net-current and local-return controls |
| `results/anode_ratio/ratio_outcomes_shank.png`, `_cuff.png` | outcome vs ratio, per distance and timing |
| `results/anode_ratio/ratio_vs_current_*.png` | blocked and re-excited vs ratio for four cathodic currents |
| `results/anode_ratio/ratio_mechanism.png` | predicted vs observed critical ratio; r* vs Ic |
| `results/anode_ratio/ratio_field.png` | potential and activating function along two fibres |
| `results/anode_ratio/ratio_origin.png` | where and when the re-excited APs start |
| `scripts/anode_ratio_scan.js`, `anode_ratio_controls.js`, `anode_ratio_profiles.js`, `plot_anode_ratio.py` | the scripts that produce the files above |
