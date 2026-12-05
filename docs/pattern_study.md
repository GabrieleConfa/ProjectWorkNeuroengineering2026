# Which contact patterns work best

## Question

The lab drives one cathode and one anode, because a stimulator with many independent channels is harder to build and to
control. The device has 48 contacts (8 stations × 4 shank contacts + 2 cuff pads). Two questions:

1. To stimulate **one fascicle**, how much do patterns with two or three contacts gain over a single cathode, and how does the
   lab's cathode + anode pair compare?
2. To **block** the APs toward one end with DC anodes, is a ring of anodes at one station better than a single anode?

## Methods

Same model as the viewer: MRG 10 µm double-cable fibre (`viewer/mrg_fibre.js`, validated against NEURON) on the FEM potentials of
patient UA01, superposed for any pattern; every 3rd fibre line (131 of 392). Script `scripts/pattern_study.js`, figures and tables
`scripts/plot_pattern_study.py`, results in `results/patterns/`.

**Selective stimulation.** One 0.1 ms pulse; all contacts of a pattern share the waveform, with fixed current ratios; the main
cathode carries the amplitude A. A fibre is recruited when its AP reaches the muscle end (z = +29 mm). The threshold of every fibre
is the lowest amplitude that recruits it: a scan upward on a log grid from 2 to 300 µA (25 steps), refined by 6 bisection steps.
A plain bisection between a low and a high bound is not enough here: the fibres closest to the cathode are blocked at high current
(cathodic block, the AP does not leave the depolarised region), so they fail at the upper bound although they fire at 15–50 µA.
For target fascicle T, the selectivity index at amplitude A is

    SI(A) = f_T(A) − max_{k≠T} f_k(A)

with f_k the fraction of the simulated fibres of fascicle k that are recruited, taken at the A that maximises it with every contact
within 80 µA (8 nC per phase on a 0.2 × 0.2 mm contact, 20 µC/cm², the conservative limit for platinum). Patterns:

| type | contacts (weights) |
|---|---|
| single | one cathode (all 48 tried) |
| steer | main cathode −1, one other contact of the same station +0.5 |
| pair | main cathode −1, a second cathode of the same station −1 |
| bipolar (lab) | main cathode −1, anode on the same lead at the next station away from the centre +1 (net current 0) |
| guard (tripolar) | main cathode −1, anodes on the same lead one station on each side, +0.5 each |

The multi-contact patterns were built around the two best single cathodes of each fascicle (209 patterns in all).

**Block.** The viewer's DC protocol: anodes switched on with a 2 ms ramp, the stimulus 4 ms into the plateau, 2 ms ramp down after
the APs have left. Stimulus: the 6 contacts of station −4.3 mm at −60 µA, 0.1 ms; it sends an AP to the brain end in all 131 fibres.
Anodes between the stimulus and the brain end, at −6.3 or −8.3 mm, total current 40–640 µA shared equally:

- single: one shank anode on the lead of the stimulus (AS14 or AS8);
- ring6: the 6 contacts of the station; ring4: its 4 shanks; pads: its 2 cuff pads;

each with the returns split over the two stations behind the anodes (net 0, the viewer's default) or monopolar (grounded boundary).
A target is *blocked* if nothing reaches the brain end, and *cleanly blocked* if, in addition, the anodes alone do not fire that
fibre from 1 ms before to 1.5 ms after the stimulus (otherwise the stimulus AP may simply have met a fibre that the anodes had
just fired). The run of the anodes alone also gives how many fibres they fire at the switch-on, on the plateau and at the switch-off.

## Results: selective stimulation

`results/patterns/stim_best.png`, `stim_best.csv`. SI of the best pattern of each type, within the charge limit:

| fascicle (fibres) | single | steer | pair | bipolar (lab) | guard | simplest pattern with the best SI |
|---|---|---|---|---|---|---|
| F1 (38) | 1.00 | 1.00 | 1.00 | 0.68 | n.b. | AS22 −49 µA (or AS21 + AS22, −26 µA each) |
| F2 (19) | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | AS37 −28 µA |
| F3 (12) | 1.00 | 1.00 | 1.00 | 1.00 | n.b. | AS19 −21 µA |
| F4 (18) | 0.17 | **0.34** | – | 0.06 | n.b. | AS29 −49 µA, AS27 +24 µA |
| F5 (17) | 0.52 | **0.61** | 0.50 | 0.36 | 0.42 | AS11 −40 µA, AS8 +20 µA |
| F6 (8) | 0.84 | 0.84 | 0.60 | 0.68 | 0.79 | AS7 −35 µA |
| F7 (4) | 1.00 | 1.00 | 1.00 | 1.00 | n.b. | AS20 −15 µA |
| F8 (5) | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | AS36 −14 µA |
| F9 (5) | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | AS16 −13 µA |
| F10 (5) | 1.00 | 1.00 | 1.00 | 0.26\* | n.b. | AS6 −14 µA |
| mean | 0.85 | 0.88 | 0.90 (9 fascicles) | 0.70 | 0.84 (5 fascicles) | 0.88 |

(–: no pattern of that type with SI > 0. n.b.: not built, see the guard point below. \*: the best cathodes of F10 are at the end
stations (±10.3 mm), with no station further out for the anode of the lab pair; 0.26 is the best of the pairs built around other
cathodes. Where several single cathodes reach the best SI, the table gives the one with the lowest current.) The values are the same without the charge
limit (A ≤ 300 µA): the best selectivity is always reached at low current (13–49 µA on the main cathode), well inside the limit.

- **A single cathode on the right contact is fully selective for 7 of 10 fascicles** (SI = 1: F1, F2, F3, F7, F8, F9, F10, at
  13–49 µA), and reaches 0.84 for F6. The intraneural shanks put a contact inside or next to most fascicles; this is the main
  advantage of the device.
- **Steering with a weaker anode at the same station** is the only multi-contact option that improves on the single cathode: for
  F4 (0.17 → 0.34) and F5 (0.52 → 0.61), and it is never worse. Its net current is cathodic (−0.5 A), so it adds no anodic current
  leaving the cuff.
- **Two cathodes at the same station** give the same SI in 7 fascicles at a lower current per contact (11–29 µA instead of 14–49 µA,
  less charge per contact), but lose in F5 and F6, where the second cathode reaches a neighbour.
- **The lab's cathode + anode pair** (next station on the same lead, net 0) is never better than the single cathode: equal in the 5
  fascicles where the single cathode is already at 1.0, worse in the other 5 (F1 0.68, F4 0.06, F5 0.36, F6 0.68, F10 0.26\*). The
  anode 2 mm away on the same lead weakens the cathode's field along the fibre (its threshold rises, see
  `docs/anode_ratio_analysis.md`, point 4) without steering it across the nerve.
- **The tripolar guard** needs a station on each side of the cathode within the same half of the device; for the 5 fascicles whose
  two best cathodes are at the central stations (±4.3 mm: F1, F3, F4, F7) or at the end stations (±10.3 mm: F10) it cannot be built. Where it can, it is equal (F2, F8, F9) or worse (F5, F6),
  because its two anodes raise the threshold of the target as well.
- **F4 and F5 stay poorly selective** with every pattern tried (SI 0.34 and 0.61): no contact is close to them without being closer
  to F9 or F3. They need either a different lead path or patterns with more contacts than tested here.

## Results: DC block toward the brain

`results/patterns/block.png`, `block_summary.csv`.

| anodes | return | best clean block (current) | fibres fired by the anodes alone |
|---|---|---|---|
| 1 shank, −6.3 mm (AS14) | split | **56 %** (160 µA) | all at the switch-on; 47 on the plateau, 39 at the switch-off |
| ring of 4 shanks, −6.3 mm | split | 27 % (160 µA) | all; 33 / 14 |
| 1 shank, −8.3 mm (AS8) | split | 24 % (320 µA) | all; 53 / 22 |
| 2 cuff pads, −8.3 mm | split | 22 % (320 µA) | all; 64 / 12 |
| ring of 6, −6.3 or −8.3 mm | split | ≤ 7 % | all |
| any, monopolar | grounded | **0 %** | all, also on the plateau (cuff openings) |

- **No configuration blocks cleanly.** Every one fires all 131 fibres when it switches on (2 ms ramp: MRG has no slow sodium
  inactivation, so a ramp does not avoid the onset response; Miles et al. 2007, and the textbook check
  `scripts/test_block_textbook.js`), and most fire some fibres again on the plateau and at the switch-off.
- **A ring is worse than a single anode** (7 % against 56 % at 160 µA). The difference is not in the anode: in both cases the AP
  crosses the anode and stops further on, under the returns (next section). With the ring, 106 of the 114 fibres that are not fired by
  the DC get a new AP beyond the returns, against 10 of 84 with the single anode. The window is narrow (4 % at 80 µA, 0 % at
  320 µA, where the DC fires every fibre on the plateau).
- **Monopolar anodes never block cleanly**: their net current leaves the cuff through its openings and fires every fibre there
  during the plateau (same mechanism as in `docs/anode_ratio_analysis.md`), about every 2 ms. These APs reach both ends, with a
  peak near 0 mV because the DC holds the whole fibre partly depolarised; from 160 µA nearly no target counts as blocked: what
  reaches the brain end is the DC's own firing. (With the earlier 0 mV detection level these APs were partly missed, and up to
  100 % of the targets looked blocked.)
- With the split returns the block is one-sided as intended: 122–131 of the 131 targets still reach the muscle end (131 for the best
  setting). With monopolar anodes 117–131 targets have an AP at the muscle end, but from 80 µA that is the firing of the DC itself,
  so it says nothing about the stimulus AP.

## Where the AP stops: under the returns, not under the anode

`scripts/anode_block_mechanism.js`, `scripts/plot_anode_block.py`, results in `results/anode_block/` (`fates.png`, `profile.png`).
For every fibre that the stimulus alone sends to the brain end, the run with the DC on gives the first node toward the brain that
stays silent, and the membrane voltage of that node just before the stimulus. AS14 at −6.3 mm, the stimulus at −4.3 mm. APs detected
at −20 mV (rise ≥ 100 mV/ms; with 0 mV, 6 of the passing APs at 40 µA, 13 with the ring, were missed in the dip and counted as restarts):

| return of the anodic current | 40 µA | 80 µA | 160 µA | 320–640 µA |
|---|---|---|---|---|
| split, AS8 + AS2 (−8.3, −10.3 mm) | 82 pass, 6 restart, 43 fired by the DC | 33 restart, 5 stop, 93 fired | **70 stop at depolarised nodes, 4 at hyperpolarised nodes**, 10 restart, 47 fired | all fired |
| ring of 6, split | 110 pass, 21 fired | 20 restart, 111 fired | 106 restart, 3 + 5 stop, 17 fired | all fired |
| AS44, muscle end (+10.3 mm) | 16 pass, 115 fired | all fired | all fired | all fired |
| monopolar (ground) | 42 pass, 89 fired | all fired | all fired | all fired |

*Depolarised*: V_m > −70 mV just before the stimulus; *hyperpolarised*: V_m < −85 mV; *fired*: the DC alone fires the fibre between 1 ms
before and 1.5 ms after the stimulus.

**Two currents that do not mix.** The stimulator's current flows in the extracellular fluid, out of the anode and back into the
returns, steadily during the DC plateau. The AP's own current is made by the Na⁺ channels of each node and flows inside the axon
to the next node. The anode does not remove the AP's current: it shifts the resting voltage of the nodes near it, and the AP passes
a node if that node can still be brought to threshold. In the model (node n, MRG double cable):

    C dV_m,n/dt = −I_ion,n + G_a (V_m,n−1 − 2 V_m,n + V_m,n+1) + G_a (V_e,n−1 − 2 V_e,n + V_e,n+1)

The last term is the activating function: the stimulator's current through the membrane of node n. Where it is negative (under the
anode) current enters the axon and V_m falls; that current cannot stay inside the axon and leaves through other nodes, where
V_m rises (the sum identity below). The returns collect the anode's current, so for the DC they are cathodes.

**Why only 1–2 nodes are hyperpolarised.** For a point contact at distance h from the fibre, V_e ∝ 1/√(h² + z²) and
d²V_e/dz² ∝ (2z² − h²)/(h² + z²)^{5/2}: negative only for |z| < h/√2. With h = 0.3–1 mm this is ±0.2–0.7 mm, less than one
internode (1.15 mm). With the DC on, the steady V_m is this drive spread along the cable over a few mm (the length constant of
the fibre). Mean V_m of the 131 fibres just before the stimulus, AS14 at 160 µA, returns AS8 + AS2:

| z [mm] | −2.2 | −3.4 | −4.6 (stimulus) | −5.7 (anode) | −8.0 | −9.2 | −10.3 (return) | −12.6 | −14.9 | −18.4 |
|---|---|---|---|---|---|---|---|---|---|---|
| V_m [mV] | −85 | −88 | −94 | **−99** | −64 | −50 | **−45** | −59 | −70 | −73 |

The hyperpolarisation reaches the stimulus 2 mm away (−94 mV): with a weaker stimulus it can prevent the excitation itself
(*silent*, see the fixed-cathode study below).

- **The anode stops the AP only in the fibres right next to it.** AS14 hyperpolarises most fibres by 20 mV, at 1–2 nodes (mean
  −100 mV; −110 mV with the ring). At −100 mV the fast Na⁺ inactivation gate is open (h∞ = 0.96, against 0.62 at rest), so those
  nodes have more Na⁺ current available, and the axial current of the incoming AP, several times the threshold, still brings them
  to threshold: the AP crosses. Only 4 of 131 fibres stop there. A fibre beside the anode is held much lower over more nodes and does
  stop: F7 next to AS32 in the viewer's preset *Anode → muscle* (+80 µA) sits at −110, −171 and −150 mV at three nodes, and the AP
  peaks at −66 mV at the first of them and goes no further. Hyperpolarisation block needs depth and length; distance from the
  anode decides both.
- **The returns stop it.** A return is a DC cathode. Under AS2 and AS8 the membrane sits at about −45 mV, where h∞ = 0.01–0.06: 94–99 %
  of the fast Na⁺ channels are inactivated and the node cannot make an AP (depolarisation block). The AP dies at the first node of
  this zone (median −56 mV).
- **A new AP can start beyond.** At the far edge of the depolarised zone, toward the cuff opening (z ≈ −14 to −15 mm), the membrane
  is at about −70 mV: h∞ ≈ 0.3, partly excitable and close to threshold. The charge of the dying AP spreads passively through the
  inactivated zone and, after about 0.6 ms, brings that node to threshold: a new AP leaves toward the brain (*pass (late)* in the
  viewer). This is the rise after the dip in the viewer's chart. It is a new AP, not the old one going on: in fibre 0 the peak falls
  node after node, +13 mV at −8.0 mm, −10 mV at −9.2, −26 mV at −10.3 (passive, decaying spread, no regeneration), and the new AP
  starts at −14.9 mm 0.66 ms after the stimulus (the old one was at −9.2 mm at 0.10 ms). From there it runs both ways: toward the
  brain and back toward the anode (−13.8 mm at 0.67 ms), which a continuing AP could not do. It is caused by the old one, but made
  by other channels, at another place, later.
- **Moving the return away does not help.** A hyperpolarisation always comes with an equal depolarisation elsewhere: along a fibre the
  second differences of the potential sum to the difference of its slopes at the two ends, Σₙ (Vₑ,ₙ₋₁ − 2Vₑ,ₙ + Vₑ,ₙ₊₁) =
  (Vₑ,N − Vₑ,N−1) − (Vₑ,1 − Vₑ,0), and these slopes are about zero (insulated end planes, 29 mm from the device). With
  the return at the muscle end the depolarisation spreads over the whole stretch between stimulus and AS44 (V_m ≈ −55 mV), and with a
  monopolar anode it sits at the cuff openings; in both cases the DC fires every fibre from 80 µA.
- **How much of this is the model.** The activating function, the inactivation of Na⁺ under a DC cathode and the excitation at the
  edge of a blocked zone are standard cable and membrane physics. MRG has a persistent Na⁺ current and no slow Na⁺ inactivation and
  no accommodation over seconds: in a real axon a sustained depolarisation inactivates more Na⁺ (stronger block under the returns)
  and the repeated firing of the DC on the plateau would decline. The numbers of fibres that stop, restart or are fired by the DC
  are model results; the location of the block (under the returns) is robust.

## One fixed cathode against 1 to 6 anodes

`scripts/anode_count_study.js`, `scripts/plot_anode_count.py`, results in `results/anode_count/` (`outcomes.csv` per fascicle,
`outcomes.png`). The stimulus is always the same: cathode AS20 (−4.3 mm), 0.1 ms, at −70 µA (14 of the 131 simulated fibres reach
the brain end: the stimulus is at the bottom of its recruitment curve) or −120 µA (126 of 131). DC anodes on one station toward the
brain, 2 mm (−6.3 mm) or 4 mm (−8.3 mm) from the cathode: 1 contact (the one on the cathode's lead), 2, 3, the 4 shanks of that
lead, or the whole station (4 shanks + 2 cuff pads), 20–640 µA in total shared equally, split returns as in the viewer. Each target
fibre is classed as *pass* (arrives on time), *late* (stops, a new AP starts further on), *block* (the stimulus fired it, nothing
arrives), *silent* (the stimulus no longer fires it at all) or *fired by the DC* (the DC alone fires it around the stimulus: no
conclusion).

Cathode −120 µA, number of the 126 targets (range over the 5 anode sets):

| total anodic current | anodes 2 mm away | anodes 4 mm away |
|---|---|---|
| 20 µA | pass 74–95, silent 23–47 | pass 101–103, silent 16–23 |
| 40 µA | pass 21–48, silent 35–52, fired by the DC 21–55 | pass 77–86, silent 29–44 |
| 80 µA | pass ≤ 4, fired by the DC 74–106 | pass 25–37, late 13–25, fired by the DC 29–61 |
| 120–160 µA | late 3–31, **block ≤ 10**, silent 53–78 | pass ≤ 5, late 10–23, **block ≤ 4**, silent 28–65 |
| 240–320 µA | fired by the DC 81–126 | late 1–59, **block ≤ 9**, silent 53–75 |
| 640 µA | all fired by the DC | all fired by the DC |

- **The first thing a DC anode does to this cathode is to silence it, not to block it.** A 20 µA anode 4 mm away (AS8, return
  AS2) raises the threshold of the cathode by about 15 % (fibre 33: 107 → 124 µA; fibre 0: 77 → 88 µA; `scripts/test_patterns.js`):
  its hyperpolarisation spreads along the fibre to the cathode. The fibres whose threshold was between about 100 and 120 µA are no
  longer fired: they are lost toward both ends. With the stimulus at −70 µA, at the bottom of its recruitment curve, 10 of the 14
  targets are silent at 20 µA already, and that column of the figure moves in steps of single fibres.
- **A true block is rare:** at most 10 of the 126 targets (8 %) with the −120 µA cathode, and 4 of 14 with −70 µA, for any number
  of anodes, current and distance. Between
  "silent" and "fired by the DC" no current leaves a window where the AP is launched and then stopped in most fibres.
- **More anodes do not block more; they make more late APs.** With the anodes 4 mm away at 240–320 µA, *late* mostly grows with
  the number of contacts (1 anode 12, 2 anodes 26–33, 3 anodes 1–19, 4 shanks 40–41, whole station 51–59 of 126): the AP is stopped and a new one
  starts beyond. Here the AP stops at nodes hyperpolarised by the anodes (up to 61 fibres), not under the returns as with the ring
  stimulus of the previous section: AS20 fires the fibres close to its own lead, which pass right beside the anodes of that lead
  (the anode stops only the fibres next to it).
- **The block is not one-sided:** from 80 µA, only 0–60 of the 126 targets still reach the muscle end (silent and refractory fibres
  are lost both ways).
- The DC fires many fibres by itself already at 40–80 µA near the cathode (2 mm), less at 120–160 µA, and every fibre from
  320 µA; with the anodes 4 mm away it starts at 80 µA.

## Suggestions for the lab

1. For selective stimulation, a single cathode on the right shank contact is fully selective for 7 of 10 fascicles; if a second
   channel is available, a **weaker anode at the same station** (about half the cathodic current) is the only addition that helps
   (F4, F5); an anode on the neighbouring station of the same lead, as used now, never helps and loses selectivity in half of the
   fascicles.
2. Keep the anode current equal to the cathodic one (or return any excess inside the cuff): any net current leaves through the cuff
   openings and excites the whole nerve there.
3. For blocking, a ring of anodes is not worth the extra channels in this geometry. What blocks in these runs is the depolarisation
   under the return contacts, not the hyperpolarisation under the anode, and the same DC fires part of the fibres; a DC anode does
   not give a clean block with pulsed stimulation in this model. A kHz block (available in the viewer) or a different electrode
   concept is needed.

## Limitations

- One nerve (UA01, synthetic fascicle layout), one fibre diameter (10 µm), every 3rd fibre line: the small fascicles have 4–5
  simulated fibres, so their SI moves in steps of 0.2–0.25.
- Recruitment is counted at the muscle end only; equal pulse widths for all contacts of a pattern; the weights of the multi-contact
  patterns were not optimised beyond the values listed.
- A fibre counts as recruited at every amplitude above its threshold. The fibres closest to a cathode stop reaching the muscle at
  high current (cathodic block); this is ignored. It matters only several times above threshold, not at the best amplitudes found,
  which sit at the thresholds of the targets (checked by direct runs for F1, F7, F8, F10: only the target fascicle reaches the muscle).
- Block: one stimulus, one timing protocol (2 ms ramps), DC only.
- An AP is detected when a node crosses −20 mV upward at 100 mV/ms or faster (as in the viewer). Where a DC holds the nodes partly
  inactivated (near −70 mV) an AP can travel with a peak of −8 to −5 mV; at the earlier 0 mV level it was missed there. The
  stimulation thresholds (arrival at the muscle end) do not depend on the level (`scripts/test_patterns.js` gives the same counts at
  both); the place where an AP "stops" is the last node where it was detected.
- In the steer, bipolar and guard patterns the anodes carry the same 0.1 ms pulse as the cathode. In the viewer an anode typed in the
  pattern table is a DC block channel, so these pattern types are computed here but cannot yet be played in the viewer; the single,
  pair and block patterns can.

## Files

| file | content |
|---|---|
| `results/patterns/stim_thresholds.csv` | threshold of every simulated fibre for every pattern |
| `results/patterns/stim_selectivity.csv` | best SI per pattern and target, with and without the charge limit |
| `results/patterns/stim_best.csv`, `stim_best.png` | best pattern of each type per fascicle |
| `results/patterns/block.csv`, `block_summary.csv`, `block.png` | block outcomes per configuration and current |
| `scripts/pattern_study.js`, `scripts/plot_pattern_study.py` | the scripts |
| `results/anode_block/fates.csv`, `profile.csv`, `fates.png`, `profile.png` | where the AP stops with a DC anode; membrane voltage along the nerve |
| `scripts/anode_block_mechanism.js`, `scripts/plot_anode_block.py` | the scripts |
| `results/anode_count/outcomes.csv`, `outcomes.png` | fixed cathode AS20 against 1–6 DC anodes: outcome per fascicle, current and distance |
| `scripts/anode_count_study.js`, `scripts/plot_anode_count.py` | the scripts (160 configurations, about 10–20 min on 7 cores) |
| `scripts/test_patterns.js` | direct runs that check the main claims (10 checks, about 1 min) |
