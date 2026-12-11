# Statistical study of the median-nerve stimulation model

*Generated 2026-11-28 for the 50 mm device; updated 2026-12-11 with the re-run on the 30 mm device
(`results/stats/report/`). Every number below comes from the spreadsheets listed in each section; the scripts
that produce them are in `scripts/stats/`.*

**Which device this report describes.** Parts 1, 3 and 4 and the error budget were re-run on 2026-12-03 on the
current device: a **30 mm** PDMS sleeve (it was 50 mm, D-02) with a new shank layout. Their text, tables and
figures are those of the 30 mm run. Part 2 (generated patients) was not re-run and still describes the 50 mm
device. The two runs differ in more than the sleeve length (shank layout and fascicle layout too, see
[section 7](#7-the-30-mm-run-compared-with-the-50-mm-run)), so fascicle labels F1–F10 do not refer to the same
fascicles in the two runs. Side by side: `results/stats/compare_30_vs_50mm.xlsx`.

## Summary

- **Impedance.** The access resistance of a contact depends mostly on the tissue it sits in. It is
  10.2 ± 1.7 kΩ for a shank pad inside a fascicle, 15.6 ± 2.1 kΩ for a shank pad in the epineurium and
  29.2 ± 2.5 kΩ for a cuff pad (Kruskal-Wallis p = 1·10⁻⁹). The cuff pads stay well apart. The two shank
  classes now overlap slightly: the best threshold (12.1–13.3 kΩ) classifies 30 of the 32 shank pads of UA01
  correctly (94 %), and the 14.5 kΩ threshold found on the 50 mm runs only 81 %.
- **Activation (NEURON, 10 µm MRG fibres, 50 µs).** 18 816 fibre-contact thresholds were computed. Each
  contact recruits 10 % of its own target fascicle with 0.46–2.8 nC (median 1.6 nC). This is about 3.3×
  below the human benchmark: 5.39 ± 0.98 nC measured with TIMEs in a trans-radial amputee (Petrini 2019, as
  quoted by Zelechowski 2020). Zelechowski's own model gave 6.4–6.9 nC. Our model is optimistic, for reasons
  discussed in [Limitations](#8-limitations); errors in [section 6](#6-errors-and-uncertainty).
- **Coverage.** 7 of the 10 fascicles of UA01 can be recruited completely (100 %) by a single contact while
  every other fascicle stays below 10 %. **F4, F5 and F6 cannot** (at most 25 %, 32 % and 25 %). No shank pad
  lies inside them: the pads inside a fascicle are all in F1, F2, F3, F7 and F9.
- **Safety.** Even 90 % recruitment of the target needs at most 6.1 nC, below the most conservative
  platinum charge limit (20 µC/cm² → 8 nC on a 0.2 × 0.2 mm pad) and far below the Shannon limit
  (150 nC). The perineurium field stays below 1000 V/cm at threshold for every contact; for 90 %
  recruitment it is exceeded by four contacts (shank AS7 and AS43 on F2, cuff AS12 and AS42 on F1).
- **Activating function vs NEURON.** The cheap activating-function ranking picks the same target fascicle
  as NEURON for 44 of 48 contacts (the four misses are weak shank pads in the epineurium, W ≤ 1.2; median
  Spearman ρ = 0.99 across fascicles). Its absolute value is not a fixed threshold, however:
  threshold ∝ AF<sup>−0.58</sup> (R² = 0.98), not AF<sup>−1</sup>.
- **Patients and pierce probability (part 2, 50 mm device).** Ten generated patients, five pierce settings
  and three random insertions each. **A lead that can never pierce a fascicle cannot be placed at all**
  (0/30 scenarios), and with only the largest fascicles pierceable (r50 = 0.60 mm) one patient in ten still
  fails. More piercing means more pads inside fascicles (median 13 → 17 of 32) and more fascicles with a pad
  inside (3 → 5 of 10). The small fascicles stay out of reach in every setting. **The patient matters more
  than the insertion randomness**: at the production setting, 87 % of the variance in pads inside a fascicle
  comes from the anatomy.
- **Multi-contact patterns.** Every contact can be driven freely, bounded only by the safe charge per
  contact. Patterns designed with a linear program, refined with NEURON in the loop and re-checked with exact
  multi-contact FEM solves raise the margin of F2, F8 and F10 by 7–15 % and bring F4 from 25 % to 57 %
  selective recruitment within 8 nC (100 % within 40 nC). **They do not rescue F5 (8 %) or F6 (0 %)**, where
  the large patterns found are worse than the best single contact. Within the patterns tested, the limit is
  geometric rather than a question of the stimulation pattern.

## 1. What was done

| Part | Question | Model | Script(s) | Spreadsheet |
|---|---|---|---|---|
| 1 | What does the FEM say about every contact? | 3D FEM of UA01, all 48 contacts (production solution, 30 mm device) | `stats_part1_fem_extract.m`, `stats_part1_analyse.py` | `results/stats/part1/part1_model_values.xlsx` |
| 2 | How different are the generated patients, and what does the pierce probability change? | insertion Monte Carlo (geometry) + full 3D FEM of 5 extra configurations (50 mm device) | `stats_part2_insertion_mc.m`, `stats_part2_fem.m`, `stats_part2_analyse.py` | `results/stats/part2/part2_toy_experiments.xlsx` |
| 3 | Which fibres fire, at which current, and how selectively? | NEURON MRG fibres on the FEM potentials of UA01 | `stats_part3_activation_run.py`, `stats_part3_analyse.py` | `results/stats/part3/part3_activation.xlsx` |
| 4 | Can free multi-contact patterns, bounded only by the safe charge, select the fascicles that single contacts cannot? | LP on superposed potentials + NEURON in the loop + exact multi-contact FEM solves | `stats_part4_patterns_run.py`, `stats_part4_exact.m`, `stats_part4_analyse.py` | `results/stats/part4/part4_patterns.xlsx` |

Every workbook starts with a **README** sheet that defines every column and gives its unit.

**Common definitions**

- *Activating function (AF):* the cathodic second difference of the potential along a fibre line, taken over
  one internode (1.15 mm, 10 µm MRG fibre); the maximum along the line is kept. It is in V/m² per µA.
- *AF10:* the AF value reached by 10 % of the fibre lines of a fascicle (90th percentile). *Selectivity
  index* SI = AF10(target) / AF10(second fascicle).
- *th10 / th50 / th90:* the current at which 10 / 50 / 90 % of the fibres of a fascicle fire (NEURON).
  *Selective window* W = th10(second fascicle) / th10(target). *Maximum selective recruitment:* the
  fraction of the target fascicle recruited just below the current at which any other fascicle reaches 10 %.
- *Location class* of a contact: shank pad inside a fascicle, shank pad in the epineurium, or cuff pad.

## 2. Part 1: what the FEM model gives for every contact

Source: `results/stats/part1/part1_model_values.xlsx` (sheets *contacts*, *summary_by_class*,
*charge_limits*, *AF10_per_fascicle*, *mutual_resistance*, *fascicles*). The values were extracted from the
production solution of UA01 on the 30 mm device (48 contacts, Gmsh mesh, perineurium as a thin layer, insulated
end planes). The current balance closes to better than 2.3·10⁻⁸ % for every contact.

### 2.1 Access resistance (impedance)

The model is purely resistive (quasi-static), so the "impedance" is the access resistance R = V(contact) / I.

| Location | n | R mean ± SD [kΩ] | range [kΩ] |
|---|---|---|---|
| shank pad inside a fascicle | 14 | 10.2 ± 1.7 | 8.2–13.5 |
| shank pad in the epineurium | 18 | 15.6 ± 2.1 | 12.3–21.1 |
| cuff pad | 16 | 29.2 ± 2.5 | 26.1–33.7 |

The three classes differ clearly (Kruskal-Wallis H = 41.0, p = 1·10⁻⁹). A shank pad inside a fascicle
sees the lowest resistance because the endoneurium conducts 7× better than the epineurium along the fibres
(0.571 vs 0.083 S/m, `config/pw6_2d_params.m`). A cuff pad injects current only into the half-space in front
of it (its back faces the insulating silicone of the cuff), which roughly doubles R.

Unlike the 50 mm run, the two shank classes overlap: three pads in the epineurium (AS4, AS34, AS46: 12.2–13.4 kΩ)
are below the highest pad inside a fascicle (13.5 kΩ), and AS21, counted as inside F1, has only 40 % of its
mid-line in the fascicle. Pads near a fascicle boundary sit between the two classes. The best single threshold (anywhere in 12.1–13.3 kΩ) classifies 30 of the 32
shank pads correctly (94 %); the 14.5 kΩ threshold of the 50 mm runs classifies 81 %. An impedance check after
implantation could still tell a pad that is clearly inside a fascicle (below about 12 kΩ) from one that is
clearly outside (above about 14 kΩ). This holds for these conductivities and an ideal electrode-tissue
interface: the real interface adds a double-layer impedance that the model does not include.

![Access resistance of every contact](../part1/fig1_access_resistance.png)

![Access resistance by location class](../part1/fig2_resistance_by_class.png)

The **mutual resistance** matrix (48 × 48, potential at contact j per unit current at contact i; sheet
*mutual_resistance*) is the full linear model of the electrode, and its diagonal equals the access resistances
above. Any multi-contact pattern can be built from the single-contact solutions by superposition. This is
approximate, because the idle contacts are insulating; part 4 checks it with exact solves (thresholds within
0.6 %).

![Mutual resistance matrix](../part1/fig3_mutual_resistance.png)

### 2.2 Activating function and selectivity (static estimate)

![AF10 per contact and fascicle](../part1/fig4_AF10_contact_by_fascicle.png)

| Location | median SI | best SI |
|---|---|---|
| shank pad inside a fascicle | 12.2 | 24.8 (AS13 → F3) |
| cuff pad | 1.6 | 2.4 (AS36 → F8) |
| shank pad in the epineurium | 1.3 | 2.7 (AS10 → F9) |

A pad inside a fascicle is by far the most selective, as expected. Cuff pads and shank pads in the epineurium
are similar and weak (median SI below 2). Per fascicle (sheet *fascicles*), the number of contacts that take it
as target is F1–F10: 8, 8, 7, 2, 4, **0**, 12, 2, 3, 2. F6 is never the target of the activating function, and
F4 and F5 are the target only of contacts with SI < 1.8.

![Selectivity index](../part1/fig5_selectivity_index.png)

![Fascicle coverage by the activating function](../part1/fig6_fascicle_coverage.png)

### 2.3 Field exposure and charge limits

For each contact, the current at which a given field level is reached was extracted (columns `I_*` of
*contacts*). Two numbers are given: the peak field in the perineurium, and the current at which a tissue volume
of 10⁻³ mm³ exceeds the level.

| Location | perineurium peak reaches 1000 V/cm at [µA] (median) | 10⁻³ mm³ above 1000 V/cm at [µA] (median) |
|---|---|---|
| cuff pad | 109 | 616 |
| shank pad in the epineurium | 138 | 899 |
| shank pad inside a fascicle | 356 | 1438 |

The cuff pads load the perineurium of the fascicle they touch the most. The field levels are assumed
(`docs/parameters.md`): the electroporation threshold of nerve tissue is still unsourced
(`p.safety.electroporation_Vpm = NaN`, `docs/design.md`). Read them as a comparison between contacts, not as
a damage limit.

Charge limits on a 0.2 × 0.2 mm pad (0.04 mm²), sheet *charge_limits*:

| Limit | charge per phase | current at 50 µs |
|---|---|---|
| Shannon k = 1.75 (tissue) | 150 nC | 3.0 mA |
| Pt CIC 300 µC/cm² | 120 nC | 2.4 mA |
| Pt CIC 100 µC/cm² | 40 nC | 0.8 mA |
| Pt CIC 20 µC/cm² | 8 nC | 160 µA |

![Field exposure per contact](../part1/fig7_field_safety.png)

## 3. Part 2: generated patients and the pierce probability

*This part was not re-run for the 30 mm device. The insertion Monte Carlo is geometric and does not depend on
the sleeve length; the full-FEM runs of section 3.5 were solved on the 50 mm device, and their "UA01" row is the
50 mm UA01 (another fascicle and shank layout than in parts 1, 3 and 4 of this version).*

Source: `results/stats/part2/part2_toy_experiments.xlsx` (sheets *tests*, *scenarios*, *stations*,
*by_fascicle_size*, *patients_summary*, *patients*, *default_by_patient*, *patient_effect*, *feasibility*,
*feasibility_by_patient*, *failed*, *fem_summary*, *fem_contacts*).

**Set-up.**

- *Patients:* the production generator (`makePatient`, `config/pw6_3d_params.m`) with seeds 1–10; seed 1 is
  UA01. Every patient has the same oval nerve (9.20 mm², roundness 0.62) and the same literature totals
  (10 fascicles, 5.01 mm², the largest 1.49 mm²). The other sizes and all positions are random, and the
  outlines are irregular as in production.
- *Pierce probability:* P = 1/(1 + (r50/r)⁶) · cos²γ (r = equivalent fascicle radius, γ = contact angle). Only
  r50 varies: *never* (r50 → ∞), *low* 0.60 mm, *default* 0.38 mm (production), *high* 0.25 mm, *always*
  (r50 → 0, only the angle matters).
- *Insertion Monte Carlo (geometry only):* for every patient and setting, the production insertion scenario
  is drawn with 3 independent random streams (150 scenarios, 8 stations each). This is exactly what the 3D
  model does: one accepted lead per station, the first random insertion that crosses the nerve wall to wall
  with its 4 pads inside, at most 3000 draws per station.
- *Full FEM:* 5 extra configurations, each with its own Gmsh mesh: patients S2, S3, S4 at the default setting,
  and UA01's anatomy at r50 = 0.60 and 0.25 mm. The 32 shank contacts were solved and the activating function
  evaluated as in part 1.
- *Statistics:* medians and IQR over patients × streams; Kruskal-Wallis across settings (rank-based, no
  normality assumed); Spearman correlation with r50; chi-square test for feasibility; ICC(1) for the share of
  variance between patients.

**A bug found and fixed on the way.** Seeds 2 and 3 could never be built ("fascicles overlap"). When the shape
generator (`src/geometry/randomFascicleShapes.m`) could not fit an irregular outline, it fell back to the
layout circle without checking it against the irregular neighbours placed before. The fix returns such a
neighbour to its circle too. The UA01 saved at the time was unchanged (outlines identical, difference 0), all
10 seeds now pass `validatePatient`, and `tests/testRandomFascicleShapes` passes.

### 3.1 How different are the generated patients?

![The ten generated patients](../part2/fig1_generated_patients.png)

![Fascicle sizes per patient](../part2/fig2_fascicle_sizes.png)

By construction the totals are identical. What varies is the smallest fascicle (0.05–0.17 mm²), the median
size (0.28–0.45 mm²), the spread of the non-largest sizes (CV 0.47–1.05) and the positions (mean distance
from the centre 0.97–1.27 mm). Because the generator pins the largest fascicle and the total, the patients
differ less from each other than real nerves do (see limitations).

### 3.2 What the pierce probability changes

![Insertion feasibility](../part2/fig9_insertion_feasibility.png)

| Setting | scenarios built | attempts / station | fascicles pierced (8 leads) | pads in a fascicle (of 32) | fascicles with ≥ 1 pad inside (of 10) | fascicles with a pad within 0.1 mm |
|---|---|---|---|---|---|---|
| never (∞) | **0 / 30** | – | – | – | – | – |
| low (0.60 mm) | 27 / 30 | 97 [43–139] | 11 [9–12] | 13 [10.5–14.5] | 3 [3–4] | 8 [7–8.5] |
| default (0.38 mm) | 30 / 30 | 9.1 [6.5–18.8] | 14 [12–15] | 15 [12–18.5] | 4 [3–4] | 7 [7–8] |
| high (0.25 mm) | 30 / 30 | 4.8 [2.8–7.6] | 17 [14–18] | 17 [13–20] | 5 [4–5] | 7 [6–7] |
| always (0) | 30 / 30 | 4.2 [2.2–7.1] | 18 [17–20] | 17 [13–21] | 5 [4–6] | 7 [6–7] |
| Kruskal-Wallis p | χ² p = 5·10⁻²⁸ | 2·10⁻¹¹ | 1·10⁻¹³ | 7·10⁻³ | 2·10⁻⁴ | 5·10⁻⁴ |

(median [IQR] over patients × streams; sheet *tests* also gives Spearman ρ with r50.)

- **Without piercing, no lead can be placed.** For 8 of 10 patients the very first station already fails
  after 3000 draws (for the other two, the second or third station). The fascicles fill 54 % of the section
  (5.01 of 9.20 mm²). A lead that may only slide around them or push them aside apparently never reaches the
  opposite wall along a path that keeps its four pads inside the nerve. With r50 = 0.60 mm, patient 4
  (the most uneven sizes: CV 1.05, two fascicles of 1.49 and 1.36 mm²) still fails at station +3 in all
  3 streams, and the others need about 100 draws per station.
- From *default* on, more piercing means more pads inside fascicles and more fascicles reached, with
  diminishing returns: *high* and *always* are almost identical.
- The number of fascicles with a pad **within 0.1 mm** goes slightly the other way (8 → 7). A lead that slides
  around fascicles stays in contact with more of them than a lead that goes straight through.
- The distance from the worst-served fascicle to its nearest pad (≈ 0.5 mm) does not depend on the setting
  (p = 0.64). Some fascicle is always left far from every pad.

![Effects of the pierce setting](../part2/fig3_pierce_setting_effects.png)

![Fascicles reached per patient and setting](../part2/fig4_patient_by_setting_reach.png)

### 3.3 Which fascicles are reached? Size decides

![Reach by fascicle size](../part2/fig5_reach_by_fascicle_size.png)

At the production setting, the probability that a fascicle gets at least one pad inside falls with its size
rank: 100 % (largest), 80 %, 73 %, 43 %, 50 %, 30 %, 20 %, 7 %, 3 %, 0 % (smallest). The median distance from
the smallest fascicle to the nearest pad is 0.31 mm. Which fascicles end up with a pad is largely luck once the
largest ones are served, and parts 3 and 4 show that this decides the coverage: in the 50 mm run the small F9
had no pad and could not be recruited selectively; in the 30 mm run a pad landed (partly) in F9 and it became
fully selective, while F4, F5 and F6 got no pad and could not be recruited selectively. A pad inside is not
always needed (in both runs some fascicles without one were reached through cuff pads), but every fascicle that
could not be reached had none.

### 3.4 Patient versus insertion randomness

![Patient-to-patient variability](../part2/fig6_patient_variability_default.png)

At the production setting, the patient means span 7.3–22.7 pads inside a fascicle (of 32) and 3.0–5.7
fascicles with a pad inside. The share of the variance that comes from the patient (ICC(1), sheet
*patient_effect*) is 0.87 for pads inside a fascicle, 0.72 for fascicles pierced, 0.68 for attempts and 0.57
for fascicles with a pad inside (Kruskal-Wallis across patients p = 0.002–0.03). **The anatomy matters more
than where the surgeon happens to insert the lead**, so results for UA01 alone should not be generalised.

### 3.5 Electrical consequences (full FEM, 50 mm device)

![Access resistance per configuration](../part2/fig7_fem_resistance_by_config.png)

![Selectivity per configuration](../part2/fig8_fem_selectivity_by_config.png)

| Configuration | pads in a fascicle (of 32) | R median [kΩ] | SI median | fascicles targeted | … with SI > 2 |
|---|---|---|---|---|---|
| S1 (UA01 anatomy), r50 0.60 mm | 14 | 15.2 | 1.71 | 6 | 4 |
| **UA01** (50 mm run), r50 0.38 mm | 16 | 14.5 | 2.01 | 7 | 6 |
| S1 (UA01 anatomy), r50 0.25 mm | 17 | 13.1 | 2.32 | 7 | 7 |
| S2, r50 0.38 mm | 23 | 10.7 | 10.9 | 8 | 5 |
| S3, r50 0.38 mm | 21 | 11.7 | 2.39 | 8 | 5 |
| S4, r50 0.38 mm | 17 | 13.0 | 2.06 | 8 | 6 |

(shank contacts only, 32 per configuration; AF-based selectivity as in part 1.)

- **The impedance marker holds in these configurations.** Over 192 shank contacts, a pad inside a fascicle
  has 10.8 ± 1.2 kΩ (9.1–14.4) and a pad in the epineurium 17.0 ± 1.6 kΩ (11.4–21.7). A 14.5 kΩ threshold
  classifies 99.0 % of them correctly (14 kΩ: 97.4 %). On the 30 mm UA01 the same threshold classifies 81 %
  (section 2.1), so the separation depends on the layout.
- On UA01's anatomy, more piercing gives more pads inside fascicles, a higher median SI and more fascicles
  addressed selectively (4 → 6 → 7).
- Between patients the spread is larger than between pierce settings: S2 gets 23 of 32 pads inside
  fascicles and a median SI of 10.9.
- No configuration lets the shank contacts address all 10 fascicles. At most 8 are the target of some
  contact, and only 4–7 with SI > 2. The cuff pads (not included here) add the superficial fascicles, as in
  part 3.

## 4. Part 3: activation study with NEURON

Source: `results/stats/part3/part3_activation.xlsx` (sheets *contacts*, *fascicles*, *th10_uA*, *th50_uA*,
*th90_uA*, *validation*, *thresholds_all*, *diameter*, *strength_duration*, *strength_duration_fit*).

**Set-up.** UA01 on the 30 mm device, all 48 contacts, each used alone as a cathode with a 50 µs monophasic
pulse. The potentials are sampled from the FEM on 392 fibre lines spread over the 10 fascicles (one per 0.1 mm
grid point; lines that pass through a contact are excluded, which leaves F7 only 9). Each line carries a 10 µm MRG fibre (NEURON,
`src/block/mrg_fibre.py`), with a node of Ranvier aligned with the stimulating contact's station. For every
fibre the threshold is found by doubling from a first guess, then bisection to 2 %, up to 2 mA. All 18 816
fibre-contact pairs fired below 2 mA.

### 4.1 Threshold matrix and target fascicle

![th10 of every fascicle for every contact](../part3/fig1_th10_contact_by_fascicle.png)

- The target (the fascicle with the lowest th10) is the same as the activating-function target of part 1 for
  **44/48 contacts**. The four exceptions (AS1, AS2, AS8, AS44) are shank pads in the epineurium with a
  selective window of 1.2 or less: two fascicles at almost the same distance, where a small difference in the
  ranking flips the target. Across fascicles, AF10 and 1/th10 have a median Spearman ρ of 0.99.
- The th10 of the target is 9–56 µA (0.46–2.8 nC), median 32 µA = 1.6 nC (IQR 1.0–2.0 nC).
- Benchmark: 5.39 ± 0.98 nC, measured with TIMEs in a trans-radial amputee (Petrini 2019, quoted by
  Zelechowski 2020, whose model gave 6.4–6.9 nC). `docs/literature/zelechowski_2020.md` flags that the
  paper's Fig. 7 may swap median and ulnar (6.46 nC), so the benchmark range is 5.4–6.5 nC. Our median is
  3.3–4× lower, and even the highest contact (2.8 nC) is below the benchmark range.
- By location class (median nC): inside a fascicle 0.91, cuff 1.63, epineurium 1.99 (Kruskal-Wallis
  p = 2·10⁻⁴). The pads inside a fascicle range from 0.46 nC (AS16, at the edge of the small F9) to 2.0 nC
  (AS21, at the edge of the largest fascicle F1, whose fibres are mostly far from the pad).

![Threshold charge against the measured human value](../part3/fig5_threshold_charge_validation.png)

### 4.2 Selectivity measured with NEURON

![Selective window and maximum selective recruitment](../part3/fig2_selectivity_neuron.png)

| Location | median window W | median max. selective recruitment |
|---|---|---|
| shank pad inside a fascicle | 5.8 | 100 % |
| cuff pad | 1.3 | 28 % |
| shank pad in the epineurium | 1.2 | 33 % |

(Kruskal-Wallis on W across classes: p = 5·10⁻⁶.) 26 of 48 contacts have W > 1.5, and 19 of 48 can recruit
their target completely before any other fascicle reaches 10 %. The pads inside a fascicle do almost all the
selective work; on this device the cuff pads are much weaker than on the 50 mm run (median W 2.3 there). The
weakest contacts are shank pads in the epineurium between two fascicles at a similar distance: AS44 (W = 1.01,
only 11 % of F7 before F2 starts), AS15 (1.03, F7 against F9) and AS46 (1.04, F3 against F4).

![Recruitment curves of the best contact of each fascicle](../part3/fig3_recruitment_best_contacts.png)

### 4.3 Can every fascicle be activated alone?

![Fascicle coverage measured with NEURON](../part3/fig4_fascicle_coverage_neuron.png)

Seven fascicles reach 100 % selective recruitment with at least one contact: F1 (AS22), F2 (AS31), F3 (AS13),
F7 (AS20) and F9 (AS10) through shank pads, F8 (AS18) and F10 (AS6) through cuff pads. **F4, F5 and F6 cannot be
recruited selectively by any single contact**: at most 25 % (F4, cuff AS29), 32 % (F5, cuff AS11) and 25 % (F6,
shank AS1) before another fascicle reaches 10 %. None of them has a shank pad inside, and the cuff pads that
reach them reach a neighbour at almost the same current. With single-contact cathodic stimulation, the
electrode as placed in this UA01 therefore does **not** reach all fascicles. Part 4 tests whether
multi-contact patterns can recruit them, and part 2 shows why the insertion and the geometry decide.

### 4.4 Does the activating function predict the threshold?

![AF vs NEURON threshold](../part3/fig6_AF_vs_threshold.png)

Over all 18 816 pairs, threshold = 2033 µA · AF<sup>−0.58</sup> (AF in V/m² per µA; R² = 0.977 in log-log). A
fixed AF threshold would give slope −1. The flatter slope means that a sharp, narrow AF peak (a fibre passing
right next to a contact) needs a higher peak value to fire than a broad one: the membrane integrates the
depolarisation over several nodes. This is the known limitation of the activating function that the
"weighting function" of Warman, Grill & Durand (IEEE TBME 1992) corrects; that paper is not in `Papers/`. The AF
is therefore a good **ranking** tool (same target for 44/48 contacts, the misses being near-ties) but not a
threshold predictor. Thresholds in µA need the fibre model.

### 4.5 Fibre diameter

![Threshold vs fibre diameter](../part3/fig7_threshold_vs_diameter.png)

Contacts AS2 (→ F7), AS5 (→ F3), AS17 (→ F5) and AS28 (→ F1) were re-run with diameters of 5.7, 8.7, 10, 12.8
and 16 µm (MRG geometries). From 5.7 to 16 µm the th10 of the target falls by a factor of 2.5–3.0: thick fibres
fire first, as expected for extracellular stimulation. The **target never changes** with the diameter, but the
selective window shrinks as the fibres get thicker. The effect is large for the one selective contact of the
four (AS28 → F1: W = 5.7 at 5.7 µm, 3.6 at 10 µm, 2.8 at 16 µm) and small for the other three, whose window is
already narrow (AS5: 1.39 → 1.27). Thick fibres are excitable further from the contact, so they bring the
neighbouring fascicles in earlier. The 10 µm results above are therefore close to the pessimistic end for
selectivity and to the optimistic end for thresholds.

### 4.6 Strength-duration

![Strength-duration and charge-duration](../part3/fig8_strength_duration.png)

Contacts AS5 (→ F3) and AS28 (→ F1), pulse widths 20–1000 µs, th50 of the target. Weiss law
Q = I_rh (PW + τ_ch): rheobase 9.3 and 9.0 µA, chronaxie 252 and 293 µs. The charge per phase grows almost
linearly with the pulse width (2.2–2.5 nC at 20 µs, 11.6 nC at 1 ms), so **short pulses are the
charge-efficient choice** for the electrode: a 1 ms pulse would already exceed the 8 nC platinum limit.

### 4.7 Safety at the recruitment currents

![Charge needed against the limits](../part3/fig9_safety_charge.png)

- At 50 µs, th90 of the target (90 % recruitment) is at most 6.1 nC (AS34 → F1, the largest fascicle),
  below 8 nC (Pt 20 µC/cm²) for all 48 contacts.
- The perineurium peak field reaches 1000 V/cm (part 1) only above th10 for all contacts. For four contacts it
  is reached below th90: the shank pads AS7 and AS43 on F2 (th90 ≈ 102 and 91 µA, 1000 V/cm at 97 and 78 µA)
  and the cuff pads AS12 and AS42 on F1 (th90 ≈ 107 µA, 1000 V/cm at 72 µA).

## 5. Part 4: multi-contact patterns

Source: `results/stats/part4/part4_patterns.xlsx` (sheets *summary*, *rounds*, *patterns_final*, *lp_designs*,
*thresholds_all*, *exact_thresholds*).

**Why.** Every contact can be driven freely, with any current and either polarity. The only bound is the safe
charge per phase on each contact. The FEM is linear, so the potential of any pattern is approximately the
weighted sum of the 48 single-contact solutions, and patterns can be designed without new FEM solves.

**Method.** Up to three steps of increasing cost and reliability.

1. *Linear program on the activating function.* For each target fascicle and each of the 8 focus stations, it
   finds the contact currents that maximise the activating function on the target fibres at the focus node. At
   the same time every node of every other fibre is kept below 80 % of its firing value, and every contact
   below 160 µA (8 nC at 50 µs). The firing value of each fibre comes from its part-3 NEURON thresholds. The
   best station is kept, and the pattern is checked in NEURON (all 392 fibres, amplitude of the strongest
   contact up to 800 µA = 40 nC).
2. *NEURON in the loop.* After a check, the firing value of every fibre that fired is replaced by its measured
   value for that pattern, and the program is solved again, for up to 3 rounds (used here for F5 and F6).
3. *Direct NEURON search* of two-contact patterns around the best single contacts. In the 50 mm run it was
   used for F9. It was not run on the 30 mm device (sheet *rounds* has LP designs only), so F5 and F6 did not
   get this extra search.

Finally every final pattern was **re-solved exactly**: all its contacts conducting at once, each with its own
source. In production the idle contacts are insulating, so superposition is only approximate. NEURON was then
run again on the exact potentials.

**The activating function cannot predict multi-contact patterns.** Fitted per fibre on the single-contact data
(threshold = a<sub>i</sub>·AF<sup>b</sup>, b = −0.58), it predicts the NEURON thresholds of the single-contact
final patterns (F3, F9) within 4–8 % (median over fibres), but those of the multi-contact patterns only within
7–40 % (worst for the large F4 and F6 patterns, 39 %; `scripts/stats/stats_part4_surrogate_error.py`). Contacts
at different stations put activating-function peaks at different nodes, unlike anything in the single-contact
data the law was fitted on. An anode also creates virtual cathodes on its flanks and can stop an action
potential before it reaches the end of the fibre. None of this is in the activating function, and the
refinement rounds did not cure it: for F5 the LP pattern went from 0 % to 8 %, against 32 % for the best single
contact.

![Final patterns](../part4/fig1_patterns.png)

| Fascicle | best single contact: selective / margin M | final pattern | pattern: selective / margin M | exact solve: selective / margin M |
|---|---|---|---|---|
| F1 | AS22: 100 % / 1.52 | AS21(-0.45) AS22(-1.00) (LP round 0) | 100 % / 1.41 | 100 % / 1.35 |
| F2 | AS37: 100 % / 2.42 | AS31(+0.15) AS37(-1.00) (LP round 0) | 100 % / 2.67 | 100 % / 2.65 |
| F3 | AS19: 100 % / 3.43 | AS19(-1.00) (LP round 0) | 100 % / 3.44 | 100 % / 3.44 |
| F4 | AS29: 25 % / 0.70 | 47 contacts, 28 cathodes and 19 anodes, strongest AS23 (+1.00) (LP round 0) | 57 % (100 % at 40 nC) / 1.03 | 57 % / 1.05 |
| F5 | AS11: 32 % / 0.67 | 48 contacts, 38 cathodes and 10 anodes, strongest AS35 (+1.00) (LP round 2) | 8 % / 0.91 | 8 % / 0.92 |
| F6 | AS1: 25 % / 0.70 | 45 contacts, 31 cathodes and 14 anodes, strongest AS2 (-1.00) (LP round 1) | 0 % / 0.69 | 0 % / 0.69 |
| F7 | AS20: 100 % / 4.67 | AS26(-0.73) AS27(-1.00) (LP round 0) | 100 % / 3.49 | 100 % / 3.38 |
| F8 | AS36: 100 % / 1.36 | AS12(-0.20) AS18(+1.00) (LP round 0) | 100 % / 1.45 | 100 % / 1.45 |
| F9 | AS16: 100 % / 1.83 | AS16(-1.00) (LP round 0) | 100 % / 1.83 | 100 % / 1.83 |
| F10 | AS48: 100 % / 1.30 | AS3(-1.00) AS4(+0.92) AS6(-0.58) (LP round 0) | 100 % / 1.50 | 100 % / 1.50 |

*selective* = largest fraction of the target recruited while every other fascicle stays below 10 %, with no
contact above 8 nC. *Margin* M = I10(first other fascicle) / I90(target): M > 1 means 90 % of the target is
recruited before 10 % of any other fascicle, and a larger M leaves more room for model errors. The "best single
contact" here is the one with the largest margin, so it can differ from the best contact of section 4.3.
Weights are normalised to the strongest contact (−1 = cathode, + = anode).

![Recruitment with the final patterns](../part4/fig2_recruitment_patterns.png)

![Single contact versus pattern](../part4/fig3_single_vs_pattern.png)

What the patterns achieve:

- **Small gains on three fascicles that one contact already serves.** F2 (a cathode with a weak anode,
  M 2.42 → 2.67), F8 (M 1.36 → 1.45) and F10 (M 1.30 → 1.50, a tripole AS3/AS4/AS6 at the first station) get
  7–15 % more margin. The F8 pattern is net anodic: its strongest contact is the anode AS18 and the cathode
  AS12 carries a fifth of its current, so the fibres are excited by the anode's virtual cathodes or by the net
  current that leaves the sleeve (`docs/anode_ratio_analysis.md`), not under a cathode.
- **For F3 and F9 the optimiser returns the best single contact**, and the margins agree within the 2 % search
  tolerance. For F1 (AS22 plus a helper cathode AS21) and F7 (AS26 + AS27 instead of AS20) the pattern found is
  *worse* than the best single contact (M 1.52 → 1.41 and 4.67 → 3.49): the LP optimises the activating
  function at one focus station, which is not the same as the NEURON margin.
- **F4 is the only fascicle that a pattern partly rescues.** A 47-contact pattern recruits 57 % of F4 within
  8 nC per contact and 100 % within 40 nC (margin 0.70 → 1.03). At 90 % recruitment its strongest contact (the
  anode AS23) needs 8.4 nC, just above the 8 nC design limit.
- **F5 and F6 stay out of reach.** The LP patterns (48 and 45 contacts, three rounds each) recruit 8 % and 0 %,
  less than the best single contact (32 % and 25 %).
- **Charge.** The fully selective patterns recruit 90 % of their target with at most 5.6 nC on the most loaded
  contact (F8), inside the 8 nC design limit.
- **Exact solve.** For the single-contact patterns the exact solve reproduces the superposed thresholds exactly
  (every threshold identical), which validates the exact pipeline. For the multi-contact patterns the median
  threshold change is 0.002–0.6 % and the margin changes by −4 to +2 %; the selective recruitment is unchanged
  for every pattern. Superposition with insulating idle contacts is therefore an adequate approximation for
  these patterns.

![NEURON in the loop](../part4/fig4_refinement_rounds.png)

![Exact solve versus superposition](../part4/fig5_exact_vs_superposed.png)

## 6. Errors and uncertainty

All values are in `results/stats/uncertainty.xlsx` (`scripts/stats/stats_uncertainty.py`). Three kinds of
error are kept apart.

**Numerical** (how exactly the model was solved):

- current balance ≤ 2.3·10⁻⁸ %, and potential spread over a pad 0.016–0.12 %;
- mesh error on R 2–3 % (R is low; no plateau), on the potential along the fibres < 1 %, and Gmsh
  run-to-run noise ≈ 1 % (`docs/numerical_accuracy.md`);
- threshold search +1 ± 1 % (bisection to 2 %);
- recruitment fractions are resolved in steps of 1/121 (F1) to 1/9 (F7);
- reciprocity of the mutual resistances: median 0.8 %, 95th percentile 15 %. For one linear system it would be
  exactly 0. Here each single-contact solve has its own system, because the idle contacts are insulating, so
  this number also measures the superposition error. Part 4 checked it directly with the exact solves.

**Statistical** (95 % confidence intervals):

| Quantity | Estimate | 95 % CI | Method |
|---|---|---|---|
| median th10 of the target | 1.62 nC | 1.46–1.77 | bootstrap over contacts |
| mean R: in fascicle / epineurium / cuff | 10.2 / 15.6 / 29.2 kΩ | 9.4–11.1 / 14.7–16.6 / 28.1–30.5 | bootstrap |
| power-law exponent b | −0.582 | −0.590 to −0.573 | cluster bootstrap over contacts |
| rheobase AS5 / AS28 | 9.3 / 9.0 µA | 8.7–10.0 / 8.3–9.7 | OLS, t(4) |
| chronaxie AS5 / AS28 | 252 / 293 µs | 217–287 / 250–335 | OLS, error propagation |
| feasibility never / low (part 2) | 0 / 90 % | 0–11 / 74–97 | Wilson |
| median pads in fascicle, low → always (part 2) | 13 → 17 | 10–15 → 13–21.5 | cluster bootstrap over patients |
| ICC(1), pads in fascicle (part 2) | 0.87 | 0.61–0.94 | bootstrap over patients |

**Model inputs** (how much the results move when an unsupported input changes; contacts AS1, AS2, AS5, same mesh):

- PDMS conductivity 10⁻³ / 10⁻¹ S/m: R falls by 5–8 % / 18–73 %;
- sleeve 50 mm instead of 30 mm: R rises by 7–11 %;
- sleeve 20 mm: R falls by 6–8 % for the shank pads AS1 and AS2, and by 81 % for the cuff pad AS5, which sits at
  z = −10.3 mm and is no longer covered by a sleeve ending at −10 mm;
- grounded end planes: R changes by < 1 %;
- fibre diameter 5.7 → 16 µm: thresholds fall 2.5–3.0×, and the selective window shrinks (5.7 → 2.8 for
  AS28 → F1);
- pulse width 20 → 1000 µs: the charge rises ×4.7–5.2.

Every model-input effect except the end planes is larger than the numerical errors. The uncertainty on the
absolute values therefore comes from the inputs, not from the numerics.

## 7. The 30 mm run compared with the 50 mm run

Source: `results/stats/compare_30_vs_50mm.xlsx` (`scripts/stats/stats_compare_device_length.py`); the 50 mm
spreadsheets are in the git history (commit d624c6f).

**What changed between the two runs.** Three things at once, so the comparison is not a clean test of the
sleeve length:

1. the sleeve: 30 mm instead of 50 mm (contacts unchanged in z, ±10.3 mm, so each sleeve end is now about
   4.6 mm from the last station instead of 14.6 mm);
2. the shank layout: 32 of the 48 contacts sit at another radius or angle;
3. the fascicle layout of UA01: the positions of all ten fascicles and the sizes of some differ (for example
   F2 1.03 → 0.74 mm², F5 0.36 → 0.53 mm², F10 0.09 → 0.13 mm²; the total and the largest fascicle are the
   same). **F1–F10 are not the same fascicles in the two runs.** The patient file in the repository
   (`data/patients/UA01.mat`, created 2026-11-27) has the 50 mm layout, so the 30 mm results cannot yet be
   regenerated from the repository alone.

The insertion model also changed in between (non-pierced fascicles are pushed aside again, and the lead path
is smoothed, `config/insertionParams.m`).

| Quantity | 30 mm | 50 mm |
|---|---|---|
| R, shank in a fascicle / epineurium / cuff [kΩ] | 10.2 / 15.6 / 29.2 (n = 14 / 18 / 16) | 11.0 / 16.5 / 32.6 (n = 16 / 16 / 16) |
| shank pads classified by a single R threshold | 94 % (12.1–13.3 kΩ); 81 % at 14.5 kΩ | 100 % at 14.5 kΩ |
| median SI: in a fascicle / cuff / epineurium | 12.2 / 1.6 / 1.3 | 7.8 / 3.1 / 1.6 |
| th10 of the target, median (range) [nC] | 1.62 (0.46–2.79) | 1.52 (0.56–2.42) |
| same target from AF and NEURON | 44 / 48 | 48 / 48 |
| power-law exponent b | −0.58 | −0.57 |
| contacts with W > 1.5 / fully selective | 26 / 19 | 33 / 24 |
| median W: in a fascicle / cuff / epineurium | 5.8 / 1.3 / 1.2 | 4.1 / 2.3 / 1.4 |
| fascicles fully selective, single contact | 7 (not F4, F5, F6) | 9 (not F9) |
| ... with patterns, within 8 nC | 7 (F4 57 %, 100 % within 40 nC) | 9 (F9 8 %) |
| max th90 of the target | 6.1 nC | 5.9 nC |
| perineurium 1000 V/cm below th90 | 4 contacts | 2 contacts |

What the comparison shows:

- **The sleeve length alone has a small, predictable effect.** On the same mesh, a 50 mm sleeve raises R by
  7–11 % (section 6). The fall of the cuff-pad resistance from 32.6 to 29.2 kΩ (−10 %) matches it.
- **Everything per fascicle is dominated by where the pads land.** With the new layout, the pads inside a
  fascicle became more selective (median SI 7.8 → 12.2) but are concentrated in five fascicles. The cuff pads
  lost most of their selectivity (median W 2.3 → 1.3). The fascicle that was out of reach (F9 in the 50 mm run)
  and the ones that are now (F4, F5, F6) all have no shank pad inside; in both runs the other fascicles without
  a pad were reached through cuff pads.
- **Thresholds and safety barely move.** The median threshold changes by 6 %, inside the spread between
  contacts, and the largest charge for 90 % recruitment stays below 8 nC.

## 8. Limitations

**Model (all parts)**

- *Thresholds are optimistic* (3.3–4× below the human benchmark). Likely causes, none of which is
  modelled:
  - the fibrous capsule around a chronic implant;
  - the electrode–tissue interface (double layer);
  - the fibre population: only 10 µm fibres, spread uniformly, with a node of Ranvier aligned with the contact
    (the most excitable case).

  The benchmark itself is one implanted subject (Petrini 2019 via Zelechowski 2020), and
  `docs/literature/zelechowski_2020.md` flags a possible median/ulnar swap. Relative results (target fascicle,
  selectivity, comparisons between contacts, patients and settings) are much less sensitive to these factors.
- Purely resistive tissue. The perineurium has a corner frequency of about 2.6 kHz (Horn 2023), which matters
  for short pulses.
- The field levels of part 1 are comparison levels, not damage thresholds (the electroporation threshold of
  nerve tissue is still unsourced).

**Part 2**

- Not re-run on the 30 mm device; its FEM part uses the 50 mm sleeve.
- The generator pins the largest fascicle, the total fascicle area and the nerve outline, so the patient effect
  found here is a lower bound.
- 10 patients × 3 random streams.
- A 20 mm path limit for the study (production 80 mm).
- The FEM of part 2 uses the activating function only, on the 32 shank contacts.
- The infeasibility of *never* follows from the acceptance rule of the insertion model (four pads inside, wall
  to wall).

**Parts 3 and 4**

- One patient (UA01). Part 2 and the comparison of section 7 show that the anatomy and the shank layout decide
  the coverage, so it is specific to this anatomy and insertion.
- The UA01 used for the 30 mm run is not the one in `data/patients/UA01.mat` (section 7): until that patient is
  added to the repository, parts 1, 3 and 4 cannot be regenerated from it.
- Monophasic pulses, all contacts with the same 50 µs pulse.
- The pattern search was exhaustive only within its space: an LP over all 48 contacts (limited by the
  activating-function surrogate) with up to three NEURON-in-the-loop rounds. Patterns searched directly in
  NEURON, interleaved pulses or pre-pulses were not explored on the 30 mm device.

## 9. Conclusions

- **The model gives a consistent and numerically sound picture of the electrode.** The solves conserve current
  to 10⁻⁸ %, the mesh error is a few per cent, and the main conclusions do not depend on the numerics. The
  remaining uncertainty lies in the model inputs, above all the PDMS conductivity and the fibrous capsule.
- **The impedance tells roughly where a pad is.** A shank pad inside a fascicle has about 10 kΩ, in the
  epineurium about 16 kΩ, and a cuff pad about 29 kΩ. Cuff and shank pads never overlap. Inside versus outside a
  fascicle is clear in most cases (94 % of the shank pads with the best threshold on the 30 mm UA01, 99 % over
  six anatomies of the 50 mm runs), but a pad in the epineurium right next to a fascicle can look like a pad
  inside it. After subtracting the interface impedance, which the model does not include, a measured impedance
  could confirm which pads are clearly inside a fascicle.
- **Single contacts select most fascicles, safely, but not all.** In UA01 on the 30 mm device, 7 of 10
  fascicles can be recruited completely while every other fascicle stays below 10 %, with at most 6.1 nC per
  phase. That is below the most conservative platinum limit and far below the Shannon limit. The absolute
  thresholds are probably 3.3–4 times too low, so the real charge would be closer to the 8 nC limit. This is
  the main safety margin to verify experimentally.
- **Free multi-contact patterns add little, and they do not reach the missing fascicles.** Patterns raised the
  margin of F2, F8 and F10 by 7–15 % and recruited F4 partly (57 % within 8 nC, 100 % within 40 nC). F5 and F6
  could not be recruited selectively by any pattern found, and for F1 and F7 the best single contact beat the
  pattern. The limit is geometric rather than electrical (for the patterns tested): the fascicles out of reach
  are those without a shank pad inside, whose nearest pads reach a neighbour at the same current.
- **The activating function is a good ranking tool but not a design tool.** It picks the right target for 44/48
  single contacts (the misses are near-ties), but thresholds scale as AF<sup>−0.58</sup> rather than
  AF<sup>−1</sup>, and it fails for multi-contact patterns (7–40 % threshold error against 4–8 % for single
  contacts). Pattern design needs the fibre model in the loop.
- **Whether every fascicle can be reached depends more on the anatomy and the insertion than on the stimulation
  strategy or the sleeve.** The patient explains 87 % of the variance in pads inside a fascicle (part 2), and
  the two runs of UA01 lost different fascicles (F9 with the 50 mm layout; F4, F5 and F6 with the 30 mm layout),
  in both cases fascicles without a pad inside. Shortening the sleeve from 50 to 30 mm changes the resistances by
  about 10 % and leaves thresholds and safety nearly unchanged. To reach all fascicles, the electrode layout or
  the insertion (more shanks, or pads placed for the small fascicles) matters more than the choice of pattern.

## 10. Files and reproducing

| Folder | Content |
|---|---|
| `results/stats/part1/` | `part1_model_values.xlsx`, `part1_contacts.csv`, `contacts_fem.csv`, `mutual_resistance_kOhm.csv`, fig1–fig7 |
| `results/stats/part2/` | `part2_toy_experiments.xlsx`, fig1–fig9; raw data in `mc/` (Monte Carlo) and `fem/` (FEM runs) |
| `results/stats/part3/` | `part3_activation.xlsx`, `part3_contacts.csv`, `part3_fascicles.csv`, fig1–fig9; raw NEURON thresholds in `raw/` |
| `results/stats/part4/` | `part4_patterns.xlsx`, `patterns_final.csv`, fig1–fig5, raw data in `raw/`; `pattern_profiles_exact.h5` (regenerated by `stats_part4_exact.m`, not versioned) |
| `results/stats/uncertainty.xlsx` | error budget (numerical, statistical, model inputs) |
| `results/stats/compare_30_vs_50mm.xlsx` | 30 mm against 50 mm, contact by contact and fascicle by fascicle |
| `results/stats/report/` | this report (`report.md`, self-contained `report.html`); LaTeX version (`latex/report.tex` with `latex/figures/`, compiled as `latex/Report.pdf`; the PDF must be recompiled after a change of the source); `stats_report_latex.py` also writes `report_latex.zip` for Overleaf, not versioned |
| `results/stats/logs/` | logs of every run (local, not versioned) |
| `scripts/stats/` | all scripts (headers explain inputs, outputs and how to run them) |

```
matlab -batch "setup_paths; addpath('scripts/stats'); stats_part1_fem_extract"
python scripts/stats/stats_part1_analyse.py
matlab -batch "setup_paths; addpath('scripts/stats'); stats_part2_insertion_mc(1:10, 'c')"   (hours; resumable)
matlab -batch "setup_paths; addpath('scripts/stats'); stats_part2_fem()"
python scripts/stats/stats_part2_analyse.py
python scripts/stats/stats_part3_activation_run.py all --workers 6                       (about 4 h; resumable)
python scripts/stats/stats_part3_analyse.py
python scripts/stats/stats_part4_patterns_run.py design --workers 7                      (about 1 h)
python scripts/stats/stats_part4_analyse.py
matlab -batch "setup_paths; addpath('scripts/stats'); stats_part4_exact"
python scripts/stats/stats_part4_patterns_run.py exact --workers 7
python scripts/stats/stats_part4_analyse.py
python scripts/stats/stats_part4_surrogate_error.py
python scripts/stats/stats_uncertainty.py
python scripts/stats/stats_compare_device_length.py
python scripts/stats/stats_report_html.py
python scripts/stats/stats_report_latex.py
```
