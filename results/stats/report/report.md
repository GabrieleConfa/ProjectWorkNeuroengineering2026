# Statistical study of the median-nerve stimulation model

*Generated 2026-11-28 (`results/stats/report/`). Every number below comes from the
spreadsheets listed in each section; the scripts that produce them are in `scripts/stats/`.*

> **Update 2026-12-03: re-run on the 30 mm device.** The text below was written for the 50 mm device. Parts 1, 3, 4
> and the uncertainty table were re-run on the 30 mm device (sleeve ends at ±15 mm). The spreadsheets and figures in
> `results/stats/` are now those of the 30 mm device. Part 2 (generated patients) was not re-run. The new device also has a
> new shank layout: 32 of 48 contacts sit at another radius / angle. So contact-by-contact changes mix the length and the layout.
> Side by side: `results/stats/compare_30_vs_50mm.xlsx` (`scripts/stats/stats_compare_device_length.py`). Main changes
> (30 mm vs 50 mm):
>
> - **Impedance**, same ordering by tissue:
>   - shank in a fascicle 10.2 ± 1.7 kΩ (n = 14) vs 11.0 ± 1.3 (n = 16);
>   - shank in the epineurium 15.6 ± 2.1 vs 16.5 ± 1.0;
>   - cuff 29.2 ± 2.5 vs 32.6 ± 3.8 kΩ.
> - **Activation:** th10 of the target 0.46–2.79 nC, median 1.62 nC (was 0.56–2.42, median 1.52). Activating function and NEURON
>   agree on the target on 44 of 48 contacts (was 48); median Spearman ρ 0.99.
> - **Coverage**, single contact:
>   - every fascicle, F9 included, is now the target of at least one contact. F9 is recruited 100 % selectively by AS10;
>     it was the target of none before;
>   - F4, F5 and F6 drop to 25 %, 32 % and 25 % (all 100 % before). No shank tip of the new layout lies inside F4, F5, F6, F8 or F10
>     (the tips are in F1, F2, F3, F7 and F9);
>   - so 7 of 10 fascicles are fully selective (was 9 of 10).
> - **Patterns (part 4)** recover F4 at 40 nC (100 %). They do not recover F5 (8 %) or F6 (0 %): mean selective recruitment at 8 nC 0.76
>   (was 0.84).
> - **Safety:** 90 % recruitment needs at most 6.1 nC (was 5.9), still below the 8 nC Pt limit. At 90 % recruitment the perineurium
>   field exceeds 1000 V/cm on AS7, AS12, AS42 and AS43 (was AS23 and AS29).
>
> The conclusion "the limit is geometric" holds even more: which fascicles are selective depends on where the shank tips land.

## Summary

- **Impedance.** The access resistance of a contact depends almost only on the tissue it sits in. It is
  11.0 ± 1.3 kΩ for a shank pad inside a fascicle, 16.5 ± 1.0 kΩ for a shank pad in the epineurium and
  32.6 ± 3.8 kΩ for a cuff pad (Kruskal-Wallis p = 8·10⁻¹⁰). The measured resistance is therefore a usable
  marker of where a pad ended up after insertion.
- **Activation (NEURON, 10 µm MRG fibres, 50 µs).** 19 296 fibre-contact thresholds were computed. Each
  contact recruits 10 % of its own target fascicle with 0.56–2.4 nC (median 1.5 nC). This is about 3.5×
  below the human benchmark: 5.39 ± 0.98 nC measured with TIMEs in a trans-radial amputee (Petrini 2019, as
  quoted by Zelechowski 2020). Zelechowski's own model gave 6.4–6.9 nC. Our model is optimistic, for reasons
  discussed in [Limitations](#7-limitations); errors in [section 6](#6-errors-and-uncertainty).
- **Coverage.** 9 of the 10 fascicles of UA01 can be recruited completely (100 %) while every other fascicle
  stays below 10 %. **F9 (0.13 mm², the second smallest) is the target of no contact.**
- **Safety.** Even 90 % recruitment of the target needs at most 5.9 nC, below the most conservative
  platinum charge limit (20 µC/cm² → 8 nC on a 0.2 × 0.2 mm pad) and far below the Shannon limit
  (150 nC). The perineurium field stays below 1000 V/cm at threshold for every contact; for 90 %
  recruitment it is exceeded by only two cuff contacts (AS23, AS29).
- **Activating function vs NEURON.** The cheap activating-function ranking picks the same target fascicle
  as NEURON for all 48 contacts (median Spearman ρ = 0.99 across fascicles). Its absolute value is not a
  fixed threshold, however: threshold ∝ AF<sup>−0.57</sup> (R² = 0.98), not AF<sup>−1</sup>.
- **Patients and pierce probability.** Ten generated patients, five pierce settings and three random
  insertions each. **A lead that can never pierce a fascicle cannot be placed at all** (0/30 scenarios),
  and with only the largest fascicles pierceable (r50 = 0.60 mm) one patient in ten still fails. More piercing
  means more pads inside fascicles (median 13 → 17 of 32) and more fascicles with a pad inside (3 → 5 of
  10). The small fascicles stay out of reach in every setting: the three smallest of each patient almost never
  get a pad. **The patient matters more than the insertion randomness**: at the production setting, 87 % of
  the variance in pads inside a fascicle comes from the anatomy. In the full FEM of 3 more patients and 2
  more pierce settings, the shank contacts alone address at most 8 of 10 fascicles, and only 4–7 with
  SI > 2.

- **Multi-contact patterns.** Every contact can be driven freely, bounded only by the safe charge per contact. Patterns designed with a linear program, refined with NEURON in the loop and re-checked with exact multi-contact FEM solves improve the robustness of F7 (margin 1.05 → 1.16). Elsewhere they do not beat the best single contact, and **no pattern found makes F9 selective**: every pad that reaches F9 reaches F3 at the same current. Within the patterns tested, the limit is geometric rather than a question of the stimulation pattern.

## 1. What was done

| Part | Question | Model | Script(s) | Spreadsheet |
|---|---|---|---|---|
| 1 | What does the FEM say about every contact? | 3D FEM of UA01, all 48 contacts (production solution) | `stats_part1_fem_extract.m`, `stats_part1_analyse.py` | `results/stats/part1/part1_model_values.xlsx` |
| 2 | How different are the generated patients, and what does the pierce probability change? | insertion Monte Carlo (geometry) + full 3D FEM of 5 extra configurations | `stats_part2_insertion_mc.m`, `stats_part2_fem.m`, `stats_part2_analyse.py` | `results/stats/part2/part2_toy_experiments.xlsx` |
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
production solution of UA01 (48 contacts, Gmsh mesh, perineurium as a thin layer, insulated end planes).
The current balance closes to better than 1.4·10⁻⁸ % for every contact.

### 2.1 Access resistance (impedance)

The model is purely resistive (quasi-static), so the "impedance" is the access resistance R = V(contact) / I.

| Location | n | R mean ± SD [kΩ] | range [kΩ] |
|---|---|---|---|
| shank pad inside a fascicle | 16 | 11.0 ± 1.3 | 9.2–14.1 |
| shank pad in the epineurium | 16 | 16.5 ± 1.0 | 14.9–18.2 |
| cuff pad | 16 | 32.6 ± 3.8 | 26.7–39.0 |

The three classes do not overlap (Kruskal-Wallis H = 41.8, p = 8·10⁻¹⁰). A shank pad inside a fascicle
sees the lowest resistance because the endoneurium conducts 7× better than the epineurium along the fibres
(0.571 vs 0.083 S/m, `config/pw6_2d_params.m`). A cuff pad injects current only into the half-space in front
of it (its back faces the insulating silicone of the cuff), which roughly doubles R. In practice an
impedance check after implantation could tell whether a shank pad is inside a fascicle (below about
14.5 kΩ) or not; over the 192 shank contacts of part 2 this threshold is right in 99 % of the cases. This holds for these conductivities and an ideal electrode-tissue interface: the real interface
adds a double-layer impedance that the model does not include.

![Access resistance of every contact](../part1/fig1_access_resistance.png)

![Access resistance by location class](../part1/fig2_resistance_by_class.png)

The **mutual resistance** matrix (48 × 48, potential at contact j per unit current at contact i; sheet
*mutual_resistance*) is the full linear model of the electrode, and its diagonal equals the access resistances
above (checked). Any multi-contact pattern can be built from the single-contact solutions by superposition.
This is approximate, because the idle contacts are insulating; part 4 checks it with exact solves (thresholds
within 0.6 %).

![Mutual resistance matrix](../part1/fig3_mutual_resistance.png)

### 2.2 Activating function and selectivity (static estimate)

![AF10 per contact and fascicle](../part1/fig4_AF10_contact_by_fascicle.png)

| Location | median SI | best SI |
|---|---|---|
| shank pad inside a fascicle | 7.8 | 21.2 (AS19 → F4) |
| cuff pad | 3.1 | 5.9 |
| shank pad in the epineurium | 1.6 | 4.8 |

A pad inside a fascicle is the most selective, as expected. A cuff pad beats a shank pad in the epineurium,
because the cuff pad touches the nerve surface right next to a superficial fascicle, while a pad in the
epineurium often sits between two fascicles. Per fascicle (sheet *fascicles*), the number of contacts that
take it as target is F1–F10: 11, 4, 4, 3, 3, 2, 8, 11, **0**, 2. F9 is never the target.

![Selectivity index](../part1/fig5_selectivity_index.png)

![Fascicle coverage by the activating function](../part1/fig6_fascicle_coverage.png)

### 2.3 Field exposure and charge limits

For each contact, the current at which a given field level is reached was extracted (columns `I_*` of
*contacts*). Two numbers are given: the peak field in the perineurium, and the current at which a tissue volume
of 10⁻³ mm³ exceeds the level.

| Location | perineurium peak reaches 1000 V/cm at [µA] (median) | 10⁻³ mm³ above 1000 V/cm at [µA] (median) |
|---|---|---|
| cuff pad | 85 | 606 |
| shank pad in the epineurium | 144 | 931 |
| shank pad inside a fascicle | 400 | 1431 |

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
  evaluated as in part 1. UA01 itself comes from part 1.
- *Statistics:* medians and IQR over patients × streams; Kruskal-Wallis across settings (rank-based, no
  normality assumed); Spearman correlation with r50; chi-square test for feasibility; ICC(1) for the share of
  variance between patients.

**A bug found and fixed on the way.** Seeds 2 and 3 could never be built ("fascicles overlap"). When the shape
generator (`src/geometry/randomFascicleShapes.m`) could not fit an irregular outline, it fell back to the
layout circle without checking it against the irregular neighbours placed before. The fix returns such a
neighbour to its circle too. UA01 is unchanged (outlines identical to the saved patient, difference 0), all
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
the smallest fascicle to the nearest pad is 0.31 mm. This explains part 3's F9 result: small fascicles are
missed geometrically, and the shank pads then reach them only through the epineurium.

### 3.4 Patient versus insertion randomness

![Patient-to-patient variability](../part2/fig6_patient_variability_default.png)

At the production setting, the patient means span 7.3–22.7 pads inside a fascicle (of 32) and 3.0–5.7
fascicles with a pad inside. The share of the variance that comes from the patient (ICC(1), sheet
*patient_effect*) is 0.87 for pads inside a fascicle, 0.72 for fascicles pierced, 0.68 for attempts and 0.57
for fascicles with a pad inside (Kruskal-Wallis across patients p = 0.002–0.03). **The anatomy matters more
than where the surgeon happens to insert the lead**, so results for UA01 alone should not be generalised.

### 3.5 Electrical consequences (full FEM)

![Access resistance per configuration](../part2/fig7_fem_resistance_by_config.png)

![Selectivity per configuration](../part2/fig8_fem_selectivity_by_config.png)

| Configuration | pads in a fascicle (of 32) | R median [kΩ] | SI median | fascicles targeted | … with SI > 2 |
|---|---|---|---|---|---|
| S1 (UA01 anatomy), r50 0.60 mm | 14 | 15.2 | 1.71 | 6 | 4 |
| **UA01**, r50 0.38 mm | 16 | 14.5 | 2.01 | 7 | 6 |
| S1 (UA01 anatomy), r50 0.25 mm | 17 | 13.1 | 2.32 | 7 | 7 |
| S2, r50 0.38 mm | 23 | 10.7 | 10.9 | 8 | 5 |
| S3, r50 0.38 mm | 21 | 11.7 | 2.39 | 8 | 5 |
| S4, r50 0.38 mm | 17 | 13.0 | 2.06 | 8 | 6 |

(shank contacts only, 32 per configuration; AF-based selectivity as in part 1.)

- **The impedance marker holds in every configuration.** Over 192 shank contacts, a pad inside a fascicle
  has 10.8 ± 1.2 kΩ (9.1–14.4) and a pad in the epineurium 17.0 ± 1.6 kΩ (11.4–21.7). A 14.5 kΩ threshold
  classifies 99.0 % of them correctly (14 kΩ: 97.4 %).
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

**Set-up.** UA01, all 48 contacts, each used alone as a cathode with a 50 µs monophasic pulse. The potentials
are sampled from the FEM on 402 fibre lines spread over the 10 fascicles. Each line carries a 10 µm MRG fibre
(NEURON, `src/block/mrg_fibre.py`), with a node of Ranvier aligned with the stimulating contact's station.
For every fibre the threshold is found by doubling from a first guess, then bisection to 2 %, up to 2 mA.
All 19 296 fibre-contact pairs fired below 2 mA. A check against the cached thresholds of the block study
(AS2) agrees within 1.4 %.

### 4.1 Threshold matrix and target fascicle

![th10 of every fascicle for every contact](../part3/fig1_th10_contact_by_fascicle.png)

- The target (the fascicle with the lowest th10) is the same as the activating-function target of part 1 for
  **48/48 contacts**. Across fascicles, AF10 and 1/th10 have a median Spearman ρ of 0.99.
- The th10 of the target is 11–48 µA (0.56–2.4 nC), median 30 µA = 1.5 nC (IQR 1.1–1.9 nC).
- Benchmark: 5.39 ± 0.98 nC, measured with TIMEs in a trans-radial amputee (Petrini 2019, quoted by
  Zelechowski 2020, whose model gave 6.4–6.9 nC). `docs/literature/zelechowski_2020.md` flags that the
  paper's Fig. 7 may swap median and ulnar (6.46 nC), so the benchmark range is 5.4–6.5 nC. Our median is
  3.5–4× lower, and even the highest contact (2.4 nC) is below the benchmark range.
- By location class (median nC): inside a fascicle 1.38, cuff 1.42, epineurium 1.77 (Kruskal-Wallis
  p = 0.027). The pads inside a fascicle have the widest spread: very low thresholds when the pad is centred
  in a small fascicle (0.56 nC), but up to 2.3 nC (AS15, target F7).

![Threshold charge against the measured human value](../part3/fig5_threshold_charge_validation.png)

### 4.2 Selectivity measured with NEURON

![Selective window and maximum selective recruitment](../part3/fig2_selectivity_neuron.png)

| Location | median window W | median max. selective recruitment |
|---|---|---|
| shank pad inside a fascicle | 4.1 | 97 % |
| cuff pad | 2.3 | 100 % |
| shank pad in the epineurium | 1.4 | 48 % |

(Kruskal-Wallis on W across classes: p = 8·10⁻⁵.) 33 of 48 contacts have W > 1.5, and 24 of 48 can recruit
their target completely before any other fascicle reaches 10 %. The weakest contacts sit between two fascicles at a
similar distance: the cuff pads AS24 and AS30 (W ≈ 1.02, only 12 % of F3 before F9 starts).

![Recruitment curves of the best contact of each fascicle](../part3/fig3_recruitment_best_contacts.png)

### 4.3 Can every fascicle be activated alone?

![Fascicle coverage measured with NEURON](../part3/fig4_fascicle_coverage_neuron.png)

Nine fascicles reach 100 % selective recruitment with at least one contact. **F9 cannot be recruited
selectively by any single contact**: its lowest th10 (29 µA, AS24) comes after F3 is already recruited. With
single-contact cathodic stimulation, the electrode as placed in UA01 therefore does **not** reach all
fascicles. Part 4 tests whether multi-contact patterns can recruit F9 (within the patterns tested they cannot),
and part 2 shows why the insertion and the geometry decide.

### 4.4 Does the activating function predict the threshold?

![AF vs NEURON threshold](../part3/fig6_AF_vs_threshold.png)

Over all 19 296 pairs, threshold = 1857 µA · AF<sup>−0.57</sup> (AF in V/m² per µA; R² = 0.983 in log-log). A fixed AF
threshold would give slope −1. The flatter slope means that a sharp, narrow AF peak (a fibre passing right
next to a contact) needs a higher peak value to fire than a broad one: the membrane integrates the
depolarisation over several nodes. This is the known limitation of the activating function that the
"weighting function" of Warman, Grill & Durand (IEEE TBME 1992) corrects; that paper is not in `Papers/`. The AF is therefore a good **ranking** tool (same
target for 48/48 contacts) but not a threshold predictor. Thresholds in µA need the fibre model.

### 4.5 Fibre diameter

![Threshold vs fibre diameter](../part3/fig7_threshold_vs_diameter.png)

Contacts AS2, AS5, AS17 and AS28 were re-run with diameters of 5.7, 8.7, 10, 12.8 and 16 µm (MRG
geometries). From 5.7 to 16 µm the th10 of the target falls by a factor of 2.0–2.8: thick fibres fire first, as
expected for extracellular stimulation. The **target never changes** with the diameter, but the selective
window shrinks as the fibres get thicker (AS28 → F2: W = 12.2 at 5.7 µm, 6.5 at 10 µm, 4.4 at 16 µm;
AS17 → F6: 5.0 → 3.2). Thick fibres are excitable further from the contact, so they bring the neighbouring
fascicles in earlier. The 10 µm results above are therefore close to the pessimistic end for selectivity and
to the optimistic end for thresholds.

### 4.6 Strength-duration

![Strength-duration and charge-duration](../part3/fig8_strength_duration.png)

Contacts AS5 (→ F8) and AS28 (→ F2), pulse widths 20–1000 µs, th50 of the target. Weiss law
Q = I_rh (PW + τ_ch): rheobase 6.7 and 7.3 µA, chronaxie 247 and 275 µs. The charge per phase grows almost
linearly with the pulse width (1.6–1.9 nC at 20 µs, 8.4–9.3 nC at 1 ms), so **short pulses are the
charge-efficient choice** for the electrode: a 1 ms pulse would already exceed the 8 nC platinum limit.

### 4.7 Safety at the recruitment currents

![Charge needed against the limits](../part3/fig9_safety_charge.png)

- At 50 µs, th90 of the target (90 % recruitment) is at most 5.9 nC (AS4 → F1, the largest fascicle),
  below 8 nC (Pt 20 µC/cm²) for all 48 contacts.
- The perineurium peak field reaches 1000 V/cm (part 1) only above th10 for all contacts. Only for AS23 and
  AS29 is it reached below th90 (cuff pads on F1: th90 ≈ 99 µA, 1000 V/cm at ≈ 81 µA).

## 5. Part 4: multi-contact patterns

Source: `results/stats/part4/part4_patterns.xlsx` (sheets *summary*, *rounds*, *patterns_final*, *lp_designs*,
*thresholds_all*, *exact_thresholds*).

**Why.** Every contact can be driven freely, with any current and either polarity. The only bound is the safe
charge per phase on each contact. The FEM is linear, so the potential of any pattern is approximately the
weighted sum of the 48 single-contact solutions, and patterns can be designed without new FEM solves.

**Method.** Three steps of increasing cost and reliability.

1. *Linear program on the activating function.* For each target fascicle and each of the 8 focus stations, it
   finds the contact currents that maximise the activating function on the target fibres at the focus node. At
   the same time every node of every other fibre is kept below 80 % of its firing value, and every contact
   below 160 µA (8 nC at 50 µs). The firing value of each fibre comes from its part-3 NEURON thresholds. The
   best station is kept, and the pattern is checked in NEURON (all 402 fibres, amplitude of the strongest
   contact up to 800 µA = 40 nC).
2. *NEURON in the loop.* After a check, the firing value of every fibre that fired is replaced by its measured
   value for that pattern, and the program is solved again, for up to 3 rounds.
3. *Direct NEURON search* (for F9). Two-contact patterns: one of the two best single contacts as the main
   cathode, plus one partner at the same or the adjacent station, as a second cathode or an anode (−0.5, +0.3
   or +0.7 times the main current). That is 66 candidates, each tested directly in NEURON, and the best 3 get
   the full 402-fibre check.

Finally every final pattern was **re-solved exactly**: all its contacts conducting at once, each with its own
source. In production the idle contacts are insulating, so superposition is only approximate. NEURON was then
run again on the exact potentials.

**Why step 3 was needed.** The activating function cannot predict multipolar patterns. Fitted per fibre on the
single-contact data (threshold = a<sub>i</sub>·AF<sup>b</sup>), it predicts the NEURON thresholds of the
single-contact patterns within 2–3 % (median), but those of the multi-contact patterns only within 12–150 %
(worst for the F7 pattern, which has two anodes). Contacts at different stations put activating-function peaks
at different nodes, unlike anything in the single-contact data the law was fitted on. An anode also creates
virtual cathodes on its flanks and can stop an action potential before it reaches the end of the fibre. None
of this is in the activating function. The refinement rounds did not cure this: for F5 the
LP pattern went from 34 % to 0 %.

![Final patterns](../part4/fig1_patterns.png)

| Fascicle | best single contact: selective / margin M | final pattern | pattern: selective / margin M | exact solve: selective / margin M |
|---|---|---|---|---|
| F1 | AS10: 100 % / 1.82 | AS45(-0.27) AS46(-1.00) AS48(-0.06) (LP round 0) | 100 % / 1.77 | 100 % / 1.72 |
| F2 | AS43: 100 % / 1.65 | AS43(-1.00) (LP round 0) | 100 % / 1.66 | 100 % / 1.66 |
| F3 | AS7: 100 % / 1.93 | AS7(-1.00) (LP round 0) | 100 % / 1.93 | 100 % / 1.93 |
| F4 | AS19: 100 % / 2.18 | AS19(-1.00) (LP round 0) | 100 % / 2.17 | 100 % / 2.17 |
| F5 | AS48: 100 % / 1.28 | AS38(-0.15) AS40(-0.02) AS42(+0.47) AS43(+0.06) AS44(-0.30) AS45(+0.22) AS46(+0.22) AS47(+1.00) AS48(-0.31) (LP round 0) | 34 % / 0.73 | 34 % / 0.73 |
| F6 | AS17: 100 % / 2.23 | AS17(-1.00) (LP round 0) | 100 % / 2.23 | 100 % / 2.23 |
| F7 | AS21: 100 % / 1.05 | AS25(-0.10) AS26(-0.44) AS27(-0.41) AS30(+0.19) AS33(+1.00) (LP round 0) | 100 % / 1.16 | 100 % / 1.15 |
| F8 | AS14: 100 % / 1.96 | AS13(-0.62) AS14(-1.00) (LP round 0) | 100 % / 1.87 | 100 % / 1.87 |
| F9 | AS24: 8 % / 0.80 | AS13(-0.50) AS24(-1.00) (NEURON search #1) | 8 % / 0.81 | 8 % / 0.81 |
| F10 | AS36: 100 % / 3.22 | AS36(-1.00) (LP round 0) | 100 % / 3.24 | 100 % / 3.24 |

*selective* = largest fraction of the target recruited while every other fascicle stays below 10 %, with no
contact above 8 nC. *Margin* M = I10(first other fascicle) / I90(target): M > 1 means 90 % of the target is
recruited before 10 % of any other fascicle, and a larger M leaves more room for model errors.

![Recruitment with the final patterns](../part4/fig2_recruitment_patterns.png)

![Single contact versus pattern](../part4/fig3_single_vs_pattern.png)

What the patterns achieve:

- **For 7 fascicles the optimiser returns one dominant cathode.** For F2, F3, F4, F6 and F10 it is exactly the
  best single contact, and the margins agree within the 2 % search tolerance. For F1 (AS46 with two weak helper
  cathodes) and F8 (AS14 + AS13) the margin is 3–5 % *lower* than with the best single contact. Where one
  contact already recruits a fascicle fully with M ≈ 1.6–3.2, a pattern has little left to add.
- **F7 is the only real gain.** Three cathodes at station +4.3 mm (AS25, AS26, AS27) plus two anodes, AS30 at
  the same station and AS33 at +6.3 mm (the strongest contact of the pattern), raise the margin from 1.05 to
  1.16. F7 can then be recruited to 90 % with 10 % more headroom before the next fascicle starts.
- **F5: the best single contact (AS48, M = 1.28) beats every pattern found.** The LP pattern (9 contacts)
  reaches only 34 %.
- **F9 stays out of reach.** No pattern recruits more than 1 of its 13 fibre lines before F3 reaches 10 %.
  This holds for the LP (all 48 contacts), its three refinement rounds and all 66 two-contact candidates
  tested directly in NEURON. From every contact near F9, F3 is reached at almost the same current (AS24: 29.1
  versus 28.6 µA), and neither a second cathode nor an anode at the same or the adjacent station separates
  them. Part 2 gives the geometric reason: the smallest fascicles rarely get a pad inside or next to them.
- **Charge.** The fully selective patterns recruit 90 % of their target with at most 3.6 nC on the most loaded
  contact (F7), well inside the 8 nC design limit.
- **Exact solve.** For the single-contact patterns the exact solve reproduces the superposed thresholds exactly (every threshold identical), which validates the exact pipeline. For the multi-contact patterns the median threshold change is 0.01–0.6 % and the margin changes by 0 to −3 %; the selective recruitment is unchanged for every pattern. Superposition with insulating idle contacts is therefore an adequate approximation for these patterns.

![NEURON in the loop](../part4/fig4_refinement_rounds.png)

![Exact solve versus superposition](../part4/fig5_exact_vs_superposed.png)

## 6. Errors and uncertainty

All values are in `results/stats/uncertainty.xlsx` (`scripts/stats/stats_uncertainty.py`). Three kinds of
error are kept apart.

**Numerical** (how exactly the model was solved):

- current balance ≤ 1.4·10⁻⁸ %, and potential spread over a pad 0.016–0.15 %;
- mesh error on R 2–3 % (R is low; no plateau), on the potential along the fibres < 1 %, and Gmsh
  run-to-run noise ≈ 1 % (`docs/numerical_accuracy.md`);
- threshold search +1 ± 1 % (bisection to 2 %);
- recruitment fractions are resolved in steps of 1/112 (F1) to 1/7 (F10);
- reciprocity of the mutual resistances: median 0.7 %, 95th percentile 15 %. For one linear system it would be
  exactly 0. Here each single-contact solve has its own system, because the idle contacts are insulating, so
  this number also measures the superposition error. Part 4 checked it directly with the exact solves.

**Statistical** (95 % confidence intervals):

| Quantity | Estimate | 95 % CI | Method |
|---|---|---|---|
| median th10 of the target | 1.52 nC | 1.42–1.76 | bootstrap over contacts |
| mean R: in fascicle / epineurium / cuff | 11.0 / 16.5 / 32.6 kΩ | 10.4–11.6 / 16.0–16.9 / 30.9–34.5 | bootstrap |
| power-law exponent b | −0.569 | −0.576 to −0.561 | cluster bootstrap over contacts |
| rheobase AS5 / AS28 | 6.7 / 7.3 µA | 6.2–7.3 / 6.7–7.9 | OLS, t(4) |
| chronaxie AS5 / AS28 | 247 / 275 µs | 206–287 / 233–317 | OLS, error propagation |
| feasibility never / low | 0 / 90 % | 0–11 / 74–97 | Wilson |
| median pads in fascicle, low → always | 13 → 17 | 10–15 → 13–21.5 | cluster bootstrap over patients |
| ICC(1), pads in fascicle | 0.87 | 0.61–0.94 | bootstrap over patients |

**Model inputs** (how much the results move when an unsupported input changes):

- PDMS conductivity 10⁻³ / 10⁻¹ S/m: R falls by 14–18 % / 35–73 %;
- sleeve 36 / 22 mm: R falls by 5–9 % / 13–19 %;
- grounded end planes: R changes by < 0.5 %;
- fibre diameter 5.7 → 16 µm: thresholds fall 2.0–2.8×, and the selective window shrinks (12.2 → 4.4 for AS28);
- pulse width 20 → 1000 µs: the charge rises ×5.

Every model-input effect except the end planes is larger than the numerical errors. The uncertainty on the
absolute values therefore comes from the inputs, not from the numerics.

## 7. Limitations

**Model (all parts)**

- *Thresholds are optimistic* (3.5–4× below the human benchmark). Likely causes, none of which is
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

- The generator pins the largest fascicle, the total fascicle area and the nerve outline, so the patient effect
  found here is a lower bound.
- 10 patients × 3 random streams.
- A 20 mm path limit for the study (production 80 mm).
- The FEM of part 2 uses the activating function only, on the 32 shank contacts.
- The infeasibility of *never* follows from the acceptance rule of the insertion model (four pads inside, wall
  to wall).

**Parts 3 and 4**

- One patient (UA01). Part 2 shows that the patient matters, so the coverage is specific to this anatomy and
  insertion.
- Monophasic pulses, all contacts with the same 50 µs pulse.
- The pattern search was exhaustive only within its space: an LP over all 48 contacts (limited by the
  activating-function surrogate), and two-contact patterns tested directly in NEURON. Patterns with three or
  more contacts searched in NEURON, interleaved pulses or pre-pulses were not explored.

## 8. Conclusions

- **The model gives a consistent and numerically sound picture of the electrode.** The solves conserve current
  to 10⁻⁸ %, the mesh error is a few per cent, and the main conclusions do not depend on the numerics. The
  remaining uncertainty lies in the model inputs, above all the PDMS conductivity and the fibrous capsule.
- **The impedance tells where a pad is.** A shank pad inside a fascicle has about 11 kΩ, in the epineurium
  about 17 kΩ, and a cuff pad about 33 kΩ. A 14.5 kΩ threshold classifies 99 % of the shank pads correctly in
  six different anatomies and insertions. A measured impedance (after subtracting the interface impedance,
  which the model does not include) could therefore confirm after implantation which pads ended up inside a
  fascicle.
- **Single contacts already select almost every fascicle, safely.** In UA01, 9 of 10 fascicles can be
  recruited completely while every other fascicle stays below 10 %, with at most 5.9 nC per phase. That is
  below the most conservative platinum limit and far below the Shannon limit. The absolute thresholds are
  probably 3.5–4 times too low, so the real charge would be closer to the 8 nC limit. This is the main safety
  margin to verify experimentally.
- **Free multi-contact patterns add little on this anatomy, and they do not reach the missing fascicle.** A
  pattern improved the robustness of F7 (margin 1.05 → 1.16). Everywhere else the best single contact was
  already the best pattern found. F9 could not be recruited selectively by any pattern tested. The limit is
  geometric rather than electrical (for the patterns tested): F9 is the second smallest fascicle and lies where every pad that reaches it
  reaches F3 at the same current.
- **The activating function is a good ranking tool but not a design tool.** It picks the right target for 48/48
  single contacts, but thresholds scale as AF<sup>−0.57</sup> rather than AF<sup>−1</sup>, and it fails for
  multi-contact patterns (12–150 % threshold error, worst with anodes). Pattern design needs the fibre model in the loop.
- **Whether every fascicle can be reached depends more on the patient and the insertion than on the stimulation
  strategy.** The patient explains 87 % of the variance in pads inside a fascicle. The smallest fascicles almost
  never get a pad, whatever the pierce probability, and without piercing the lead cannot be placed at all. To
  reach all fascicles, the electrode layout or the insertion (more shanks, or pads placed for the small
  fascicles) matters more than the choice of pattern.

## 9. Files and reproducing

| Folder | Content |
|---|---|
| `results/stats/part1/` | `part1_model_values.xlsx`, `part1_contacts.csv`, `contacts_fem.csv`, `mutual_resistance_kOhm.csv`, fig1–fig7 |
| `results/stats/part2/` | `part2_toy_experiments.xlsx`, fig1–fig9; raw data in `mc/` (Monte Carlo) and `fem/` (FEM runs) |
| `results/stats/part3/` | `part3_activation.xlsx`, `part3_contacts.csv`, `part3_fascicles.csv`, fig1–fig9; raw NEURON thresholds in `raw/` |
| `results/stats/part4/` | `part4_patterns.xlsx`, `patterns_final.csv`, fig1–fig5, raw data in `raw/`; `pattern_profiles_exact.h5` (22 MB, regenerated by `stats_part4_exact.m`, not versioned) |
| `results/stats/uncertainty.xlsx` | error budget (numerical, statistical, model inputs) |
| `results/stats/report/` | this report (`report.md`, self-contained `report.html`), LaTeX version (`latex/report.tex` with `latex/figures/`, compiled as `latex/Report.pdf`; `stats_report_latex.py` also writes `report_latex.zip` for Overleaf, not versioned) |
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
python scripts/stats/stats_part4_patterns_run.py steer --targets 9 --workers 7           (about 40 min)
python scripts/stats/stats_part4_analyse.py
matlab -batch "setup_paths; addpath('scripts/stats'); stats_part4_exact"
python scripts/stats/stats_part4_patterns_run.py exact --workers 7
python scripts/stats/stats_part4_analyse.py
python scripts/stats/stats_uncertainty.py
python scripts/stats/stats_report_html.py
python scripts/stats/stats_report_latex.py
```
