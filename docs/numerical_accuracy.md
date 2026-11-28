# Numerical accuracy and sensitivity of the 3D model

How much the FEM results depend on the mesh and on three unsupported modelling choices (PDMS
conductivity, sleeve length, end-plane boundary condition). The first results come from Marco's branch
`cuff-oval-viewer-convergence` (commit 274b485, 2026-11-26; his report `report/PW6_final_report.html` on
that branch), imported here on 2026-11-28. His model is the same Gmsh model as ours (D-14: same mesher,
element sizes, perineurium thin layer, pcg solver), with three differences: virtual patient V001
instead of UA01, a 60 mm nerve instead of 70 mm, and grounded end planes instead of insulated (D-17).
The mesh conclusions carry over to our model because the element sizes are the same. The end-plane
result depends on the boundary condition and is re-run on our model below.

## 1. Element size on the pad edges (Marco, on his earlier geometry with circular fascicles)

Current crowds on the edges and corners of a flat pad. A coarse mesh smooths the crowding, the pad
behaves as if it were wider, and the access resistance R is underestimated. Only the element size on the
pad edges (`p.mesh3d.hEdge_m`) was changed:

| Edge element size | Tetrahedra | R AS1 (kΩ) | R AS5 (kΩ) | R AS17 (kΩ) |
|---|---|---|---|---|
| none (no edge refinement) | 548,832 | 16.54 | 31.46 | 30.62 |
| 10 µm | 556,982 | 16.89 | 32.94 | 32.05 |
| 5 µm | 563,596 | 16.94 | 33.02 | 31.90 |
| 2.5 µm | 569,263 | 16.93 | 33.01 | 31.95 |

R stops changing below 5 µm (< 0.5 %); without edge refinement it was 2 % (shank pad AS1) to 5 % (cuff
pad AS5) too low. Production uses 5 µm on all 48 pads since D-14 (`p.mesh3d.hEdge_m = 5 um`).

## 2. Global refinement (Marco, current Gmsh geometry, edge size fixed at 5 µm)

All other element sizes multiplied by 1.4 per level (0.97, 1.25, 1.74, 2.83 million tetrahedra; the
third is the production density):

| Pad | R (kΩ), coarse → fine | change in the last step |
|---|---|---|
| AS1 (shank) | 16.6 → 17.2 → 17.7 → 18.2 | 2.5 % |
| AS5 (cuff) | 30.7 → 31.8 → 32.6 → 33.4 | 2.3 % |
| AS17 (cuff) | 30.5 → 31.9 → 32.9 → 33.8 | 2.5 % |

- **Potential away from the pad:** its shape agrees on all meshes, and the potential on a line 0.3 mm
  from the pad changes by < 1 % in the last step.
- **Access resistance:** it still rises by 2–2.5 % per refinement with no plateau. The production value
  is about 2–3 % below the finest mesh, and no extrapolation is possible (no usable observed order).
- **Field and activating function:** the axial field and the activating function are noisier,
  because they are derivatives of a piecewise-linear potential.
- **Mesh-to-mesh noise:** Gmsh run-to-run variation alone moves R by about 1 %.

**For our model:** same element sizes, so expect the same: access resistances 2–3 % below the converged
value, potentials (and so the activating function along the fibres) within about 1 %. The study can be
repeated on our model with `scripts/run_convergence_3d.m` (Marco's method plus a remeshing noise floor
and the GCI error estimate; levels ×1.69 … ×0.77, ~1–1.5 h).

## 3. PDMS conductivity, sleeve length and end planes (Marco, his model: 60 mm, grounded ends)

| Case | R AS1 (kΩ) | R AS5 | R AS17 | current to the end planes | current to the muscle surface |
|---|---|---|---|---|---|
| PDMS insulator, sleeve 50 mm (baseline) | 18.0 | 32.7 | 33.1 | 69 % | 31 % |
| PDMS 10⁻³ S/m | 15.4 | 28.7 | 28.2 | 10 % | 90 % |
| PDMS 10⁻¹ S/m | 13.1 | 7.7 | 7.4 | 4 % | 96 % |
| sleeve 36 mm | 16.7 | 31.7 | 31.9 | 24 % | 76 % |
| sleeve 22 mm | 15.2 | 29.5 | 30.7 | 7 % | 93 % |
| end planes insulated | 18.0 | 32.8 | 33.1 | 10 % | 90 % |

- **PDMS conductivity:** a conductive (filled) PDMS would lower the cuff-pad resistance by 12 %
  (10⁻³ S/m) up to 76 % (10⁻¹ S/m), far more than the mesh error. Which PDMS the device uses must be
  asked.
- **Sleeve length:** a shorter sleeve lowers R by up to ~10 % (22 mm).
- **End planes:** the boundary condition does not change R. It changes where the current leaves the
  model: with grounded ends and a 50 mm insulating sleeve, most of it leaves through the end planes.
  This is the current path that made the cut fibre ends fire under an anode in our block study (D-17).

**On our model:** `scripts/run_pdms_sensitivity_3d.m` (ported 2026-11-28 onto build3DModel /
solve3DContacts) runs the same cases on UA01 (70 mm, insulated ends as baseline, grounded ends as one
case) for AS1, AS2 and AS5. Results: `results/sensitivity3d/pdms_sensitivity.csv` / `.png`; summary in §4.

## 4. Results of the sensitivity study on our model

Run on 2026-11-28 (`scripts/run_pdms_sensitivity_3d.m`, UA01, 70 mm; the baseline reproduces the
production resistances exactly because it reuses the production mesh). R in kΩ, change from the baseline
in brackets:

| Case | AS1 (shank) | AS2 (shank) | AS5 (cuff) | current through the end planes |
|---|---|---|---|---|
| baseline: PDMS 10⁻⁷ S/m, sleeve 50 mm, end planes insulated | 14.89 | 17.65 | 26.77 | 0 % |
| PDMS 10⁻³ S/m | 12.25 (−18 %) | 15.05 (−15 %) | 23.09 (−14 %) | 0 % |
| PDMS 10⁻¹ S/m | 8.76 (−41 %) | 11.56 (−35 %) | 7.20 (−73 %) | 0 % |
| sleeve 36 mm | 13.60 (−9 %) | 16.39 (−7 %) | 25.50 (−5 %) | 0 % |
| sleeve 22 mm | 12.07 (−19 %) | 14.89 (−16 %) | 23.20 (−13 %) | 0 % |
| end planes grounded | 14.86 (−0.2 %) | 17.58 (−0.4 %) | 26.77 (−0.0 %) | 34 % |

(the current balance error is below 10⁻⁸ % in every case)

What this says:
- **Same picture as Marco's model.** The PDMS conductivity dominates: a conductive PDMS lowers every
  resistance, the cuff pad most (−73 % at 10⁻¹ S/m, because the sleeve it rests on then conducts). The
  type of PDMS of the device is the most important missing datum for the access resistances.
- **Sleeve length matters more here than on Marco's model:** up to −19 % at 22 mm. The current leaves the
  sleeved part of the nerve through the sleeve ends, so a shorter sleeve shortens that path.
- **End planes:** grounded or insulated changes R by < 0.5 % (the same mesh-noise level as §2), but with
  grounded planes a third of the current leaves through the cut ends of the model nerve. That is the
  artefact behind D-17 (fibres firing at their cut ends under an anode); insulated planes avoid it and
  leave R unchanged.
- **Size of these effects:** every one except the end planes is larger than the mesh error (2–3 %). The
  remaining uncertainty on the resistances comes from the model inputs, not from the numerics.
