"""Statistical study, part 1: every quantity the solved 3D model gives, per contact and per fascicle.

Inputs
    results/stats/part1/contacts_fem.csv and mutual_resistance_kOhm.csv (stats_part1_fem_extract.m: access
    resistance, checks, field exposure, 48 x 48 mutual resistance), the fibre profiles
    (results/block/UA01_fibre_profiles.h5: FEM potential along 402 fibre lines for 1 A on each of the 48
    contacts) and the viewer geometry (fascicle outlines).
What it computes
    - activating function (AF) along every fibre line for a cathodic pulse, second difference over one
      internode of the 10 um MRG fibre (1.15 mm), maximum along the fibre [V/m^2 per uA];
    - per contact and fascicle: the AF reached by 10 % of the fascicle's fibres (AF10, the 10 %-of-fibres
      recruitment criterion of Zelechowski 2020 applied to the drive) and by 50 % (AF50);
    - per contact: the fascicle it drives most (target), the selectivity index SI = AF10(target) /
      AF10(second fascicle) (> 1: the target is reached first; the larger, the wider the selective window);
    - per fascicle: how many contacts have it as their target, the best SI among them (coverage: can every
      fascicle be reached selectively?);
    - safety (field): the current at which the most exposed 1e-3 mm^3 of any tissue reaches 100, 300, 1000,
      3000 V/cm, and the current at which the field across the perineurium reaches 1000 V/cm at its most
      exposed point; charge limits of a 0.2 x 0.2 mm contact (Shannon k = 1.75, platinum CIC).
Outputs (results/stats/part1/): part1_model_values.xlsx and figures fig1_* ... fig7_*.png
Run: python scripts/stats/stats_part1_analyse.py      (a few seconds)
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from stats_common import (FASCICLE_CMAP, OKABE_ITO, STATS_DIR, activating_function, load_geometry,
                          load_profiles, save, set_style, write_workbook)

OUT = STATS_DIR / "part1"
INTERNODE_M = 1.15e-3            # MRG 10 um fibre (McIntyre 2002, MRG_TABLE in src/block/mrg_fibre.py)
CONTACT_AREA_CM2 = 0.02 * 0.02   # 0.2 x 0.2 mm face (sites.mat)
SHANNON_K = 1.75                 # Shannon 1992 via Tovbis 2026 (docs/parameters.md), indicative for small contacts
PT_CIC_UC_CM2 = (20.0, 100.0, 300.0)  # platinum charge-injection capacity, low / mid / high [uC/cm^2] (slides 08)
PW_S = 50e-6                     # reference pulse width (Zelechowski 2020)
FIELD_LEVELS_VCM = [100, 300, 1000, 3000]


def location_class(row) -> str:
    """'cuff', 'shank in a fascicle' or 'shank in the epineurium' (from the FEM location string)."""
    if row["type"] == "cuff":
        return "cuff"
    return "shank in a fascicle" if "F" in row["location"] else "shank in the epineurium"


def main() -> None:
    set_style()
    C = pd.read_csv(OUT / "contacts_fem.csv")
    Rm = pd.read_csv(OUT / "mutual_resistance_kOhm.csv", index_col=0)
    P = load_profiles()
    G = load_geometry()
    ids = P["contact"]
    assert list(ids) == list(C.contact), "contact order of the profiles and of the FEM table differ"
    fas = P["fascicle"]
    F_ids = np.unique(fas)

    # --- fascicles of the reference patient ---------------------------------------------------------------
    rows = []
    for k, f in enumerate(G["fascicles"], start=1):
        o = np.asarray(f["outline"])                             # mm
        area = 0.5 * abs(np.dot(o[:, 0], np.roll(o[:, 1], 1)) - np.dot(o[:, 1], np.roll(o[:, 0], 1)))
        rows.append({"fascicle": k, "x_mm": f["x"], "y_mm": f["y"], "area_mm2": area,
                     "equivalent_radius_mm": np.sqrt(area / np.pi), "perineurium_um": f["tPeri_um"],
                     "fibre_lines": int(np.sum(fas == k))})
    FT = pd.DataFrame(rows).set_index("fascicle")

    # --- activating function per contact and fibre ----------------------------------------------------------
    AF = activating_function(P["V"], P["z_m"], INTERNODE_M)          # (48, nFib, nZ) V/m^2 per A
    afmax = np.nanmax(AF, axis=2) * 1e-6                              # max along each fibre, per uA
    AF10 = pd.DataFrame({f"F{k}": [np.quantile(afmax[c, fas == k], 0.9) for c in range(len(ids))] for k in F_ids},
                        index=pd.Index(ids, name="contact"))
    AF50 = pd.DataFrame({f"F{k}": [np.quantile(afmax[c, fas == k], 0.5) for c in range(len(ids))] for k in F_ids},
                        index=pd.Index(ids, name="contact"))
    srt = np.sort(AF10.values, axis=1)[:, ::-1]
    C["location_class"] = C.apply(location_class, axis=1)
    C["target_fascicle"] = [int(AF10.columns[i][1:]) for i in np.argmax(AF10.values, axis=1)]
    C["AF10_target_Vpm2_per_uA"] = srt[:, 0]
    C["AF10_second_Vpm2_per_uA"] = srt[:, 1]
    C["selectivity_index"] = srt[:, 0] / srt[:, 1]
    C["second_fascicle"] = [int(AF10.columns[np.argsort(-r)[1]][1:]) for r in AF10.values]

    # --- safety: field (per contact) and charge (same for every contact: same area) -------------------------
    Etis = C[["E_endoneurium_Vpm_per_uA", "E_epineurium_Vpm_per_uA", "E_muscle_Vpm_per_uA"]].max(axis=1)
    C["most_exposed_tissue"] = C[["E_endoneurium_Vpm_per_uA", "E_epineurium_Vpm_per_uA", "E_muscle_Vpm_per_uA"]
                                 ].idxmax(axis=1).str.replace("E_", "").str.replace("_Vpm_per_uA", "")
    for L in FIELD_LEVELS_VCM:
        C[f"I_1e-3mm3_at_{L}Vpcm_uA"] = (L * 100) / Etis                 # V/cm -> V/m
    C["I_perineurium_peak_1000Vpcm_uA"] = 1e5 / C["E_perineurium_peak_Vpm_per_uA"]
    q_shannon_uC = np.sqrt(10 ** SHANNON_K * CONTACT_AREA_CM2)          # D*Q = 10^k, D = Q/A
    limits = pd.DataFrame([
        {"limit": "Shannon k = 1.75 (tissue damage)", "charge_per_phase_nC": q_shannon_uC * 1e3,
         "charge_density_uC_cm2": q_shannon_uC / CONTACT_AREA_CM2,
         "current_at_50us_uA": q_shannon_uC * 1e-6 / PW_S * 1e6, "source": "Shannon 1992 via Tovbis 2026; fitted on macro-electrodes"},
        *[{"limit": f"platinum CIC {cic:g} uC/cm^2", "charge_per_phase_nC": cic * CONTACT_AREA_CM2 * 1e3,
           "charge_density_uC_cm2": cic, "current_at_50us_uA": cic * CONTACT_AREA_CM2 * 1e-6 / PW_S * 1e6,
           "source": "course slides 08 (Pt 0.02-0.3 mC/cm^2); the device's pads are gold, CIC not found"}
          for cic in PT_CIC_UC_CM2]])

    # --- per fascicle: coverage ------------------------------------------------------------------------------
    cov = []
    for k in F_ids:
        own = C[C.target_fascicle == k]
        best = AF10[f"F{k}"].idxmax()
        cov.append({"fascicle": k, "contacts_with_it_as_target": len(own),
                    "best_SI_as_target": own.selectivity_index.max() if len(own) else np.nan,
                    "best_contact_by_SI": int(own.loc[own.selectivity_index.idxmax(), "contact"]) if len(own) else np.nan,
                    "strongest_contact": int(best), "AF10_strongest_Vpm2_per_uA": AF10.loc[best, f"F{k}"]})
    COV = FT.join(pd.DataFrame(cov).set_index("fascicle"))

    # --- workbook ----------------------------------------------------------------------------------------------
    cols = ["contact", "type", "station", "z_mm", "radius_mm", "theta_deg", "location", "location_class",
            "R_access_kOhm", "target_fascicle", "AF10_target_Vpm2_per_uA", "second_fascicle",
            "AF10_second_Vpm2_per_uA", "selectivity_index", "most_exposed_tissue",
            "E_endoneurium_Vpm_per_uA", "E_epineurium_Vpm_per_uA", "E_muscle_Vpm_per_uA",
            "E_perineurium_peak_Vpm_per_uA"] + [f"I_1e-3mm3_at_{L}Vpcm_uA" for L in FIELD_LEVELS_VCM] + \
           ["I_perineurium_peak_1000Vpcm_uA", "V_spread_pct", "current_balance_err_pct"]
    summ = C.groupby("location_class").agg(n=("contact", "size"), R_mean_kOhm=("R_access_kOhm", "mean"),
                                            R_sd_kOhm=("R_access_kOhm", "std"), R_min_kOhm=("R_access_kOhm", "min"),
                                            R_max_kOhm=("R_access_kOhm", "max"),
                                            SI_median=("selectivity_index", "median"),
                                            SI_max=("selectivity_index", "max"))
    readme = [
        ("What", "Part 1 of the statistical study: every quantity of the solved 3D model of patient UA01 (Gmsh model, "
                 "70 mm nerve, 48 contacts, lateral surface grounded, end planes insulated). One unit current per contact; "
                 "the model is linear, so every value scales with the current."),
        ("Source", f"results/main3d/UA01_3d.mat (FEM) and {P['source']} (fibre profiles: 402 fibre lines on a 0.1 mm grid "
                   "inside the fascicles)."),
        ("contacts", "One row per contact. type: shank (intraneural pad on the PDMS lead) or cuff (pad on the nerve surface); "
                     "station -4..+4; z, radius, polar angle of the centre; location: tissue crossed by the contact mid-line."),
        ("R_access_kOhm", "Access resistance V_contact / I: the 'impedance' of the contact in this purely resistive, quasi-static "
                          "model (no electrode-tissue interface, no capacitance). Mesh error about -2 to -3 % "
                          "(docs/numerical_accuracy.md)."),
        ("AF10 / AF50", "Activating function for a CATHODIC pulse, second difference of the potential over one internode "
                        "(1.15 mm, 10 um MRG fibre), maximum along each fibre, per uA [V/m^2 per uA]. AF10 = value reached by "
                        "10 % of the fibres of the fascicle (90th percentile), AF50 = median fibre. A higher AF means a lower "
                        "threshold; the real thresholds come from NEURON in part 3."),
        ("target_fascicle / selectivity_index", "Fascicle with the highest AF10 for that contact, and AF10(target) / AF10(second). "
                                                "SI > 1: the target is reached before any other fascicle; SI = 2: twice the "
                                                "drive, a wide selective window."),
        ("E_*_Vpm_per_uA", "Field |E| reached in the most exposed 1e-3 mm^3 of that tissue (src/safety/fieldExposure.m), per uA. "
                           "Perineurium: the largest field across the 14 um layer at any point (jump of V / thickness)."),
        ("I_1e-3mm3_at_*", "Current [uA] at which the most exposed 1e-3 mm^3 of ANY tissue reaches that field (100-3000 V/cm). "
                           "Electroporation of nerve tissue is of the order of hundreds of V/cm (exact threshold not found: "
                           "docs/parameters.md). Linear model: valid only below that level."),
        ("charge_limits", "Charge limits of a 0.2 x 0.2 mm contact (same for all 48): Shannon (tissue damage, indicative) and "
                          "platinum CIC (electrode). The pads of the device are gold; its CIC is not known."),
        ("AF10_per_fascicle / AF50_per_fascicle", "48 x 10 matrices (contact x fascicle), V/m^2 per uA."),
        ("mutual_resistance", "48 x 48 transfer resistance [kOhm]: row = contact injecting 1 A, column = mean potential of the "
                              "observed contact. Diagonal = access resistance. Symmetric up to the mesh (reciprocity)."),
        ("fascicles", "The 10 fascicles of UA01: centre, area, equivalent radius, perineurium thickness, number of fibre "
                      "lines; and coverage: how many contacts have it as target, best SI, strongest contact."),
        ("summary_by_class", "Access resistance and selectivity grouped by location class."),
    ]
    write_workbook(OUT / "part1_model_values.xlsx",
                   {"contacts": C[cols], "summary_by_class": summ, "charge_limits": limits,
                    "AF10_per_fascicle": AF10, "AF50_per_fascicle": AF50, "mutual_resistance": Rm,
                    "fascicles": COV}, readme)
    C[cols].to_csv(OUT / "part1_contacts.csv", index=False)

    # --- figures -----------------------------------------------------------------------------------------------
    cls_col = {"shank in a fascicle": OKABE_ITO[2], "shank in the epineurium": OKABE_ITO[0], "cuff": OKABE_ITO[1]}
    x = np.arange(len(C))

    # fig 1: access resistance of every contact
    fig, ax = plt.subplots(figsize=(15, 5.5))
    ax.bar(x, C.R_access_kOhm, color=[cls_col[c] for c in C.location_class], edgecolor="k", lw=0.4)
    for s in range(1, 8):
        ax.axvline(6 * s - 0.5, color="grey", lw=0.8, ls="--")
    ax.set_xticks(x, [str(i) for i in C.contact], fontsize=9)
    for s, st in enumerate(sorted(C.station.unique())):
        ax.text(6 * s + 2.5, C.R_access_kOhm.max() * 1.06, f"station {st:+d}", ha="center", fontsize=11)
    ax.set(xlabel="contact (AS id)", ylabel="access resistance [kΩ]", ylim=(0, C.R_access_kOhm.max() * 1.14),
           title="Access resistance of the 48 contacts (UA01, 1 µA, purely resistive model)")
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=v, ec="k") for v in cls_col.values()],
              labels=list(cls_col), loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=3, framealpha=0.95)
    save(fig, OUT / "fig1_access_resistance.png")

    # fig 2: distribution of R by class
    fig, ax = plt.subplots(figsize=(8, 5.5))
    order = list(cls_col)
    data = [C.R_access_kOhm[C.location_class == c] for c in order]
    ax.boxplot(data, widths=0.5, showfliers=False)
    rng = np.random.default_rng(0)
    for i, d in enumerate(data, start=1):
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(d)), d, color=cls_col[order[i - 1]], edgecolor="k", s=45, zorder=3)
    ax.set_xticks(range(1, 4), [f"{c}\n(n = {len(d)})" for c, d in zip(order, data)])
    ax.set(ylabel="access resistance [kΩ]", title="Access resistance by contact position")
    save(fig, OUT / "fig2_resistance_by_class.png")

    # fig 3: mutual resistance matrix
    fig, ax = plt.subplots(figsize=(10, 8.5))
    im = ax.imshow(Rm.values, cmap="viridis", norm=LogNorm(vmin=max(Rm.values.min(), 1e-2), vmax=Rm.values.max()))
    for s in range(1, 8):
        ax.axhline(6 * s - 0.5, color="w", lw=0.6)
        ax.axvline(6 * s - 0.5, color="w", lw=0.6)
    ax.set_xticks(np.arange(2.5, 48, 6), [f"{st:+d}" for st in sorted(C.station.unique())])
    ax.set_yticks(np.arange(2.5, 48, 6), [f"{st:+d}" for st in sorted(C.station.unique())])
    ax.set(xlabel="observed contact (grouped by station, 6 contacts each)", ylabel="injecting contact (station)",
           title="Mutual resistance R_ij = V_j / I_i [kΩ]")
    ax.grid(False)
    cb = fig.colorbar(im, ax=ax, label="mutual resistance [kΩ] (log scale)")
    cb.ax.yaxis.set_major_locator(plt.FixedLocator([1, 2, 3, 5, 7, 10, 15, 20, 30, 40]))
    cb.ax.yaxis.set_major_formatter(plt.FormatStrFormatter("%g"))
    cb.ax.yaxis.set_minor_formatter(plt.NullFormatter())
    ticks = [t for t in (2, 3, 5, 7, 10, 15, 20, 30, 40) if Rm.values.min() <= t <= Rm.values.max()]
    cb.set_ticks(ticks, labels=[str(t) for t in ticks])
    save(fig, OUT / "fig3_mutual_resistance.png")

    # fig 4: AF10 contact x fascicle
    fig, ax = plt.subplots(figsize=(9, 13))
    A = AF10.values
    im = ax.imshow(A, aspect="auto", cmap="magma", norm=LogNorm(vmin=max(np.nanmin(A[A > 0]), A.max() / 1e4), vmax=A.max()))
    ax.scatter(np.argmax(A, axis=1), np.arange(len(A)), marker="o", s=40, facecolor="none", edgecolor="cyan", lw=1.5,
               label="target (highest AF10)")
    ax.set_xticks(range(A.shape[1]), AF10.columns)
    ax.set_yticks(range(len(A)), [f"AS{i} ({t[0]})" for i, t in zip(C.contact, C.type)], fontsize=8.5)
    for s in range(1, 8):
        ax.axhline(6 * s - 0.5, color="w", lw=0.6)
    ax.set(xlabel="fascicle", title="Drive of every contact on every fascicle\nAF10 (10 % of the fibres), cathodic, per µA")
    ax.grid(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.065), framealpha=0.95)   # below the x label
    cb = fig.colorbar(im, ax=ax, label="AF10 [V/m² per µA] (log scale)", shrink=0.6)
    cb.ax.yaxis.set_major_locator(plt.FixedLocator([20, 50, 100, 200, 500, 1000, 2000, 5000]))
    cb.ax.yaxis.set_major_formatter(plt.FormatStrFormatter("%g"))
    cb.ax.yaxis.set_minor_formatter(plt.NullFormatter())
    save(fig, OUT / "fig4_AF10_contact_by_fascicle.png")

    # fig 5: selectivity index per contact, coloured by target
    cmap = plt.get_cmap(FASCICLE_CMAP)
    fig, ax = plt.subplots(figsize=(15, 5.5))
    ax.bar(x, C.selectivity_index, color=[cmap((t - 1) % 10) for t in C.target_fascicle], edgecolor="k", lw=0.4)
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(plt.FixedLocator([1, 1.5, 2, 3, 5, 10, 15, 20]))
    ax.yaxis.set_major_formatter(plt.FormatStrFormatter("%g"))
    ax.yaxis.set_minor_formatter(plt.NullFormatter())
    ax.axhline(1, color="k", lw=1)
    ax.axhline(2, color="k", lw=1, ls=":")
    ax.text(1.005, 2, "SI = 2", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=11)
    ax.text(1.005, 1, "SI = 1", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=11)
    for s in range(1, 8):
        ax.axvline(6 * s - 0.5, color="grey", lw=0.8, ls="--")
    ax.set_xticks(x, [str(i) for i in C.contact], fontsize=9)
    ax.set(xlabel="contact (AS id); dashed lines separate the stations",
           ylabel="selectivity index AF10(target) / AF10(second)",
           title="Selectivity of every contact (colour = target fascicle)")
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=cmap((k - 1) % 10), ec="k") for k in F_ids],
              labels=[f"F{k}" for k in F_ids], ncol=10, loc="upper center", bbox_to_anchor=(0.5, -0.17), framealpha=0.95)
    save(fig, OUT / "fig5_selectivity_index.png")

    # fig 6: coverage per fascicle
    fig, ax = plt.subplots(figsize=(13, 5.5))
    xf = np.arange(len(F_ids))
    b = ax.bar(xf, COV.best_SI_as_target.fillna(0), color=[cmap((k - 1) % 10) for k in F_ids], edgecolor="k")
    ax.axhline(1, color="k", lw=1)
    for xi, (n, si) in enumerate(zip(COV.contacts_with_it_as_target, COV.best_SI_as_target)):
        ax.text(xi, (si if np.isfinite(si) else 1.0) + 0.4, f"{n} contact{'s' if n != 1 else ''}", ha="center",
                va="bottom", fontsize=10)
    ax.set_xticks(xf, [f"F{k}\n{a:.2f}" for k, a in zip(F_ids, COV.area_mm2)], fontsize=11)
    ax.set_xlabel("fascicle (area in mm²)")
    ax.set(ylabel="best selectivity index among its target contacts",
           title="Can every fascicle be reached selectively? (0 = no contact has it as target)")
    save(fig, OUT / "fig6_fascicle_coverage.png")

    # fig 7: field safety currents vs charge limits at 50 us
    fig, ax = plt.subplots(figsize=(15, 5.5))
    for L, c in zip([100, 1000], [OKABE_ITO[0], OKABE_ITO[3]]):
        ax.scatter(x, C[f"I_1e-3mm3_at_{L}Vpcm_uA"], color=c, edgecolor="k", s=40, zorder=3,
                   label=f"1e-3 mm³ of tissue above {L} V/cm")
    ax.scatter(x, C.I_perineurium_peak_1000Vpcm_uA, marker="^", color=OKABE_ITO[4], edgecolor="k", s=40, zorder=3,
               label="perineurium above 1000 V/cm at one point")
    for _, r in limits.iterrows():
        ls = "-" if r["limit"].startswith("Shannon") else ":"
        ax.axhline(r.current_at_50us_uA, color="k", ls=ls, lw=1)
        lab = "Shannon k = 1.75" if r["limit"].startswith("Shannon") else r["limit"].replace("platinum CIC ", "Pt CIC ").replace("uC/cm^2", "µC/cm²")
        # Shannon (3.0 mA) and Pt 300 (2.4 mA) are close on a log axis: Shannon label above its line, Pt 300 below
        va = "bottom" if lab.startswith("Shannon") else ("top" if "300" in lab else "center")
        ax.text(1.005, r.current_at_50us_uA, lab, transform=ax.get_yaxis_transform(), ha="left", va=va, fontsize=11)
    ax.set_yscale("log")
    for s in range(1, 8):
        ax.axvline(6 * s - 0.5, color="grey", lw=0.8, ls="--")
    ax.set_xticks(x, [str(i) for i in C.contact], fontsize=9)
    ax.set(xlabel="contact (AS id)", ylabel="current [µA] (log scale)",
           title="Safety: current at which the field reaches damaging levels\n"
                 "lines: charge limits of a 0.2 × 0.2 mm contact converted to current for a 50 µs pulse")
    ax.legend(loc="upper left", bbox_to_anchor=(0, -0.13), ncol=3, framealpha=0.95)
    save(fig, OUT / "fig7_field_safety.png")
    print(summ.round(2).to_string())
    print(COV[["area_mm2", "contacts_with_it_as_target", "best_SI_as_target", "best_contact_by_SI"]].round(2).to_string())
    print(limits[["limit", "charge_per_phase_nC", "current_at_50us_uA"]].round(1).to_string())


if __name__ == "__main__":
    main()
