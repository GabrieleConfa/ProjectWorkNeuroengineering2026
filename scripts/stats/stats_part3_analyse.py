"""Statistical study, part 3 (analysis): activation of the fascicles with the MRG fibre model.

Input: results/stats/part3/raw/*.csv (stats_part3_activation_run.py): the threshold current of every fibre
line for every contact (10 um MRG, 50 us cathodic pulse, monopolar), plus the fibre-diameter sweep and the
strength-duration runs; part 1 outputs (contact classes, activating function, field-safety currents).

What it computes
    - per contact and fascicle: the current recruiting 10 %, 50 %, 90 % of the fascicle's fibres (th10, th50,
      th90 [uA]) and the charge per phase for the 50 us pulse [nC]; fibres that do not fire up to 2 mA count
      as not recruited;
    - per contact: target = fascicle with the lowest th10; selective window W = th10(second) / th10(target)
      (> 1: the target reaches 10 % before any other fascicle); maximum selective recruitment = fraction of
      the target recruited at the largest current that keeps every other fascicle below 10 %;
    - per fascicle: coverage = best selective recruitment over all contacts (is there a contact that
      activates it alone?), and its lowest th10;
    - validation: th10 of the target in nC against the human median-nerve TIME measurements reported by
      Zelechowski 2020 (5.39 +/- 0.98 nC);
    - activating function vs NEURON: threshold x AFmax should be roughly constant if the AF predicts the
      thresholds; rank correlation of the AF10 of part 1 with th10;
    - fibre diameter (5.7 ... 16 um) and pulse width (strength-duration: rheobase and chronaxie, from the
      linear charge-duration law Q = I_rh * (PW + chronaxie), Weiss);
    - safety: charge needed for 10 % / 90 % of the target against the platinum CIC and Shannon limits, and the
      current at which the field across the perineurium reaches 1000 V/cm (part 1).
Outputs (results/stats/part3/): part3_activation.xlsx and figures fig1_* ... fig9_*.png
Run: python scripts/stats/stats_part3_analyse.py
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from matplotlib.colors import LogNorm
from scipy.stats import spearmanr

from stats_common import FASCICLE_CMAP, OKABE_ITO, STATS_DIR, save, set_style, write_workbook

OUT = STATS_DIR / "part3"
RAW = OUT / "raw"
PW_S = 50e-6
ZEL_MEAN_NC, ZEL_SD_NC = 5.39, 0.98            # Zelechowski 2020 (Petrini 2019), human median nerve, TIME
AREA_CM2 = 0.02 * 0.02
LIMITS = {"Pt CIC 20 µC/cm²": 20 * AREA_CM2 * 1e3, "Pt CIC 100 µC/cm²": 100 * AREA_CM2 * 1e3,
          "Pt CIC 300 µC/cm²": 300 * AREA_CM2 * 1e3, "Shannon k = 1.75": np.sqrt(10 ** 1.75 * AREA_CM2) * 1e3}  # nC


def recruit_current(th: np.ndarray, frac: float) -> float:
    """Current at which `frac` of the fibres are recruited (non-firing fibres = infinite threshold)."""
    t = np.sort(np.where(np.isfinite(th), th, np.inf))
    k = max(1, int(np.ceil(frac * len(t))))
    return float(t[k - 1]) if np.isfinite(t[k - 1]) else np.nan


def recruited(th: np.ndarray, I: float) -> float:
    """Fraction of fibres with threshold <= I."""
    return float(np.mean(np.isfinite(th) & (th <= I)))


def plain_log_ticks(axis, ticks):
    """Log axis with plain-number labels at the given ticks (no 10^n or 6x10^1 labels)."""
    axis.set_major_locator(mticker.FixedLocator(ticks))
    axis.set_major_formatter(mticker.FormatStrFormatter("%g"))
    axis.set_minor_formatter(mticker.NullFormatter())


def main() -> None:
    set_style()
    main_files = sorted(RAW.glob("main_AS*.csv"))
    D = pd.concat([pd.read_csv(f) for f in main_files], ignore_index=True)
    D["charge_nC"] = D.threshold_uA * PW_S * 1e3
    p1 = pd.read_csv(STATS_DIR / "part1" / "part1_contacts.csv").set_index("contact")
    AF10p1 = pd.read_excel(STATS_DIR / "part1" / "part1_model_values.xlsx", sheet_name="AF10_per_fascicle", index_col=0)
    contacts = sorted(D.contact.unique())
    fasc = sorted(D.fascicle.unique())
    nfib = D[D.contact == contacts[0]].groupby("fascicle").size()

    # --- per contact x fascicle -------------------------------------------------------------------------
    th = {q: pd.DataFrame(index=pd.Index(contacts, name="contact"), columns=[f"F{k}" for k in fasc], dtype=float)
          for q in (0.1, 0.5, 0.9)}
    for c in contacts:
        g = D[D.contact == c]
        for k in fasc:
            t = g[g.fascicle == k].threshold_uA.to_numpy()
            for q in th:
                th[q].loc[c, f"F{k}"] = recruit_current(t, q)
    th10 = th[0.1]

    # --- selectivity per contact -----------------------------------------------------------------------------
    rows = []
    for c in contacts:
        r = th10.loc[c].to_numpy(dtype=float)
        order = np.argsort(np.where(np.isfinite(r), r, np.inf))
        tgt, sec = fasc[order[0]], fasc[order[1]]
        g = D[D.contact == c]
        others = [recruit_current(g[g.fascicle == k].threshold_uA.to_numpy(), 0.1) for k in fasc if k != tgt]
        I_sel = np.nanmin(others) * (1 - 1e-9) if np.any(np.isfinite(others)) else 2000.0   # just below 10 % of any other
        rec_sel = recruited(g[g.fascicle == tgt].threshold_uA.to_numpy(), I_sel)
        rows.append({"contact": c, "type": p1.loc[c, "type"], "station": p1.loc[c, "station"],
                     "location_class": p1.loc[c, "location_class"], "R_access_kOhm": p1.loc[c, "R_access_kOhm"],
                     "target_fascicle": tgt, "th10_target_uA": r[order[0]], "th10_target_nC": r[order[0]] * PW_S * 1e3,
                     "th50_target_uA": th[0.5].loc[c, f"F{tgt}"], "th90_target_uA": th[0.9].loc[c, f"F{tgt}"],
                     "second_fascicle": sec, "th10_second_uA": r[order[1]],
                     "selective_window": r[order[1]] / r[order[0]] if np.isfinite(r[order[1]]) else np.inf,
                     "max_selective_recruitment": rec_sel,
                     "target_AF_part1": int(p1.loc[c, "target_fascicle"]),
                     "same_target_as_AF": int(p1.loc[c, "target_fascicle"]) == tgt,
                     "I_perineurium_1000Vpcm_uA": p1.loc[c, "I_perineurium_peak_1000Vpcm_uA"],
                     "I_1e-3mm3_1000Vpcm_uA": p1.loc[c, "I_1e-3mm3_at_1000Vpcm_uA"]})
    S = pd.DataFrame(rows).set_index("contact")
    S["th90_target_nC"] = S.th90_target_uA * PW_S * 1e3
    S["field_margin_at_th90"] = S["I_perineurium_1000Vpcm_uA"] / S.th90_target_uA

    # --- coverage per fascicle --------------------------------------------------------------------------------
    cov = []
    for k in fasc:
        own = S[S.target_fascicle == k]
        best_th10_contact = th10[f"F{k}"].astype(float).idxmin()
        cov.append({"fascicle": k, "fibre_lines": int(nfib[k]), "contacts_with_it_as_target": len(own),
                    "best_selective_recruitment": own.max_selective_recruitment.max() if len(own) else 0.0,
                    "best_contact": int(own.max_selective_recruitment.idxmax()) if len(own) else np.nan,
                    "lowest_th10_uA": th10[f"F{k}"].min(), "contact_with_lowest_th10": int(best_th10_contact)})
    COV = pd.DataFrame(cov).set_index("fascicle")

    # --- AF vs threshold --------------------------------------------------------------------------------------
    D["k_threshold_x_AF"] = D.threshold_uA * D.AFmax_nodes_Vpm2_per_uA        # [V/m^2] at threshold
    rho = [spearmanr(AF10p1.loc[c].to_numpy(), -th10.loc[c].to_numpy(dtype=float), nan_policy="omit").statistic
           for c in contacts]
    S["spearman_AF10_vs_th10"] = rho

    # --- diameter sweep and strength-duration -------------------------------------------------------------------
    diam_rows = []
    for f in sorted(RAW.glob("diam_AS*.csv")) + [RAW / f"main_AS{c:02d}.csv" for c in (2, 28, 5, 17)]:
        if not f.exists():
            continue
        g = pd.read_csv(f)
        c, d = int(g.contact.iloc[0]), float(g.diam_um.iloc[0])
        for k in fasc:
            diam_rows.append({"contact": c, "diam_um": d, "fascicle": k,
                              "th10_uA": recruit_current(g[g.fascicle == k].threshold_uA.to_numpy(), 0.1)})
    DI = pd.DataFrame(diam_rows)
    sd_rows = []
    for f in sorted(RAW.glob("sd_AS*.csv")):
        g = pd.read_csv(f)
        sd_rows.append({"contact": int(g.contact.iloc[0]), "fascicle": int(g.fascicle.iloc[0]),
                        "width_us": float(g.width_us.iloc[0]),
                        "th10_uA": recruit_current(g.threshold_uA.to_numpy(), 0.1),
                        "th50_uA": recruit_current(g.threshold_uA.to_numpy(), 0.5)})
    SD = pd.DataFrame(sd_rows)
    SDfit = []
    for c, g in (SD.groupby("contact") if len(SD) else []):
        w = g.width_us.to_numpy() * 1e-6
        q = g.th50_uA.to_numpy() * 1e-6 * w                                   # charge [C] at the median fibre
        slope, icpt = np.polyfit(w, q, 1)                                      # Q = I_rh * PW + I_rh * chronaxie
        SDfit.append({"contact": c, "fascicle": int(g.fascicle.iloc[0]), "rheobase_uA": slope * 1e6,
                      "chronaxie_us": icpt / slope * 1e6, "fit": "Weiss Q = I_rh (PW + chronaxie), median fibre"})
    SDfit = pd.DataFrame(SDfit)

    # --- workbook ---------------------------------------------------------------------------------------------
    readme = [
        ("What", "Part 3 of the statistical study: activation of the fascicles of UA01 computed with the MRG myelinated "
                 "fibre model (McIntyre 2002) in NEURON, driven by the FEM potential of each contact."),
        ("Fibres", "402 straight fibre lines, one per 0.1 mm grid point inside the fascicles (uniform density: every line "
                   "stands for the same number of axons), 10 um diameter, 68 mm long, a node of Ranvier in the plane of "
                   "the station of the stimulating contact."),
        ("Stimulus", "One cathodic rectangular pulse of 50 us (Zelechowski 2020), monopolar: the current returns to the "
                     "grounded outer boundary of the FEM model. Threshold = smallest current that sends an action potential "
                     "to either end of the fibre (5 mm from the ends); search by doubling + bisection to 2 %; no AP up to "
                     "2 mA -> empty (not recruited)."),
        ("thresholds_all", "Threshold of every fibre for every contact [uA] and the charge per phase [nC]; AFmax_nodes = "
                           "largest activating function at the nodes of that fibre per uA (part-1 definition at the real "
                           "nodes); k = threshold x AFmax = activating function at threshold [V/m^2]."),
        ("th10 / th50 / th90", "Current [uA] recruiting 10 / 50 / 90 % of the fibres of each fascicle (contact x fascicle). "
                               "10 % is the recruitment criterion of Zelechowski 2020."),
        ("contacts", "Per contact: target fascicle (lowest th10), its th10/th50/th90, the second fascicle, the selective window "
                     "W = th10(second)/th10(target), the maximum selective recruitment (fraction of the target recruited "
                     "while every other fascicle stays below 10 %), whether the activating function (part 1) picked the same "
                     "target, the Spearman rank correlation between AF10 and 1/th10 over the 10 fascicles, and the field "
                     "safety margin: current at which the perineurium sees 1000 V/cm divided by th90 of the target."),
        ("fascicles", "Coverage: for each fascicle, how many contacts have it as target, the best selective recruitment over "
                      "all contacts, and the lowest th10 any contact achieves."),
        ("diameter", "th10 [uA] of every fascicle for four contacts and five fibre diameters (5.7, 8.7, 10, 12.8, 16 um)."),
        ("strength_duration", "th10 and th50 of the target fascicle of two contacts for pulse widths 20-1000 us; "
                              "strength_duration_fit: rheobase and chronaxie (Weiss charge-duration law, median fibre)."),
        ("validation", "th10 of the target in nC against 5.39 +/- 0.98 nC (human median nerve, TIME, Petrini 2019 as reported "
                       "by Zelechowski 2020) and the charge limits of a 0.2 x 0.2 mm contact."),
    ]
    # power law threshold = a * AF^b fitted in log-log over every fibre-contact pair (b = -1 would mean that a
    # fixed AF value fires the fibre; |b| < 1 means that a sharp, narrow AF peak needs a larger peak value)
    ok = np.isfinite(D.threshold_uA) & (D.AFmax_nodes_Vpm2_per_uA > 0)
    lx, ly = np.log10(D.AFmax_nodes_Vpm2_per_uA[ok]), np.log10(D.threshold_uA[ok])
    pw_b, pw_la = np.polyfit(lx, ly, 1)
    pw_r2 = 1 - np.sum((ly - (pw_la + pw_b * lx)) ** 2) / np.sum((ly - ly.mean()) ** 2)
    VAL = pd.DataFrame([
        {"quantity": "th10 of the target, all 48 contacts, median [nC]", "value": S.th10_target_nC.median()},
        {"quantity": "th10 of the target, interquartile range [nC]",
         "value": f"{S.th10_target_nC.quantile(0.25):.2f} - {S.th10_target_nC.quantile(0.75):.2f}"},
        {"quantity": "th10, shank contacts in a fascicle, median [nC]",
         "value": S.th10_target_nC[S.location_class == "shank in a fascicle"].median()},
        {"quantity": "th10, shank contacts in the epineurium, median [nC]",
         "value": S.th10_target_nC[S.location_class == "shank in the epineurium"].median()},
        {"quantity": "th10, cuff contacts, median [nC]", "value": S.th10_target_nC[S.location_class == "cuff"].median()},
        {"quantity": "measured, human median nerve, TIME (Zelechowski 2020) [nC]", "value": f"{ZEL_MEAN_NC} +/- {ZEL_SD_NC}"},
        *[{"quantity": f"limit: {k} [nC per phase]", "value": v} for k, v in LIMITS.items()],
        {"quantity": "contacts whose target needs more than the Pt 100 uC/cm2 limit for 90 % recruitment",
         "value": int((S.th90_target_nC > LIMITS["Pt CIC 100 µC/cm²"]).sum())},
        {"quantity": "AF (part 1) and NEURON pick the same target fascicle [contacts of 48]", "value": int(S.same_target_as_AF.sum())},
        {"quantity": "Spearman AF10 vs 1/th10 over the fascicles, median over contacts", "value": float(np.median(rho))},
        {"quantity": "activating function at threshold, median over all fibre-contact pairs [V/m^2]",
         "value": float(np.nanmedian(D.k_threshold_x_AF))},
        {"quantity": "activating function at threshold, 10-90 % range [V/m^2]",
         "value": f"{np.nanpercentile(D.k_threshold_x_AF, 10):.0f} - {np.nanpercentile(D.k_threshold_x_AF, 90):.0f}"},
        {"quantity": "power-law fit threshold = a * AF^b: exponent b", "value": float(pw_b)},
        {"quantity": "power-law fit: a [uA at AF = 1 V/m^2 per uA]", "value": float(10 ** pw_la)},
        {"quantity": "power-law fit: R^2 in log-log", "value": float(pw_r2)},
    ])
    sheets = {"contacts": S, "fascicles": COV, "th10_uA": th10, "th50_uA": th[0.5], "th90_uA": th[0.9],
              "validation": VAL, "thresholds_all": D}
    if len(DI):
        sheets["diameter"] = DI.pivot_table(index=["contact", "fascicle"], columns="diam_um", values="th10_uA")
    if len(SD):
        sheets["strength_duration"] = SD
        sheets["strength_duration_fit"] = SDfit
    write_workbook(OUT / "part3_activation.xlsx", sheets, readme)
    S.to_csv(OUT / "part3_contacts.csv")
    COV.to_csv(OUT / "part3_fascicles.csv")

    # --- figures ----------------------------------------------------------------------------------------------
    cmap = plt.get_cmap(FASCICLE_CMAP)
    cls_col = {"shank in a fascicle": OKABE_ITO[2], "shank in the epineurium": OKABE_ITO[0], "cuff": OKABE_ITO[1]}
    x = np.arange(len(S))

    # fig 1: th10 matrix
    fig, ax = plt.subplots(figsize=(9, 13))
    A = th10.to_numpy(dtype=float)
    im = ax.imshow(np.where(np.isfinite(A), A, np.nan), aspect="auto", cmap="viridis_r",
                   norm=LogNorm(vmin=np.nanmin(A), vmax=np.nanmax(A)))
    ax.scatter([fasc.index(t) for t in S.target_fascicle], np.arange(len(S)), marker="o", s=40, facecolor="none",
               edgecolor="red", lw=1.6, label="target (lowest th10)")
    ax.set_xticks(range(len(fasc)), [f"F{k}" for k in fasc])
    ax.set_yticks(range(len(S)), [f"AS{c} ({t[0]})" for c, t in zip(S.index, S.type)], fontsize=8.5)
    for s in range(1, 8):
        ax.axhline(6 * s - 0.5, color="w", lw=0.6)
    ax.set(xlabel="fascicle", title="Current recruiting 10 % of each fascicle (th10)\n10 µm MRG fibres, 50 µs cathodic pulse")
    ax.grid(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.065))   # below the x label
    cb = fig.colorbar(im, ax=ax, shrink=0.6, label="th10 [µA] (log scale; white = not reached below 2 mA)")
    cb.ax.yaxis.set_major_locator(plt.FixedLocator([10, 15, 20, 30, 50, 70, 100, 150, 200, 300, 500]))
    cb.ax.yaxis.set_major_formatter(plt.FormatStrFormatter("%g"))
    cb.ax.yaxis.set_minor_formatter(plt.NullFormatter())
    save(fig, OUT / "fig1_th10_contact_by_fascicle.png")

    # fig 2: selective window and maximum selective recruitment
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(15, 9), sharex=True)
    W = S.selective_window.replace(np.inf, np.nan)
    a1.bar(x, W, color=[cmap((t - 1) % 10) for t in S.target_fascicle], edgecolor="k", lw=0.4)
    a1.set_yscale("log")
    a1.yaxis.set_major_locator(mticker.FixedLocator([1, 1.5, 2, 3, 5, 8]))
    a1.yaxis.set_major_formatter(mticker.FormatStrFormatter("%g"))
    a1.yaxis.set_minor_formatter(mticker.NullFormatter())
    a1.axhline(1, color="k", lw=1)
    a1.set(ylabel="selective window\nth10(second) / th10(target)", title="Selectivity of every contact measured with NEURON (colour = target fascicle)")
    a2.bar(x, 100 * S.max_selective_recruitment, color=[cmap((t - 1) % 10) for t in S.target_fascicle], edgecolor="k", lw=0.4)
    a2.set(ylabel="max. selective recruitment\nof the target [%]", ylim=(0, 105))
    for a in (a1, a2):
        for s in range(1, 8):
            a.axvline(6 * s - 0.5, color="grey", lw=0.8, ls="--")
    a2.set_xticks(x, [str(c) for c in S.index], fontsize=9)
    a2.set_xlabel("contact (AS id); dashed lines separate the stations")
    a2.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=cmap((k - 1) % 10), ec="k") for k in fasc],
              labels=[f"F{k}" for k in fasc], ncol=10, loc="upper center", bbox_to_anchor=(0.5, -0.2))
    save(fig, OUT / "fig2_selectivity_neuron.png")

    # fig 3: recruitment curves of the best contact of each fascicle
    Ig = np.geomspace(1, 2000, 300)
    fig, axs = plt.subplots(2, 5, figsize=(20, 8.5), sharex=True, sharey=True)
    for ax, k in zip(axs.ravel(), fasc):
        c = int(COV.loc[k, "best_contact"]) if np.isfinite(COV.loc[k, "best_contact"]) else int(COV.loc[k, "contact_with_lowest_th10"])
        g = D[D.contact == c]
        for kk in fasc:
            t = g[g.fascicle == kk].threshold_uA.to_numpy()
            ax.semilogx(Ig, [100 * recruited(t, i) for i in Ig], color=cmap((kk - 1) % 10),
                        lw=3 if kk == k else 1.1, label=f"F{kk}")
        ax.axhline(10, color="k", ls=":", lw=0.8)
        sel = np.isfinite(COV.loc[k, "best_contact"]) and COV.loc[k, "best_selective_recruitment"] > 0
        ax.set_title(f"F{k}: best contact AS{c}" if sel else f"F{k}: AS{c} (lowest th10, NOT selective)", fontsize=13)
    for ax in axs[1]:
        ax.set_xlabel("current [µA]")
    for ax in axs[:, 0]:
        ax.set_ylabel("fibres recruited [%]")
    axs[0, -1].legend(handles=[plt.Line2D([], [], color=cmap((kk - 1) % 10), lw=2) for kk in fasc],
                      labels=[f"F{kk}" for kk in fasc], loc="upper left", bbox_to_anchor=(1.02, 1.0), title="fascicle")
    fig.suptitle("Recruitment curves: for each fascicle, its most selective contact (thick line = that fascicle; dotted = 10 %)", fontsize=15)
    save(fig, OUT / "fig3_recruitment_best_contacts.png")

    # fig 4: coverage
    fig, ax = plt.subplots(figsize=(13, 5.5))
    xf = np.arange(len(fasc))
    ax.bar(xf, 100 * COV.best_selective_recruitment, color=[cmap((k - 1) % 10) for k in fasc], edgecolor="k")
    for xi, (n, c, r) in enumerate(zip(COV.contacts_with_it_as_target, COV.best_contact, COV.best_selective_recruitment)):
        lab = f"AS{int(c)}\n({n} contacts)" if np.isfinite(c) else "no contact\nhas it as target"
        ax.text(xi, 100 * r + 2, lab, ha="center", fontsize=10)
    ax.axhline(10, color="k", ls=":", lw=1)
    ax.set_xticks(xf, [f"F{k}" for k in fasc])
    ax.set(xlabel="fascicle", ylabel="best selective recruitment [%]", ylim=(0, 118),
           title="Can every fascicle be activated alone? Largest fraction recruited while all others stay below 10 %")
    save(fig, OUT / "fig4_fascicle_coverage_neuron.png")

    # fig 5: target th10 in nC by class vs Zelechowski
    fig, ax = plt.subplots(figsize=(9, 6))
    order = list(cls_col)
    rng = np.random.default_rng(1)
    for i, cname in enumerate(order, start=1):
        v = S.th10_target_nC[S.location_class == cname]
        ax.boxplot([v], positions=[i], widths=0.5, showfliers=False)
        ax.scatter(i + rng.uniform(-0.13, 0.13, len(v)), v, color=cls_col[cname], edgecolor="k", s=50, zorder=3)
    ax.axhspan(ZEL_MEAN_NC - ZEL_SD_NC, ZEL_MEAN_NC + ZEL_SD_NC, color="grey", alpha=0.25,
               label=f"measured TIME, human median nerve\n{ZEL_MEAN_NC} ± {ZEL_SD_NC} nC (Zelechowski 2020)")
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(mticker.FixedLocator([0.5, 1, 2, 4, 6, 8]))
    ax.yaxis.set_major_formatter(mticker.FormatStrFormatter("%g"))
    ax.yaxis.set_minor_formatter(mticker.NullFormatter())
    ax.set_xticks(range(1, 4), [f"{c}\n(n = {(S.location_class == c).sum()})" for c in order])
    ax.set(ylabel="charge for 10 % of the target fascicle [nC] (log)", title="Threshold charge of the target fascicle, 50 µs pulse")
    ax.legend(loc="upper left")
    save(fig, OUT / "fig5_threshold_charge_validation.png")

    # fig 6: activating function vs threshold
    fig, ax = plt.subplots(figsize=(9, 7))
    for cname, col in cls_col.items():
        g = D[D.contact.map(p1.location_class) == cname]
        ax.scatter(g.AFmax_nodes_Vpm2_per_uA, g.threshold_uA, s=4, alpha=0.25, color=col, label=cname, rasterized=True)
    kmed = float(np.nanmedian(D.k_threshold_x_AF))
    af = np.geomspace(D.AFmax_nodes_Vpm2_per_uA.min(), D.AFmax_nodes_Vpm2_per_uA.max(), 50)
    ax.loglog(af, 10 ** pw_la * af ** pw_b, "k-", lw=2,
              label=f"fit: threshold = {10 ** pw_la:.0f} · AF^{pw_b:.2f}  (R² = {pw_r2:.3f})")
    ax.loglog(af, kmed / af, "k--", lw=1.2, label=f"fixed AF at threshold = {kmed:.0f} V/m² (slope −1)")
    ax.set(xlabel="largest activating function at the nodes [V/m² per µA]", ylabel="NEURON threshold [µA]",
           title="Does the activating function predict the threshold?\n(every fibre × every contact)")
    leg = ax.legend(loc="lower left", markerscale=4)
    for h in leg.legend_handles[:-2]:
        h.set_alpha(1)
    save(fig, OUT / "fig6_AF_vs_threshold.png")

    # fig 7: fibre diameter
    if len(DI):
        fig, ax = plt.subplots(figsize=(9, 6))
        for i, (c, g) in enumerate(DI.groupby("contact")):
            t = int(S.loc[c, "target_fascicle"])
            gg = g[g.fascicle == t].sort_values("diam_um")
            ax.plot(gg.diam_um, gg.th10_uA, "o-", lw=2, color=OKABE_ITO[i], label=f"AS{c} ({S.loc[c, 'location_class']}) → F{t}")
        ax.set_yscale("log")
        plain_log_ticks(ax.yaxis, [5, 10, 15, 20, 30, 40, 60, 80, 100])
        ax.set(xlabel="fibre diameter [µm]", ylabel="th10 of the target fascicle [µA] (log)",
               title="Thicker fibres are recruited first (50 µs pulse)")
        ax.legend(loc="upper right")
        save(fig, OUT / "fig7_threshold_vs_diameter.png")

    # fig 8: strength-duration
    if len(SD):
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 5.5))
        for i, (c, g) in enumerate(SD.groupby("contact")):
            g = g.sort_values("width_us")
            f = SDfit[SDfit.contact == c].iloc[0]
            lab = f"AS{c} → F{int(g.fascicle.iloc[0])}: rheobase {f.rheobase_uA:.1f} µA, chronaxie {f.chronaxie_us:.0f} µs"
            a1.loglog(g.width_us, g.th50_uA, "o-", color=OKABE_ITO[i], lw=2, label=lab)
            a2.plot(g.width_us, g.th50_uA * g.width_us * 1e-3, "o", color=OKABE_ITO[i], ms=8)
            w = np.linspace(0, g.width_us.max(), 50)
            a2.plot(w, f.rheobase_uA * (w + f.chronaxie_us) * 1e-3, "-", color=OKABE_ITO[i], lw=1.5)
        a1.set(xlabel="pulse width [µs]", ylabel="current for 50 % of the target [µA]", title="Strength-duration")
        plain_log_ticks(a1.xaxis, [20, 50, 100, 200, 500, 1000])
        plain_log_ticks(a1.yaxis, [5, 10, 20, 50, 100, 200])
        a2.set(xlabel="pulse width [µs]", ylabel="charge for 50 % of the target [nC]",
               title="Charge-duration (line: Weiss law fit)")
        a1.legend(loc="upper right", fontsize=10)
        save(fig, OUT / "fig8_strength_duration.png")

    # fig 9: safety
    fig, ax = plt.subplots(figsize=(15, 5.5))
    ax.scatter(x, S.th10_target_nC, color=OKABE_ITO[0], edgecolor="k", s=45, zorder=3, label="10 % of the target")
    ax.scatter(x, S.th90_target_nC, color=OKABE_ITO[3], edgecolor="k", s=45, zorder=3, label="90 % of the target")
    for (k, v), ls in zip(LIMITS.items(), [":", ":", ":", "-"]):
        ax.axhline(v, color="k", ls=ls, lw=1)
        va = "bottom" if k.startswith("Shannon") else ("top" if "300" in k else "center")   # 3.0 and 2.4 nC... close
        ax.text(1.005, v, k, transform=ax.get_yaxis_transform(), ha="left", va=va, fontsize=11)
    ax.set_yscale("log")
    for s in range(1, 8):
        ax.axvline(6 * s - 0.5, color="grey", lw=0.8, ls="--")
    ax.set_xticks(x, [str(c) for c in S.index], fontsize=9)
    ax.set(xlabel="contact (AS id)", ylabel="charge per phase [nC] (log)",
           title="Charge needed to recruit the target fascicle (50 µs) against the charge limits of a 0.2 × 0.2 mm contact")
    ax.legend(loc="upper left", bbox_to_anchor=(0, -0.13), ncol=2)
    save(fig, OUT / "fig9_safety_charge.png")
    print(VAL.to_string())
    print(COV.round(3).to_string())


if __name__ == "__main__":
    main()
