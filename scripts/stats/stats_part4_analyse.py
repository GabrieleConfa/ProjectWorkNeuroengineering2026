"""Statistical study, part 4 (analysis): multi-contact patterns versus the best single contact.

Inputs   results/stats/part4/raw/ (stats_part4_patterns_run.py: LP designs, patterns, NEURON thresholds per
         refinement round, and the exact re-check), results/stats/part3/raw/ (single contacts, same model).
What it computes, per target fascicle T (NEURON thresholds, 10 um MRG, 50 us)
    - selective recruitment within a charge limit: the largest fraction of T recruited while every other
      fascicle stays below 10 %, with the amplitude limited so that NO contact exceeds the limit
      (8 nC = Pt 20 uC/cm^2 on the 0.04 mm^2 pad, the design limit; 40 nC = Pt 100 uC/cm^2);
    - selectivity margin M = I10(first other fascicle) / I90(T): > 1 means T can be recruited to 90 % before
      any other fascicle reaches 10 % (the larger, the more robust to model errors);
    - charge on the most loaded contact at the operating point (90 % of T, or the selective limit).
    The best refinement round of each pattern is kept (largest selective recruitment at 8 nC, then margin);
    those final patterns are written to patterns_final.csv for the exact FEM re-check (stats_part4_exact.m).
Outputs  results/stats/part4/part4_patterns.xlsx, patterns_final.csv, fig1 ... fig5
Run: python scripts/stats/stats_part4_analyse.py   (twice: before and after the exact re-check)
"""
from __future__ import annotations

import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

from stats_common import FASCICLE_CMAP, OKABE_ITO, STATS_DIR, save, set_style, write_workbook

OUT = STATS_DIR / "part4"
RAW = OUT / "raw"
PW_US = 50.0
LIM8_UA, LIM40_UA = 8e3 / PW_US, 40e3 / PW_US        # 160 uA and 800 uA on the strongest contact


def i_at(th: np.ndarray, frac: float) -> float:
    """Current at which `frac` of the fibres fire (order statistic; inf if not reached)."""
    t = np.sort(np.where(np.isfinite(th), th, np.inf))
    return float(t[int(np.ceil(frac * len(t))) - 1])


def metrics(th: np.ndarray, fas: np.ndarray, T: int, wmax_rel: float = 1.0) -> dict:
    """Selectivity metrics of one stimulus (thresholds per fibre, uA on the strongest contact)."""
    tt = th[fas == T]
    others = min(i_at(th[fas == k], 0.1) for k in np.unique(fas) if k != T)
    out = {"I10_target_uA": i_at(tt, 0.1), "I90_target_uA": i_at(tt, 0.9), "I10_first_other_uA": others}
    out["margin_M"] = others / out["I90_target_uA"] if np.isfinite(out["I90_target_uA"]) else np.nan
    for lab, lim in (("8nC", LIM8_UA), ("40nC", LIM40_UA)):
        a = min(others * (1 - 1e-9), lim / wmax_rel)
        out[f"selective_recruitment_{lab}"] = float(np.mean(np.isfinite(tt) & (tt <= a)))
    a_op = min(out["I90_target_uA"], others * (1 - 1e-9))
    out["Q_max_contact_at_operating_point_nC"] = a_op * wmax_rel * PW_US * 1e-3 if np.isfinite(a_op) else np.nan
    return out


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8")
    set_style()
    cmap = plt.get_cmap(FASCICLE_CMAP)
    LP = pd.read_csv(RAW / "lp_designs.csv")
    contacts = [int(c[4:6]) for c in LP.columns if c.startswith("w_AS")]
    p3 = STATS_DIR / "part3" / "raw"
    # --- single contacts (part 3): best contact per fascicle ----------------------------------------------------
    single = {}
    for f in sorted(p3.glob("main_AS*.csv")):
        d = pd.read_csv(f).sort_values("fibre")
        single[int(d.contact.iloc[0])] = d
    fas = single[contacts[0]].fascicle.to_numpy()
    fascicles = sorted(np.unique(fas).tolist())
    rows_single = {}
    for T in fascicles:
        cand = []
        for c, d in single.items():
            m = metrics(d.threshold_uA.to_numpy(), fas, T)
            cand.append((m["selective_recruitment_8nC"], np.nan_to_num(m["margin_M"], nan=0), c, m))
        cand.sort(key=lambda x: (x[0], x[1]), reverse=True)
        rows_single[T] = {"contact": cand[0][2], **cand[0][3]}
    # --- patterns: every round, then the best one ------------------------------------------------------------
    # designs: LP rounds (thr_T<k>_r<round>) and NEURON-search candidates (thr_T<k>_s<j>)
    rounds, best = [], {}
    tags = [(f"r{r}", "LP", r) for r in range(5)] + [(f"s{j}", "NEURON search", j) for j in range(3)]
    for T in fascicles:
        for tag, method, r in tags:
            fth, fw = RAW / f"thr_T{T}_{tag}.csv", RAW / f"pattern_T{T}_{tag}.csv"
            if not fth.exists():
                continue
            d, w = pd.read_csv(fth).sort_values("fibre"), pd.read_csv(fw)
            m = metrics(d.threshold_uA.to_numpy(), fas, T)
            nz = w[w.w_uA != 0]
            label = f"LP round {r}" if method == "LP" else f"NEURON search #{r + 1}"
            row = {"target": T, "design": label, "method": method, "round": r, "z0_mm": w.z0_mm.iloc[0],
                   "n_contacts": len(nz), "n_cathodes": int((nz.w_uA < 0).sum()), "n_anodes": int((nz.w_uA > 0).sum()),
                   "contacts": " ".join(f"AS{int(c)}({x / nz.w_uA.abs().max():+.2f})" for c, x in zip(nz.contact, nz.w_uA)),
                   "net_over_max": nz.w_uA.sum() / nz.w_uA.abs().max(), **m}
            rounds.append(row)
            key = (m["selective_recruitment_8nC"], np.nan_to_num(m["margin_M"], nan=0))
            if T not in best or key > best[T][0]:
                best[T] = (key, label, w, d)
    R = pd.DataFrame(rounds)
    # final patterns, normalised to the strongest contact
    fin = []
    for T, (_, r, w, _) in best.items():
        wn = w.w_uA / w.w_uA.abs().max()
        fin.append(pd.DataFrame({"target": T, "design": r, "z0_mm": w.z0_mm, "contact": w.contact, "w": wn.round(6)}))
    FIN = pd.concat(fin, ignore_index=True)
    FIN.to_csv(OUT / "patterns_final.csv", index=False)
    # --- exact re-check (if done) -------------------------------------------------------------------------------
    exact = {}
    for T in fascicles:
        f = RAW / f"exact_T{T}.csv"
        if f.exists():
            exact[T] = pd.read_csv(f).sort_values("fibre")
    # --- summary table --------------------------------------------------------------------------------------------
    rows = []
    for T in fascicles:
        s = rows_single[T]
        key, r, w, d = best[T]
        m = metrics(d.threshold_uA.to_numpy(), fas, T)
        nz = w[w.w_uA != 0]
        row = {"fascicle": T, "fibre_lines": int(np.sum(fas == T)),
               "single: best contact": f"AS{s['contact']}", "single: selective 8 nC": s["selective_recruitment_8nC"],
               "single: margin M": s["margin_M"], "single: I90 target [uA]": s["I90_target_uA"],
               "pattern: design": r, "pattern: focus z0 [mm]": w.z0_mm.iloc[0], "pattern: contacts": len(nz), "pattern: weights": " ".join(
                   f"AS{int(c)}({x / nz.w_uA.abs().max():+.2f})" for c, x in zip(nz.contact, nz.w_uA)),
               "pattern: cathodes / anodes": f"{int((nz.w_uA < 0).sum())} / {int((nz.w_uA > 0).sum())}",
               "pattern: selective 8 nC": m["selective_recruitment_8nC"],
               "pattern: selective 40 nC": m["selective_recruitment_40nC"], "pattern: margin M": m["margin_M"],
               "pattern: I90 target [uA on strongest contact]": m["I90_target_uA"],
               "pattern: max charge per contact at operating point [nC]": m["Q_max_contact_at_operating_point_nC"]}
        if T in exact:
            me = metrics(exact[T].threshold_uA.to_numpy(), fas, T)
            th_s, th_e = d.threshold_uA.to_numpy(), exact[T].threshold_uA.to_numpy()
            ok = np.isfinite(th_s) & np.isfinite(th_e)
            row.update({"exact: selective 8 nC": me["selective_recruitment_8nC"], "exact: margin M": me["margin_M"],
                        "exact vs superposed: median |threshold change| [%]":
                            100 * np.median(np.abs(th_e[ok] / th_s[ok] - 1))})
        rows.append(row)
    S = pd.DataFrame(rows)
    # weight matrix (targets x contacts), normalised
    W = FIN.pivot(index="target", columns="contact", values="w").reindex(columns=contacts).fillna(0)
    thr_all = pd.concat([pd.read_csv(RAW / f"thr_T{T}_{tag}.csv").assign(target=T, design=tag)
                         for T in fascicles for tag, _, _ in tags if (RAW / f"thr_T{T}_{tag}.csv").exists()])
    sheets = {"summary": S, "rounds": R, "patterns_final": W, "lp_designs": LP, "thresholds_all": thr_all}
    if exact:
        sheets["exact_thresholds"] = pd.concat([d.assign(target=T) for T, d in exact.items()])
    readme = [
        ("What", "Part 4 of the statistical study: multi-contact patterns (any current, either polarity, on any of the "
                 "48 contacts) that activate one chosen fascicle, bounded only by the safe charge per contact."),
        ("Design", "Linear program on superposed FEM potentials (activating function at the nodes of a 10 um MRG fibre "
                   "aligned with a focus station), NEURON in the loop for up to 3 rounds (scripts/stats/"
                   "stats_part4_patterns_run.py)."),
        ("Charge limits", "8 nC per contact (Pt 20 uC/cm^2 on 0.2 x 0.2 mm, design limit) and 40 nC (Pt 100 uC/cm^2). "
                          "Amplitudes are given as the current of the strongest contact; every other contact carries less."),
        ("summary", "Per fascicle: best single contact (part 3) versus the best pattern. selective = largest fraction of the "
                    "target recruited while every other fascicle stays below 10 %, within the charge limit; margin M = "
                    "I10(first other fascicle) / I90(target) (> 1: 90 % of the target before 10 % of any other). exact = "
                    "the same pattern re-solved with all its contacts conducting at once (stats_part4_exact.m)."),
        ("rounds", "Every design of every target (LP rounds and NEURON-search candidates) with its NEURON metrics."),
        ("patterns_final", "Weights of the final patterns, normalised to the strongest contact (-1 = cathode, + = anode)."),
        ("lp_designs", "Every LP design (target x focus station): predicted fraction (activating-function surrogate), "
                       "contact currents [uA] at the design scale (|w| <= 160 uA)."),
        ("thresholds_all", "NEURON threshold of every fibre for every pattern and round [uA on the strongest contact]."),
    ]
    write_workbook(OUT / "part4_patterns.xlsx", sheets, readme)

    # --- figures ----------------------------------------------------------------------------------------------------
    # fig 1: the patterns
    fig, ax = plt.subplots(figsize=(17, 6.5))
    im = ax.imshow(W.values, cmap="RdBu_r", norm=TwoSlopeNorm(vcenter=0, vmin=-1, vmax=1), aspect="auto")
    ax.set_xticks(range(len(contacts)), [str(c) for c in contacts], fontsize=8.5)
    ax.set_yticks(range(len(W)), [f"F{T}  (z0 {best[T][2].z0_mm.iloc[0]:+.1f} mm)" for T in W.index])
    for s in range(1, 8):
        ax.axvline(6 * s - 0.5, color="k", lw=0.8)
    for s, z in enumerate(["-10.3", "-8.3", "-6.3", "-4.3", "+4.3", "+6.3", "+8.3", "+10.3"]):
        ax.text(6 * s + 2.5, -0.9, z, ha="center", fontsize=11)
    ax.text(-0.5, -0.9, "station z [mm]:", ha="right", fontsize=11)
    ax.grid(False)
    ax.set(xlabel="contact (AS id): per station 4 shank pads then 2 cuff pads", ylabel="target fascicle (focus station)")
    ax.set_title("Final patterns: current of every contact relative to the strongest one", pad=26)
    fig.colorbar(im, ax=ax, label="relative current (blue = cathode, red = anode)", shrink=0.9)
    save(fig, OUT / "fig1_patterns.png")

    # fig 2: recruitment curves of every final pattern
    Ig = np.geomspace(1, 1000, 300)
    fig, axs = plt.subplots(2, 5, figsize=(20, 8.5), sharex=True, sharey=True)
    for ax, T in zip(axs.ravel(), fascicles):
        d = best[T][3]
        th = d.threshold_uA.to_numpy()
        for k in fascicles:
            t = th[fas == k]
            ax.semilogx(Ig, [100 * np.mean(np.isfinite(t) & (t <= i)) for i in Ig], color=cmap((k - 1) % 10),
                        lw=3 if k == T else 1.1)
        ax.axhline(10, color="k", ls=":", lw=0.8)
        ax.axvline(LIM8_UA, color="0.3", ls="--", lw=1)
        ax.axvline(LIM40_UA, color="0.6", ls="--", lw=1)
        nc = int((best[T][2].w_uA != 0).sum())
        ax.set_title(f"F{T}: {nc} contact{'s' if nc != 1 else ''}", fontsize=13)
        ax.xaxis.set_major_formatter(plt.FormatStrFormatter("%g"))
    fig.supxlabel("current of the strongest contact [µA]   (dashed: 8 nC and 40 nC per-contact limits at 50 µs)",
                  fontsize=13)                        # one label for the row: five would overlap
    for ax in axs[:, 0]:
        ax.set_ylabel("fibres recruited [%]")
    axs[0, -1].legend([plt.Line2D([], [], color=cmap((k - 1) % 10), lw=2) for k in fascicles] +
                      [plt.Line2D([], [], color="0.3", ls="--"), plt.Line2D([], [], color="0.6", ls="--")],
                      [f"F{k}" for k in fascicles] + ["8 nC limit", "40 nC limit"], loc="upper left",
                      bbox_to_anchor=(1.02, 1.0), title="fascicle")
    fig.suptitle("Recruitment with the final pattern of each fascicle (thick line = target; dotted = 10 %)", fontsize=15)
    save(fig, OUT / "fig2_recruitment_patterns.png")

    # fig 3: single contact vs pattern
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(17, 6))
    x = np.arange(len(fascicles))
    a1.bar(x - 0.2, 100 * S["single: selective 8 nC"], 0.4, color=OKABE_ITO[5], edgecolor="k", label="best single contact")
    a1.bar(x + 0.2, 100 * S["pattern: selective 8 nC"], 0.4, color=OKABE_ITO[2], edgecolor="k", label="pattern")
    a1.set(xlabel="fascicle", ylabel="selective recruitment within 8 nC [%]", ylim=(0, 115),
           title="How much of the target can be recruited alone")
    a1.set_xticks(x, [f"F{T}" for T in fascicles])
    a1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)
    a2.bar(x - 0.2, S["single: margin M"], 0.4, color=OKABE_ITO[5], edgecolor="k", label="best single contact")
    a2.bar(x + 0.2, S["pattern: margin M"], 0.4, color=OKABE_ITO[2], edgecolor="k", label="pattern")
    a2.axhline(1, color="k", lw=1)
    a2.set_yscale("log")
    a2.yaxis.set_major_locator(plt.FixedLocator([0.3, 0.5, 1, 2, 3, 5, 10]))
    a2.yaxis.set_major_formatter(plt.FormatStrFormatter("%g"))
    a2.yaxis.set_minor_formatter(plt.NullFormatter())
    a2.set(xlabel="fascicle", ylabel="margin M = I10(first other) / I90(target)",
           title="Robustness: > 1 = 90 % of the target before 10 % of any other")
    a2.set_xticks(x, [f"F{T}" for T in fascicles])
    a2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)
    save(fig, OUT / "fig3_single_vs_pattern.png")

    # fig 4: refinement rounds
    fig, ax = plt.subplots(figsize=(11, 5.5))
    for T in fascicles:
        g = R[(R.target == T) & (R.method == "LP")]
        ax.plot(g["round"] + (T - 5.5) * 0.02, 100 * g.selective_recruitment_8nC, "o-", color=cmap((T - 1) % 10),
                lw=2, ms=7, label=f"F{T}")
    rr = sorted(R[R.method == "LP"]["round"].unique())
    ax.set_xticks(rr, [f"round {r}" for r in rr])
    ax.set(ylabel="selective recruitment within 8 nC [%]", ylim=(-5, 108),
           title="NEURON in the loop: each round re-solves the LP with the thresholds measured in the previous one")
    ax.legend(ncol=1, loc="upper left", bbox_to_anchor=(1.01, 1.0), title="target")
    save(fig, OUT / "fig4_refinement_rounds.png")

    # fig 5: exact vs superposed
    if exact:
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(16, 6.5))
        for T, de in exact.items():
            ds = best[T][3]
            a1.loglog(ds.threshold_uA, de.threshold_uA, "o", ms=3, alpha=0.5, color=cmap((T - 1) % 10), label=f"F{T}")
        a1.plot([1, 1000], [1, 1000], "k-", lw=1)
        a1.set(xlabel="threshold, superposed potentials [µA]", ylabel="threshold, exact multi-contact solve [µA]",
               title="Every fibre of every pattern")
        a1.xaxis.set_major_formatter(plt.FormatStrFormatter("%g"))
        a1.yaxis.set_major_formatter(plt.FormatStrFormatter("%g"))
        a1.legend(ncol=2, fontsize=9, markerscale=3, loc="upper left")
        xe = np.arange(len(exact))
        a2.bar(xe - 0.2, [100 * S.set_index("fascicle").loc[T, "pattern: selective 8 nC"] for T in exact], 0.4,
               color=OKABE_ITO[2], edgecolor="k", label="superposed (design)")
        a2.bar(xe + 0.2, [100 * S.set_index("fascicle").loc[T, "exact: selective 8 nC"] for T in exact], 0.4,
               color=OKABE_ITO[3], edgecolor="k", label="exact solve")
        a2.set_xticks(xe, [f"F{T}" for T in exact])
        a2.set(xlabel="fascicle", ylabel="selective recruitment within 8 nC [%]", ylim=(0, 115),
               title="Does the selectivity survive the exact solve?")
        a2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)
        save(fig, OUT / "fig5_exact_vs_superposed.png")
    pd.set_option("display.width", 250)
    print(S.round(3).to_string())


if __name__ == "__main__":
    main()
