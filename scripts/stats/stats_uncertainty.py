"""Statistical study: error budget of every number the report quotes (numerical, statistical, model inputs).

Three kinds of error, kept apart because they shrink in different ways:
    numerical    how exactly the computer solved the model it was given (FEM solve, current balance,
                 reciprocity of the mutual resistances, mesh, threshold search, fibre sampling)
    statistical  how precisely a finite sample pins a quantity down: 95 % confidence intervals by bootstrap
                 (resampling the contacts, the patients or the fibre-contact pairs clustered by contact,
                 10 000 resamples, seed 1), Wilson intervals for proportions, OLS standard errors for the fits
    model        how much the result moves when an unsupported model input changes (PDMS conductivity,
                 sleeve length, end planes: results/sensitivity3d; fibre diameter: part 3)
Output: results/stats/uncertainty.xlsx (README + one sheet per kind), and the table printed.
Run: python scripts/stats/stats_uncertainty.py
"""
from __future__ import annotations

import sys

import numpy as np
import pandas as pd
from scipy import stats

from stats_common import ROOT, STATS_DIR, write_workbook

B = 10_000
RNG = np.random.default_rng(1)


def boot_ci(x: np.ndarray, f=np.median, groups: np.ndarray | None = None) -> tuple[float, float]:
    """95 % percentile bootstrap CI of f(x); with groups, whole groups are resampled (cluster bootstrap)."""
    x = np.asarray(x, float)
    if groups is None:
        idx = RNG.integers(0, len(x), (B, len(x)))
        v = np.array([f(x[i]) for i in idx])
    else:
        ug = np.unique(groups)
        members = [np.where(groups == g)[0] for g in ug]
        v = np.empty(B)
        for b in range(B):
            pick = RNG.integers(0, len(ug), len(ug))
            v[b] = f(x[np.concatenate([members[k] for k in pick])])
    return tuple(np.percentile(v, [2.5, 97.5]))


def wilson(k: int, n: int) -> tuple[float, float]:
    """95 % Wilson score interval of a proportion k/n."""
    z = 1.959964
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8")
    num, sta, mod = [], [], []

    # ---------------- numerical ----------------
    p1 = pd.read_csv(STATS_DIR / "part1" / "part1_contacts.csv")
    num.append({"quantity": "current balance of the FEM solves (|sum of outflows - I| / I)",
                "value": f"max {p1.current_balance_err_pct.abs().max():.1e} %", "how": "48 production solves (part 1)"})
    num.append({"quantity": "potential spread over a pad surface (max-min)/mean",
                "value": f"{p1.V_spread_pct.min():.3f}-{p1.V_spread_pct.max():.3f} %",
                "how": "the pad is a highly conductive block: nearly equipotential, so R = V/I is well defined"})
    M = pd.read_csv(STATS_DIR / "part1" / "mutual_resistance_kOhm.csv", index_col=0).to_numpy(float)
    off = ~np.eye(len(M), dtype=bool)
    sym = 0.5 * np.abs(M + M.T)
    rel = np.abs(M - M.T)[off] / sym[off]
    big = sym[off] > 1.0
    num.append({"quantity": "reciprocity of the mutual resistances |R_ij - R_ji| / R_ij",
                "value": f"median {100 * np.median(rel):.2f} %, 95th pct {100 * np.percentile(rel, 95):.1f} %; "
                         f"pairs with R_ij > 1 kOhm: max {100 * rel[big].max():.1f} %",
                "how": "exact for the continuous problem; the deviation measures the discretisation near the pads "
                       "(large only for distant pairs, where R_ij is small)"})
    num.append({"quantity": "mesh error on the access resistance", "value": "2-3 % (R below the converged value)",
                "how": "global refinement x1.4 per level (docs/numerical_accuracy.md section 2); no plateau"})
    num.append({"quantity": "mesh error on the potential along the fibres", "value": "< 1 %",
                "how": "same study, potential on a line 0.3 mm from the pad"})
    num.append({"quantity": "Gmsh run-to-run noise on R", "value": "about 1 %", "how": "docs/numerical_accuracy.md"})
    num.append({"quantity": "threshold search tolerance", "value": "result within 2 % above the true threshold",
                "how": "bisection stops at (hi-lo) <= 0.02 hi and returns hi; bias <= +2 %, i.e. +1 +/- 1 %"})
    num.append({"quantity": "sampling of the potential along the fibres", "value": "dz = 0.05 mm (23 samples per internode)",
                "how": "linear interpolation to the nodes of the 1.15 mm internode"})
    fl = pd.read_csv(STATS_DIR / "part3" / "part3_fascicles.csv")
    num.append({"quantity": "resolution of a recruitment fraction", "value":
                f"1/{fl.fibre_lines.max()} (F1) ... 1/{fl.fibre_lines.min()} (F10) = "
                f"{100 / fl.fibre_lines.max():.1f}-{100 / fl.fibre_lines.min():.0f} %",
                "how": "one fibre line per 0.1 mm grid point; th10 of a small fascicle is its 1st fibre (F10: 7 lines)"})

    # ---------------- statistical ----------------
    p3 = pd.read_csv(STATS_DIR / "part3" / "part3_contacts.csv")
    lo, hi = boot_ci(p3.th10_target_nC)
    sta.append({"quantity": "median th10 of the target, all 48 contacts [nC]", "estimate": p3.th10_target_nC.median(),
                "CI95_low": lo, "CI95_high": hi, "how": "bootstrap over contacts"})
    for cls, g in p3.groupby("location_class"):
        lo, hi = boot_ci(g.th10_target_nC)
        sta.append({"quantity": f"median th10 of the target, {cls} [nC]", "estimate": g.th10_target_nC.median(),
                    "CI95_low": lo, "CI95_high": hi, "how": "bootstrap over the 16 contacts"})
    for cls, g in p1.groupby("location_class"):
        lo, hi = boot_ci(g.R_access_kOhm, np.mean)
        sta.append({"quantity": f"mean access resistance, {cls} [kOhm]", "estimate": g.R_access_kOhm.mean(),
                    "CI95_low": lo, "CI95_high": hi, "how": "bootstrap over the 16 contacts"})
    D = pd.read_excel(STATS_DIR / "part3" / "part3_activation.xlsx", sheet_name="thresholds_all")
    D = D[np.isfinite(D.threshold_uA) & (D.AFmax_nodes_Vpm2_per_uA > 0)]
    lx, ly = np.log10(D.AFmax_nodes_Vpm2_per_uA.to_numpy()), np.log10(D.threshold_uA.to_numpy())
    ols = stats.linregress(lx, ly)
    cont = D.contact.to_numpy()
    # cluster bootstrap by contact (the 402 fibres of one contact are not independent); fewer resamples (fit cost)
    ug = np.unique(cont)
    mem = [np.where(cont == g)[0] for g in ug]
    sl = []
    for _ in range(2000):
        pick = np.concatenate([mem[k] for k in RNG.integers(0, len(ug), len(ug))])
        sl.append(np.polyfit(lx[pick], ly[pick], 1)[0])
    lo, hi = np.percentile(sl, [2.5, 97.5])
    sta.append({"quantity": "power-law exponent b (threshold = a AF^b)", "estimate": ols.slope, "CI95_low": lo,
                "CI95_high": hi, "how": f"OLS in log-log (naive SE {ols.stderr:.4f}); CI by cluster bootstrap over the "
                                        "48 contacts, 2000 resamples"})
    SD = pd.read_excel(STATS_DIR / "part3" / "part3_activation.xlsx", sheet_name="strength_duration")
    for (c, f), g in SD.groupby(["contact", "fascicle"]):
        pw = g.width_us.to_numpy()
        q = g.th50_uA.to_numpy() * pw * 1e-3                       # nC
        r = stats.linregress(pw, q)                                # Q = I_rh PW + I_rh tau
        irh, se_irh = r.slope * 1e3, r.stderr * 1e3                # uA
        tau = r.intercept / r.slope
        se_tau = abs(tau) * np.sqrt((r.intercept_stderr / r.intercept) ** 2 + (r.stderr / r.slope) ** 2)
        sta.append({"quantity": f"rheobase AS{c} -> F{f} [uA]", "estimate": irh, "CI95_low": irh - 2.776 * se_irh,
                    "CI95_high": irh + 2.776 * se_irh, "how": "Weiss law, OLS of Q on PW (6 widths), t(4) = 2.776"})
        sta.append({"quantity": f"chronaxie AS{c} -> F{f} [us]", "estimate": tau, "CI95_low": tau - 2.776 * se_tau,
                    "CI95_high": tau + 2.776 * se_tau, "how": "intercept/slope, error propagation (first order)"})
    feas = pd.read_excel(STATS_DIR / "part2" / "part2_toy_experiments.xlsx", sheet_name="feasibility")
    for _, r in feas.iterrows():
        lo, hi = wilson(int(r.built), int(r.scenarios))
        sta.append({"quantity": f"insertion feasibility, {r.setting} [%]", "estimate": 100 * r.built / r.scenarios,
                    "CI95_low": 100 * lo, "CI95_high": 100 * hi, "how": f"Wilson interval, {int(r.built)}/{int(r.scenarios)}"})
    sc = pd.read_excel(STATS_DIR / "part2" / "part2_toy_experiments.xlsx", sheet_name="scenarios")
    for s in ["low", "default", "high", "always"]:
        g = sc[sc.setting == s]
        lo, hi = boot_ci(g.pads_in_fascicle.to_numpy(), groups=g.patient_seed.to_numpy())
        sta.append({"quantity": f"median pads inside a fascicle, {s}", "estimate": g.pads_in_fascicle.median(),
                    "CI95_low": lo, "CI95_high": hi, "how": "cluster bootstrap over the 10 patients"})
    d = sc[sc.setting == "default"]

    def icc(sub: pd.DataFrame) -> float:
        g = sub.groupby("patient_seed").pads_in_fascicle
        k = g.size().mean()
        msb, msw = k * g.mean().var(ddof=1), g.var(ddof=1).mean()
        return (msb - msw) / (msb + (k - 1) * msw)

    pats = d.patient_seed.unique()
    v = []
    for _ in range(B // 5):
        pick = RNG.choice(pats, len(pats))
        sub = pd.concat([d[d.patient_seed == p].assign(patient_seed=j) for j, p in enumerate(pick)])
        v.append(icc(sub))
    sta.append({"quantity": "ICC(1) pads inside a fascicle, default setting", "estimate": icc(d),
                "CI95_low": np.nanpercentile(v, 2.5), "CI95_high": np.nanpercentile(v, 97.5),
                "how": "bootstrap over patients, 2000 resamples"})

    # ---------------- model inputs ----------------
    S = pd.read_csv(ROOT / "results" / "sensitivity3d" / "pdms_sensitivity.csv")
    for case, g in S[S.case != "baseline (production)"].groupby("case", sort=False):
        mod.append({"input changed": case, "quantity": "access resistance AS1 / AS2 / AS5",
                    "change": " / ".join(f"{x:+.1f} %" for x in g.sort_values("contact").R_change_pct),
                    "source": "scripts/run_pdms_sensitivity_3d.m"})
    x = pd.read_excel(STATS_DIR / "part3" / "part3_activation.xlsx", sheet_name="diameter", index_col=[0, 1])
    tg = {2: 7, 5: 8, 17: 6, 28: 2}
    ratios = [x.loc[(c, f)][5.7] / x.loc[(c, f)][16.0] for c, f in tg.items()]
    mod.append({"input changed": "fibre diameter 5.7 -> 16 um", "quantity": "th10 of the target",
                "change": f"divided by {min(ratios):.1f}-{max(ratios):.1f}", "source": "part 3, diameter sweep"})
    mod.append({"input changed": "fibre diameter 5.7 -> 16 um", "quantity": "selective window (AS28 -> F2)",
                "change": "12.2 -> 4.4", "source": "part 3, diameter sweep"})
    mod.append({"input changed": "pulse width 20 -> 1000 us", "quantity": "charge for 50 % of the target",
                "change": "x4.9-5.4", "source": "part 3, strength-duration"})

    N, ST, MO = pd.DataFrame(num), pd.DataFrame(sta), pd.DataFrame(mod)
    readme = [("What", "Error budget of the statistical study: numerical, statistical and model-input errors."),
              ("numerical", "How exactly the model was solved."),
              ("statistical", "95 % confidence intervals: bootstrap (10 000 resamples unless stated, seed 1), "
                              "Wilson for proportions, OLS standard errors for the fits."),
              ("model", "How much results move when an unsupported model input changes.")]
    write_workbook(STATS_DIR / "uncertainty.xlsx", {"numerical": N, "statistical": ST, "model": MO}, readme)
    pd.set_option("display.width", 250)
    print(N.to_string(max_colwidth=90)); print(ST.round(4).to_string(max_colwidth=70)); print(MO.to_string(max_colwidth=60))


if __name__ == "__main__":
    main()
