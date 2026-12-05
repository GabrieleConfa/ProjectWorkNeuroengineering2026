"""Figures and summary of the anode/cathode ratio scan (scripts/anode_ratio_scan.js -> results/anode_ratio/ratio_scan.csv).

Target fibres: the fibres whose AP, with the cathode alone, reaches the end of the nerve on the anode's side. For each ratio
r = I_anode / I_cathode the AP that reaches that end is labelled by where it started (pass: at the cathode; anode / anode_break:
near the anode, during / after the anode pulse; cuff_end: at a cuff opening; ongoing: before the stimulus, i.e. the DC anode fires
the fibre by itself; block: nothing arrives; none: the cathode no longer fires the fibre).

Figures (results/anode_ratio/):
    ratio_outcomes_<type>.png   outcome fractions vs ratio; rows: anode distance, columns: timing paradigm (cathode at 50 %
                                recruitment)
    ratio_vs_current_<type>.png fraction blocked and fraction re-excited vs ratio for the four cathode currents (paradigm W)
    ratio_mechanism.png         paradigm P: per fibre, the first ratio with an AP from a cuff opening against the prediction
                                r* = 1 + I_opening / Ic (left), and r* against the cathode current (right)
    ratio_origin.png            where the re-excited APs start (z) and when (from the cathode pulse)
    ratio_field.png             potential and activating function along two fibres for cathode AS20 + anode AS14 at several ratios
                                (needs results/anode_ratio/profiles.csv from scripts/anode_ratio_profiles.js)
Tables: ratio_summary.csv (fractions per configuration), ratio_onsets.csv (first ratio with >= 10 % re-excited, ratio with
>= 50 % blocked, best ratio and its clean-block fraction), ratio_field_balance.csv (per fibre, the ratio at which the
depolarisation at a cuff opening equals the one under the cathode).
Run: python scripts/plot_anode_ratio.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "anode_ratio"
LAB = ["pass", "block", "anode", "anode_break", "cuff_end", "ongoing", "other", "none"]
COL = {"pass": "#4c9be8", "block": "#2fae66", "anode": "#e8604c", "anode_break": "#f2a33a", "cuff_end": "#a05cd6", "ongoing": "#7a4b2a",
       "other": "#8a8a8a", "none": "#cfcfcf"}
NAME = {"pass": "passes (AP from the cathode)", "block": "blocked", "anode": "re-excited near the anode (during the pulse)",
        "anode_break": "re-excited near the anode (anode break)", "cuff_end": "re-excited at a cuff opening", "ongoing": "fired by the DC anode before the stimulus",
        "other": "started elsewhere", "none": "cathode no longer fires"}
PAR = {"P": "P: anode 0.1 ms, with the cathode", "W": "W: anode 0.5 ms, from the cathode", "D": "D: DC anode (viewer)"}
REEXC = ["anode", "anode_break", "cuff_end", "ongoing", "other"]


def load():
    df = pd.read_csv(OUT / "ratio_scan.csv")
    base = df[df.ratio == 0][["type", "anode", "recruit", "fibre", "anode_side"]].rename(columns={"anode_side": "alone"})
    df = df.merge(base, on=["type", "anode", "recruit", "fibre"])
    # ratio 0 (cathode alone) belongs to every paradigm
    zero = df[df.ratio == 0]
    df = pd.concat([df[df.ratio > 0]] + [zero.assign(paradigm=p) for p in ["P", "W", "D"]], ignore_index=True)
    return df[df.alone == "pass"].copy()          # target fibres


def summary(t):
    g = t.groupby(["type", "dist_mm", "recruit", "Ic_uA", "paradigm", "ratio"])
    s = g.anode_side.value_counts(normalize=True).unstack(fill_value=0).reindex(columns=LAB, fill_value=0)
    s["n"] = g.size()
    s["reexcited"] = s[REEXC].sum(axis=1)
    return s.reset_index()


def onsets(s):
    rows = []
    for key, g in s.groupby(["type", "dist_mm", "recruit", "Ic_uA", "paradigm"]):
        g = g.sort_values("ratio")
        first = lambda m: g.ratio[m].min() if m.any() else np.nan
        best = g.loc[(g.block - g.reexcited).idxmax()]
        rows.append(dict(zip(["type", "dist_mm", "recruit", "Ic_uA", "paradigm"], key), n=int(g.n.iloc[0]),
                         r_reexc10=first(g.reexcited >= 0.10), r_block50=first(g.block >= 0.50), r_block90=first(g.block >= 0.90),
                         best_ratio=best.ratio, best_block=round(best.block, 2), best_reexc=round(best.reexcited, 2),
                         max_block=round(g.block.max(), 2)))
    return pd.DataFrame(rows)


def stack(ax, g):
    x = g.ratio.values
    ax.stackplot(x, *[g[k].values for k in LAB], colors=[COL[k] for k in LAB], step="mid" if False else None, alpha=0.95)
    ax.set_xlim(0, x.max()); ax.set_ylim(0, 1)
    for r in (1, 1.5, 2):
        ax.axvline(r, color="k", lw=0.5, ls=":")


def fig_outcomes(s, typ):
    sub = s[(s.type == typ) & (s.recruit == 0.5)]
    dists = sorted(sub.dist_mm.unique())
    fig, axs = plt.subplots(len(dists), 3, figsize=(12, 2.4 * len(dists)), sharex=True, sharey=True)
    for i, dm in enumerate(dists):
        for j, p in enumerate(["P", "W", "D"]):
            g = sub[(sub.dist_mm == dm) & (sub.paradigm == p)].sort_values("ratio")
            ax = axs[i, j]
            if len(g):
                stack(ax, g)
                ax.text(0.98, 0.04, f"n = {int(g.n.iloc[0])}", ha="right", va="bottom", transform=ax.transAxes, fontsize=7)
            if i == 0: ax.set_title(PAR[p], fontsize=9)
            if j == 0: ax.set_ylabel(f"anode {dm:g} mm\nfraction", fontsize=9)
            if i == len(dists) - 1: ax.set_xlabel("I_anode / I_cathode")
    ic = sub.Ic_uA.iloc[0]
    fig.suptitle(f"{typ} contacts, one cathode (−{ic:g} µA, 50 % recruitment) + one anode: AP at the anode-side end of the nerve", fontsize=10)
    h = [plt.Rectangle((0, 0), 1, 1, color=COL[k]) for k in LAB]
    fig.legend(h, [NAME[k] for k in LAB], loc="lower center", ncol=4, fontsize=8, frameon=False)
    fig.tight_layout(rect=(0, 0.06, 1, 0.97))
    fig.savefig(OUT / f"ratio_outcomes_{typ}.png", dpi=150); plt.close(fig)


def fig_current(s, typ, par="W"):
    sub = s[(s.type == typ) & (s.paradigm == par)]
    dists = sorted(sub.dist_mm.unique())
    fig, axs = plt.subplots(1, len(dists), figsize=(3.2 * len(dists), 3.2), sharey=True)
    cm = plt.cm.viridis
    for j, dm in enumerate(dists):
        ax = axs[j]
        for k, (rc, g) in enumerate(sub[sub.dist_mm == dm].groupby("recruit")):
            g = g.sort_values("ratio"); c = cm(k / 3.5)
            ax.plot(g.ratio, g.block, "-o", ms=3, color=c, label=f"{rc:.0%} ({g.Ic_uA.iloc[0]:g} µA)")
            ax.plot(g.ratio, g.reexcited, "--", color=c)
        ax.set_title(f"anode {dm:g} mm", fontsize=9); ax.set_xlabel("I_anode / I_cathode"); ax.set_ylim(0, 1)
        for r in (1, 1.5, 2): ax.axvline(r, color="k", lw=0.5, ls=":")
    axs[0].set_ylabel("fraction of target fibres"); axs[0].legend(title="cathode: recruitment", fontsize=7, title_fontsize=7)
    fig.suptitle(f"{typ}, {PAR[par]}: blocked (solid) and re-excited (dashed)", fontsize=10)
    fig.tight_layout(); fig.savefig(OUT / f"ratio_vs_current_{typ}.png", dpi=150); plt.close(fig)


def fig_mechanism(t):
    """Paradigm P (both pulses 0.1 ms). Prediction: the AP at the cuff opening appears when the net current (r - 1) * Ic reaches
    the threshold of the opening, i.e. the threshold of the anode alone (which fires the fibres at the opening), so
    r* = 1 + thr_anode / Ic. Left: predicted vs observed first ratio, per fibre. Right: r* vs the cathode current."""
    p = t[(t.paradigm == "P") & (t.ratio > 0)]
    obs = p[p.anode_side == "cuff_end"].sort_values("ratio").groupby(["type", "anode", "recruit", "fibre"], as_index=False).first()
    obs["r_pred"] = 1 + obs["thr_anode_0.1_uA"] / obs.Ic_uA
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    rng = np.random.default_rng(0)
    for typ, col in (("shank", "#e8604c"), ("cuff", "#a05cd6")):
        f = obs[obs.type == typ]
        axs[0].scatter(f.r_pred, f.ratio + rng.uniform(-0.06, 0.06, len(f)), s=8, alpha=0.45, color=col, label=f"{typ} ({len(f)})")
    axs[0].plot([1, 6.5], [1, 6.5], "k-", lw=0.7)
    axs[0].set_xlabel("predicted: 1 + threshold of the anode alone / Ic"); axs[0].set_ylabel("observed: first ratio with an AP from a cuff opening")
    axs[0].set_xlim(1, 6.5); axs[0].set_ylim(0.5, 6.5); axs[0].legend(fontsize=8)
    axs[0].set_title("P: both pulses 0.1 ms (grid of ratios: 0.25-0.5 steps)", fontsize=9)
    ic = np.linspace(30, 600, 200)
    th = pd.read_csv(OUT / "thresholds.csv")
    a = th[(th.polarity == "anodic") & (th.width_ms == 0.1)].threshold_uA.dropna()
    q10, q50, q90 = np.percentile(a, [10, 50, 90])
    axs[1].fill_between(ic, 1 + q10 / ic, 1 + q90 / ic, color="#a05cd6", alpha=0.25, label="10-90 % of the fibres")
    axs[1].plot(ic, 1 + q50 / ic, color="#a05cd6", label=f"median (threshold of the opening {q50:.0f} µA)")
    a5 = th[(th.polarity == "anodic") & (th.width_ms == 0.5)].threshold_uA.dropna().median()
    axs[1].plot(ic, a5 / ic, "--", color="#4c9be8", label=f"anode 0.5 ms after a 0.1 ms cathode: r ≈ {a5:.0f} µA / Ic")
    for r in (1.5, 2): axs[1].axhline(r, color="k", lw=0.5, ls=":")
    axs[1].set_ylim(0, 6); axs[1].set_xlabel("cathode current Ic [µA]"); axs[1].set_ylabel("ratio at which the opening fires")
    axs[1].legend(fontsize=7); axs[1].set_title("the ratio is not a constant: r* = 1 + I_opening / Ic", fontsize=9)
    fig.tight_layout(); fig.savefig(OUT / "ratio_mechanism.png", dpi=150); plt.close(fig)
    return obs


def fig_origin(t):
    re = t[t.anode_side.isin(REEXC)]
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.6))
    for lab in REEXC:
        g = re[re.anode_side == lab]
        if len(g): axs[0].hist(g.anode_side_z0 - g.z_anode_mm, bins=np.arange(-20, 20.5, 0.5), color=COL[lab], alpha=0.8, label=NAME[lab])
    axs[0].set_xlabel("start of the AP minus anode position [mm] (toward the cathode < 0 < away)"); axs[0].set_ylabel("count"); axs[0].legend(fontsize=7)
    for p, c in zip(["P", "W", "D"], ["#e8604c", "#4c9be8", "#2fae66"]):
        g = re[re.paradigm == p]
        if len(g): axs[1].hist(g.anode_side_t0, bins=np.arange(-0.2, 3, 0.05), color=c, alpha=0.6, label=PAR[p])
    axs[1].set_xlabel("start time of the re-excited AP after the cathode pulse [ms]"); axs[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(OUT / "ratio_origin.png", dpi=150); plt.close(fig)


def node_af(p, contact, fibre):
    """second difference of the potential at the nodes (1.15 mm), µV per µA: > 0 depolarises a fibre under a positive current"""
    g = p[(p.contact == contact) & (p.fibre == fibre)]
    zn = np.arange(-33.3, 33.4, 1.15)
    v = np.interp(zn, g.z_mm.values, g.V_uV_per_uA.values)
    a = np.full_like(v, np.nan); a[1:-1] = v[2:] - 2 * v[1:-1] + v[:-2]
    return zn, v, a


def fig_field(cathode=20, anode=14, ratios=(1, 1.5, 2, 3)):
    """field of cathode Ic + anode r*Ic along two fibres: one of the 10 % most excitable by the cathode, and the median one"""
    p = pd.read_csv(OUT / "profiles.csv")
    th = pd.read_csv(OUT / "thresholds.csv")
    c = th[(th.contact == cathode) & (th.polarity == "cathodic")].dropna().sort_values("threshold_uA")
    picks = [(int(c.fibre.iloc[len(c) // 10]), "10th percentile of the cathodic threshold"), (int(c.fibre.iloc[len(c) // 2]), "median cathodic threshold")]
    fig, axs = plt.subplots(2, 2, figsize=(13, 6), sharex=True)
    cm = plt.cm.magma
    za = {14: -6.3, 8: -8.3, 2: -10.3, 26: 4.3}.get(anode, 0)
    for col, (fibre, what) in enumerate(picks):
        zn, vc, ac = node_af(p, cathode, fibre)
        _, va, aa = node_af(p, anode, fibre)
        for k, r in enumerate(ratios):
            cl = cm(0.15 + 0.7 * k / len(ratios))
            axs[0, col].plot(zn, -vc + r * va, color=cl, label=f"r = {r:g}")
            axs[1, col].plot(zn, -ac + r * aa, color=cl)
        axs[1, col].plot(zn, -ac, "--", color="#4c9be8", lw=1, label="cathode alone")
        for ax in axs[:, col]:
            for z in (-15, 15): ax.axvspan(z - 0.3, z + 0.3, color="#cccccc", alpha=0.6)
            ax.axvline(-4.3, color="#4c9be8", lw=0.6); ax.axvline(za, color="#e8604c", lw=0.6); ax.axhline(0, color="k", lw=0.4)
        axs[0, col].set_title(f"fibre {fibre} ({what})", fontsize=9)
        axs[1, col].set_xlabel("z along the nerve [mm] (grey: cuff openings; blue: cathode; red: anode)")
    axs[0, 0].set_ylabel("V_e per µA of Ic [µV]"); axs[0, 0].legend(fontsize=8, ncol=4)
    axs[1, 0].set_ylabel("Δ²V_e at the nodes per µA of Ic [µV]\n(> 0 depolarises)"); axs[1, 0].legend(fontsize=8, loc="lower left")
    fig.suptitle(f"cathode AS{cathode} (−Ic) + anode AS{anode} (+r·Ic): potential and activating function along two fibres", fontsize=10)
    fig.tight_layout(); fig.savefig(OUT / "ratio_field.png", dpi=150); plt.close(fig)
    # depolarisation at the cuff opening vs at the cathode, all fibres: the ratio at which the opening matches the cathode
    rows = []
    for f in p.fibre.unique():
        zn, _, ac = node_af(p, cathode, f); _, _, aa = node_af(p, anode, f)
        end = (np.abs(zn) > 13) & (np.abs(zn) < 19)
        k = np.nanargmax(-ac); dep_c = -ac[k]
        # r at which the depolarisation at the best node near an opening equals the one under the cathode
        e = np.where(end)[0]; j = e[np.nanargmax(aa[e])]
        rows.append(dict(fibre=f, dep_cathode=dep_c, dep_end_anode=aa[j], dep_end_cathode=-ac[j], z_end=zn[j],
                         r_equal=(dep_c - (-ac[j])) / aa[j] if aa[j] > 0 else np.nan))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    t = load()
    s = summary(t)
    s.to_csv(OUT / "ratio_summary.csv", index=False, float_format="%.3f")
    o = onsets(s)
    o.to_csv(OUT / "ratio_onsets.csv", index=False)
    for typ in s.type.unique():
        fig_outcomes(s, typ); fig_current(s, typ)
    first = fig_mechanism(t)
    fig_origin(t)
    pd.set_option("display.width", 200); pd.set_option("display.max_rows", 200)
    print(o.to_string(index=False))
    fld = fig_field()
    fld.to_csv(OUT / "ratio_field_balance.csv", index=False, float_format="%.3f")
    print("\nAS20 + AS14: ratio at which the depolarisation at a cuff opening equals the one under the cathode (per fibre):")
    print(fld.r_equal.describe(percentiles=[0.1, 0.5, 0.9]).round(2))
    first["err"] = first.ratio - first.r_pred
    print("\nP: first ratio with an AP from a cuff opening minus the prediction 1 + thr_anode / Ic, per fibre:")
    print(first.groupby("type").err.describe(percentiles=[0.1, 0.5, 0.9]).round(2))
