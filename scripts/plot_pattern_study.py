"""Tables and figures of the pattern study (scripts/pattern_study.js -> results/patterns/).

Selective stimulation: for every target fascicle, the best pattern of each type (single cathode, steer, pair, bipolar, guard) by the
selectivity index SI = f_T - max_{k != T} f_k at its best amplitude, within the charge limit of the contacts (A <= 80 uA at 0.1 ms)
and without it (A <= 300 uA).
Block: per configuration and total anodic current, the fraction of the target fibres blocked toward the brain, cleanly blocked
(the anodes alone do not fire that fibre around the time of the stimulus), re-excited, and the fibres the anodes fire by themselves.

Outputs (results/patterns/): stim_best.csv, stim_best.png, block_summary.csv, block.png.
Run: python scripts/plot_pattern_study.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "patterns"
TYPES = ["single", "steer", "pair", "bipolar", "guard"]
NAME = {"single": "single cathode", "steer": "cathode + steering anode (same station)", "pair": "two cathodes (same station)",
        "bipolar": "cathode + anode, next station (lab)", "guard": "cathode + 2 anodes on the lead (tripolar)"}
COL = {"single": "#257de0", "steer": "#f47230", "pair": "#00b894", "bipolar": "#f2a600", "guard": "#ee7fac"}
MARK = {"single": "o", "steer": "s", "pair": "D", "bipolar": "^", "guard": "v"}


def best_per_type(sel, lim):
    k = f"SI_{lim}"
    idx = sel.groupby(["target", "type"])[k].idxmax()
    b = sel.loc[idx, ["target", "type", "pattern", k, f"A_{lim}_uA", f"fT_{lim}", f"worst_{lim}", f"fWorst_{lim}", "n_target"]]
    return b.rename(columns=lambda c: c.replace(f"_{lim}", ""))


def fig_stim(best):
    targets = sorted(best.target.unique())
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
    for ax, lim, title in zip(axs, ["safe", "free"], ["within the charge limit (≤ 80 µA, 8 nC)", "without the limit (≤ 300 µA)"]):
        b = best[best.limit == lim]
        for j, t in enumerate(TYPES):
            g = b[b.type == t].set_index("target").reindex(targets)
            y = np.arange(len(targets)) + (j - 2) * 0.13
            ax.scatter(g.SI.values, y, s=42, marker=MARK[t], color=COL[t], edgecolor="white", linewidth=1.5, zorder=3, label=NAME[t])
        ax.set_title(title, fontsize=10)
        ax.set_xlim(-0.03, 1.05); ax.set_xlabel("selectivity index  SI = f$_T$ − max f$_{other}$")
        ax.grid(axis="x", color="#e5e5e5", linewidth=0.8); ax.set_axisbelow(True)
        for s in ["top", "right"]: ax.spines[s].set_visible(False)
    axs[0].set_yticks(range(len(targets))); axs[0].set_yticklabels([f"F{t}" for t in targets]); axs[0].invert_yaxis()
    axs[0].set_ylabel("target fascicle")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3, frameon=False, fontsize=8.5)
    fig.tight_layout(rect=(0, 0.1, 1, 1)); fig.savefig(OUT / "stim_best.png", dpi=150); plt.close(fig)


def fig_block(b):
    fig, axs = plt.subplots(2, 2, figsize=(11, 6.4), sharex=True, sharey=True)
    geo = ["single", "ring6", "ring4", "pads"]
    gname = {"single": "1 shank anode", "ring6": "ring of 6", "ring4": "ring of 4 shanks", "pads": "2 cuff pads"}
    for i, z in enumerate(sorted(b.anode_z_mm.unique(), reverse=True)):
        for j, ret in enumerate(["split", "ground"]):
            ax = axs[j, i]
            for k, g in enumerate(geo):
                d = b[(b.anode_z_mm == z) & (b["return"] == ret) & (b.geometry == g)].sort_values("I_total_uA")
                c = list(COL.values())[k]
                ax.plot(d.I_total_uA, d.clean_frac, "-o", color=c, linewidth=2, markersize=6, markeredgecolor="white", label=gname[g] + ": clean block")
                ax.plot(d.I_total_uA, d.fired_frac, ":", color=c, linewidth=2, label=gname[g] + ": fired by the anodes alone")
            ax.set_xscale("log"); ax.set_ylim(-0.03, 1.03)
            ax.set_xticks([40, 80, 160, 320, 640]); ax.set_xticklabels(["40", "80", "160", "320", "640"]); ax.minorticks_off()
            ax.set_title(f"anodes at z = {z} mm, return: {'split (net 0)' if ret == 'split' else 'grounded (monopolar)'}", fontsize=9.5)
            ax.grid(color="#e5e5e5", linewidth=0.8); ax.set_axisbelow(True)
            for s in ["top", "right"]: ax.spines[s].set_visible(False)
    for ax in axs[1]: ax.set_xlabel("total anodic current [µA]")
    for ax in axs[:, 0]: ax.set_ylabel("fraction")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0.1, 1, 1)); fig.savefig(OUT / "block.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    sel = pd.read_csv(OUT / "stim_selectivity.csv")
    best = pd.concat([best_per_type(sel, lim).assign(limit=lim) for lim in ["safe", "free"]])
    best.to_csv(OUT / "stim_best.csv", index=False, float_format="%.3f")
    fig_stim(best)
    b = pd.read_csv(OUT / "block.csv")
    b["clean_frac"] = b.clean_block / b.targets
    b["block_frac"] = b.block / b.targets
    b["other_frac"] = b.other / b.targets
    b["fired_frac"] = b.fired_by_anodes_alone / b["of"]
    b.to_csv(OUT / "block_summary.csv", index=False, float_format="%.3f")
    fig_block(b)
    pd.set_option("display.width", 220); pd.set_option("display.max_rows", 200)
    print(best[best.limit == "safe"].pivot(index="target", columns="type", values="SI").round(2))
    print(best[best.limit == "free"].pivot(index="target", columns="type", values="SI").round(2))
    print(b[["anode_z_mm", "geometry", "return", "I_total_uA", "targets", "block_frac", "clean_frac", "other_frac", "fired_frac",
             "at_switch_on", "on_plateau", "at_switch_off"]].to_string(index=False))
