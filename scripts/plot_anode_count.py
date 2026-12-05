"""Figure of scripts/anode_count_study.js (results/anode_count/outcomes.csv).

outcomes.png  fixed cathode AS20 (-70 or -120 uA), DC anodes at -6.3 or -8.3 mm (1, 2, 3, 4 or 6 contacts of one station, split
              returns): fraction of the target fibres in each outcome vs total anodic current. Columns: cathode current and anode
              position; rows: outcome; one line per number of anodes.
Also prints, per configuration, the counts over all fascicles.
Run: python scripts/plot_anode_count.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results" / "anode_count"
COL = {1: "#257de0", 2: "#f47230", 3: "#00b894", 4: "#f2a600", 6: "#ee7fac"}
LAB = {1: "1 anode", 2: "2 anodes", 3: "3 anodes", 4: "4 shanks", 6: "whole station (6)"}
ROWS = [("pass", "passes\n(on time)"), ("late", "late\n(stops, new AP further on)"), ("block", "blocked\n(nothing arrives)"),
        ("silent", "silent\n(stimulus does not fire)"), ("fired_by_dc", "fired by the DC\n(no conclusion)")]


def main():
    d = pd.read_csv(OUT / "outcomes.csv")
    a = d[d.fascicle == 0].copy()
    cols = [(ic, za) for ic in sorted(a.cathode_uA.unique()) for za in sorted(a.anode_z_mm.unique(), reverse=True)]
    fig, axs = plt.subplots(len(ROWS), len(cols), figsize=(14, 13), sharex=True, sharey=True)
    for j, (ic, za) in enumerate(cols):
        sub = a[(a.cathode_uA == ic) & (a.anode_z_mm == za)]
        n_t = int(sub.targets.iloc[0])
        axs[0, j].set_title(f"cathode AS20 −{ic} µA ({n_t} targets)\nanodes at {za} mm ({abs(za + 4.3):.0f} mm from it)", fontsize=9.5)
        for i, (k, lab) in enumerate(ROWS):
            ax = axs[i, j]
            for n, c in COL.items():
                s = sub[sub.n_anodes == n].sort_values("I_total_uA")
                ax.plot(s.I_total_uA, s[k] / s.targets, "-o", color=c, lw=2, ms=4.5, mec="white", mew=1, label=LAB[n])
            ax.set_xscale("log"); ax.set_xticks([20, 40, 80, 160, 320, 640]); ax.set_xticklabels([20, 40, 80, 160, 320, 640])
            ax.minorticks_off(); ax.set_ylim(-0.04, 1.04); ax.grid(color="#eeeeee"); ax.set_axisbelow(True)
            for sp in ["top", "right"]: ax.spines[sp].set_visible(False)
            if j == 0: ax.set_ylabel(lab, fontsize=9)
            if i == len(ROWS) - 1: ax.set_xlabel("total anodic current [µA]")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=5, frameon=False, fontsize=9.5)
    fig.text(0.005, 0.5, "fraction of the target fibres", rotation=90, va="center", fontsize=10)
    fig.tight_layout(rect=(0.015, 0, 1, 0.965)); fig.savefig(OUT / "outcomes.png", dpi=150); plt.close(fig)
    keep = ["cathode_uA", "anode_z_mm", "n_anodes", "I_total_uA", "targets", "pass", "late", "block", "silent", "silent_hyper",
            "fired_by_dc", "stop_at_anode", "stop_at_return", "muscle_ok"]
    print(a[keep].sort_values(keep[:4]).to_string(index=False))


if __name__ == "__main__":
    main()
