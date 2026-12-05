"""Figures of scripts/anode_block_mechanism.js (results/anode_block/).

fates.png    per return placement and anodic current, what happens to the stimulus AP toward the brain end
profile.png  membrane voltage just before the stimulus along the nerve (mean of the simulated fibres) at 160 uA, and the fraction
             of fast Na+ channels that are not inactivated at that voltage, h_inf(V) of the MRG node (AXNODE.mod, 37 C)
Run: python scripts/plot_anode_block.py
"""
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results" / "anode_block"
COL = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
CFG = {"single split": "1 anode AS14, returns AS8 + AS2 (split)", "ring6 split": "ring of 6 at −6.3 mm, returns behind (split)",
       "single muscle": "1 anode AS14, return AS44 (muscle end)", "single ground": "1 anode AS14, monopolar (ground)"}
FATE = {"through": "AP passes", "restart": "AP stops, a new AP starts further on", "block_depol": "stops at a depolarised node (returns)",
        "block_hyper": "stops at a hyperpolarised node (anode)", "fired_by_dc": "fired by the DC itself"}


def h_inf(v):
    q = 2.9 ** ((37 - 20) / 10)
    ex = lambda x: 0.0 if x < -100 else math.exp(x)
    y = (v + 114) / 11
    a = q * (0.062 * 11 if abs(y) < 1e-6 else 0.062 * (-(v + 114)) / (1 - ex(y)))
    b = q * 2.3 / (1 + ex(-(v + 31.8) / 13.4))
    return a / (a + b)


def fig_fates(f):
    fig, axs = plt.subplots(1, 4, figsize=(13, 4.2), sharey=True)
    for ax, (cfg, title) in zip(axs, CFG.items()):
        d = f[f.config == cfg].sort_values("I_uA")
        x = range(len(d)); bottom = [0] * len(d)
        for (k, lab), c in zip(FATE.items(), COL):
            y = (d[k] / d.n).tolist()
            ax.bar(x, y, bottom=bottom, color=c, width=0.75, edgecolor="white", linewidth=2, label=lab)
            bottom = [b + v for b, v in zip(bottom, y)]
        ax.set_xticks(list(x)); ax.set_xticklabels(d.I_uA.astype(int)); ax.set_xlabel("anodic current [µA]")
        ax.set_title(title, fontsize=9)
        for s in ["top", "right"]: ax.spines[s].set_visible(False)
    axs[0].set_ylabel("fraction of the 131 fibres\n(AP toward the brain end)")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=5, frameon=False, fontsize=8.5)
    fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig(OUT / "fates.png", dpi=150); plt.close(fig)


def fig_profile(p):
    fig, axs = plt.subplots(2, 1, figsize=(10, 6.4), sharex=True)
    for (cfg, lab), c in zip([(k, CFG[k]) for k in ["single split", "ring6 split", "single muscle"]], COL):
        d = p[(p.config == cfg) & (p.I_uA == 160) & (p.z_mm > -20) & (p.z_mm < 14)]
        axs[0].plot(d.z_mm, d.vm_mV, "-o", color=c, lw=2, ms=5, mec="white", label=lab + ", 160 µA")
        axs[1].plot(d.z_mm, [h_inf(v) for v in d.vm_mV], "-o", color=c, lw=2, ms=5, mec="white")
    marks = [(-6.3, "anode"), (-8.3, "return"), (-10.3, "return"), (10.3, "AS44"), (-4.3, "stimulus"), (-15, "cuff"), (15, "cuff")]
    for ax in axs:
        for zz, _ in marks: ax.axvline(zz, color="#9aa5b1", ls="--", lw=1)
        ax.grid(color="#eeeeee"); ax.set_axisbelow(True)
        for s in ["top", "right"]: ax.spines[s].set_visible(False)
    for zz, t in marks: axs[0].text(zz, -12, t, ha="center", fontsize=8, color="#5b6670")
    axs[0].axhline(-80, color="#5b6670", lw=1, ls=":")
    axs[0].set_ylabel("V$_m$ before the stimulus [mV]\n(mean of 131 fibres)"); axs[0].set_ylim(-130, -8)
    axs[0].legend(loc="lower left", frameon=False, fontsize=8.5)
    axs[1].set_ylabel("h$_\\infty$(V$_m$): fast Na$^+$\nchannels available"); axs[1].set_ylim(-0.03, 1.03)
    axs[1].set_xlabel("z along the nerve [mm]   (brain ←   → muscle)")
    fig.tight_layout(); fig.savefig(OUT / "profile.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    f = pd.read_csv(OUT / "fates.csv")
    fig_fates(f)
    fig_profile(pd.read_csv(OUT / "profile.csv"))
    print(f.to_string(index=False))
