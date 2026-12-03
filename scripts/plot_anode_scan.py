"""Figures of the DC anodal-block scan (scripts/anode_block_scan.js -> results/block/anode_scan.csv).

What it shows
    For each stimulus cathode, what happens to the APs of the stimulus with anodes on the other stations of the device:
    pass (the AP arrives), block (the AP starts at the cathode and dies at the anode), silent (the stimulus no longer fires the fibre:
    the anodes raise its threshold, or leave it refractory after their switch-on volley), excite (the anodes fire the fibre themselves,
    virtual cathodes on the flanks of the anode). Fractions of the fibres that the stimulus alone sends to that end.
    Figure 1 (anode_scan_block.png): fraction blocked vs anode current, one line per anode station, rings of 6 contacts,
        muscle side (top) and brain side (bottom).
    Figure 2 (anode_scan_outcomes.png): composition pass/block/silent/excite vs current for single, pair and ring anodes at the
        station nearest to the cathode on the muscle side (the antidromic block toward the brain is the mirror case).
Run: python scripts/plot_anode_scan.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "block"
COL = {"pass": "#4c9be8", "block": "#2fae66", "silent": "#b8b8b8", "excite": "#e8604c"}


def load():
    df = pd.concat([pd.read_csv(f) for f in [OUT / "anode_scan.csv", OUT / "anode_scan_cuff.csv", OUT / "anode_scan_local.csv"] if f.exists()], ignore_index=True)
    g = df.groupby(["cathode", "I_cathode_uA", "anode_station", "z_anode_mm", "z_cathode_mm", "anodes", "n_anodes", "I_anode_uA",
                    "ramp_ms", "delay_ms", "direction"], as_index=False)[["n", "pass", "block", "silent", "excite"]].sum()
    for k in ["pass", "block", "silent", "excite"]:
        g[k + "_f"] = g[k] / g["n"]
    return g


def fig_block(g, ramp, delay, kind="ring"):
    cats = sorted(g.cathode.unique())
    fig, ax = plt.subplots(2, len(cats), figsize=(4.6 * len(cats), 7.2), sharex=True, sharey=True, squeeze=False)
    cmap = plt.get_cmap("coolwarm")
    for j, c in enumerate(cats):
        for i, d in enumerate(["muscle", "brain"]):
            a = ax[i, j]
            s = g[(g.cathode == c) & (g.anodes == kind) & (g.ramp_ms == ramp) & (g.delay_ms == delay) & (g.direction == d)]
            zc = s.z_cathode_mm.iloc[0] if len(s) else 0
            for z, t in s.groupby("z_anode_mm"):
                t = t.sort_values("I_anode_uA")
                side = "muscle side" if z > zc else "brain side"
                a.plot(t.I_anode_uA, t.block_f, "-o", ms=3.5, color=cmap((z + 11) / 22), label=f"z {z:+.1f} mm ({side})")
                a.plot(t.I_anode_uA, t.excite_f, ":", color=cmap((z + 11) / 22), lw=1)
            a.set_xscale("log"); a.set_ylim(-0.03, 1.03); a.grid(alpha=0.3)
            a.set_title(f"cathode AS{c} ({s.I_cathode_uA.iloc[0] if len(s) else ''} µA, z {zc:+.1f} mm) → {d}", fontsize=10)
            if j == 0: a.set_ylabel(f"fraction blocked toward the {d}\n(dotted: fired by the anodes)")
            if i == 1: a.set_xlabel("anode current per contact [µA] (" + {"ring": "ring of 6 contacts", "cuff2": "2 cuff pads on the surface", "single_local": "1 anode + local return"}.get(kind, kind) + ")")
            if i == 0 and j == len(cats) - 1: a.legend(fontsize=7, loc="upper left")
    fig.suptitle(f"DC anodal block of the stimulus AP (MRG fibre, FEM field; ramp {ramp} ms, stimulus {delay} ms into the plateau)", fontsize=11)
    fig.tight_layout()
    p = OUT / ("anode_scan_block.png" if kind == "ring" else f"anode_scan_block_{kind}.png"); fig.savefig(p, dpi=150); plt.close(fig); return p


def fig_outcomes(g, ramp, delay):
    cats = sorted(g.cathode.unique())
    kinds = [k for k in ["single", "pair", "ring", "cuff2", "single_local", "pair_local"] if k in set(g.anodes)]
    fig, ax = plt.subplots(len(cats), len(kinds), figsize=(4 * len(kinds), 3.1 * len(cats)), sharey=True, squeeze=False)
    for i, c in enumerate(cats):
        tm = ((g.ramp_ms == ramp) & (g.delay_ms == delay)) | g.anodes.str.endswith("_local")      # local-return runs have their own timing
        s0 = g[(g.cathode == c) & tm & (g.direction == "muscle")]
        zc = s0.z_cathode_mm.iloc[0]
        zs = sorted(z for z in s0.z_anode_mm.unique() if z > zc)
        if not zs: continue
        z = zs[0]
        for j, kind in enumerate(kinds):
            a = ax[i, j]
            t = s0[(s0.z_anode_mm == z) & (s0.anodes == kind)].sort_values("I_anode_uA")
            x = np.arange(len(t)); bottom = np.zeros(len(t))
            for k in ["pass", "block", "silent", "excite"]:
                a.bar(x, t[k + "_f"], bottom=bottom, color=COL[k], label=k, width=0.75); bottom += t[k + "_f"].values
            a.set_xticks(x, [f"{v:g}" for v in t.I_anode_uA]); a.set_ylim(0, 1)
            a.set_title(f"AS{c} → muscle · {kind} anode at z {z:+.1f} mm ({abs(z - zc):.0f} mm away)", fontsize=9)
            if i == len(cats) - 1: a.set_xlabel("anode current per contact [µA]")
            if j == 0: a.set_ylabel("fraction of the fibres\nthe stimulus sends to the muscle")
    ax[0, -1].legend(fontsize=8, loc="upper right")
    fig.suptitle("What the anodes do to the stimulus AP\npass · block · silent (threshold raised / refractory) · excite (the anodes fire the fibre)", fontsize=11)
    fig.tight_layout()
    p = OUT / "anode_scan_outcomes.png"; fig.savefig(p, dpi=150); plt.close(fig); return p


if __name__ == "__main__":
    g = load()
    # choose the timing with the most clean blocks over the whole scan (the viewer uses it too)
    best = g[~g.anodes.str.endswith("_local")].groupby(["ramp_ms", "delay_ms"])[["block", "n"]].sum().pipe(lambda t: t.block / t.n).sort_values(ascending=False)
    print("block fraction by timing:\n", best.round(3).to_string())
    ramp, delay = best.index[0]
    print(fig_block(g, ramp, delay)); print(fig_outcomes(g, ramp, delay))
    if "cuff2" in set(g.anodes): print(fig_block(g, ramp, delay, "cuff2"))
    if "single_local" in set(g.anodes): print(fig_block(g, 2, 4, "single_local"))
    # summary table: smallest ring current that blocks >= 80 % in each direction, with excite < 20 %
    rows = []
    for (c, z, kind, d), t in g[((g.ramp_ms == ramp) & (g.delay_ms == delay)) | g.anodes.str.endswith('_local')].groupby(["cathode", "z_anode_mm", "anodes", "direction"]):
        ok = t[(t.block_f >= 0.8) & (t.excite_f < 0.2)].sort_values("I_anode_uA")
        rows.append(dict(cathode=c, z_anode_mm=z, anodes=kind, direction=d, n=int(t.n.max()), min_block_uA=ok.I_anode_uA.iloc[0] if len(ok) else np.nan,
                         max_block_frac=round(t.block_f.max(), 2), excite_at_max_I=round(t[t.I_anode_uA == t.I_anode_uA.max()].excite_f.iloc[0], 2)))
    pd.DataFrame(rows).to_csv(OUT / "anode_scan_summary.csv", index=False)
    print(OUT / "anode_scan_summary.csv")
