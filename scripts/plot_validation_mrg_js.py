"""Figure of the validation of the in-browser MRG fibre against NEURON (reads results/block/validate_mrg_js.json).

Left: cathodic 50 us threshold of 240 fibre/contact pairs, JavaScript against NEURON (log-log, identity line, +-10 % band).
Right: anodal 1 ms pulse alone, number of AP crossings over all nodes, NEURON and JavaScript for each fibre and current.
Writes results/block/validate_mrg_js.png (copied into results/main3d by export_gallery for figure.html when present).
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
R = json.loads((ROOT / "results" / "block" / "validate_mrg_js.json").read_text())
fig, ax = plt.subplots(1, 2, figsize=(13, 5.2), gridspec_kw={"width_ratios": [1.1, 1]})
th = R["thresholds"]
n = np.array([r["neuron_A"] for r in th["rows"]]) * 1e6
j = np.array([r["js_A"] for r in th["rows"]]) * 1e6
ok = np.isfinite(n) & np.isfinite(j)
fas = np.array([r["fascicle"] for r in th["rows"]])[ok]
sc = ax[0].scatter(n[ok], j[ok], c=fas, cmap="tab10", vmin=1, vmax=10, s=22, edgecolor="k", linewidth=0.3)
lim = [min(n[ok].min(), j[ok].min()) * 0.8, max(n[ok].max(), j[ok].max()) * 1.2]
ax[0].plot(lim, lim, "k-", lw=1, label="identity")
ax[0].fill_between(lim, np.array(lim) * 0.9, np.array(lim) * 1.1, color="0.85", label="±10 %", zorder=0)
ax[0].set(xscale="log", yscale="log", xlim=lim, ylim=lim, xlabel="NEURON threshold (µA, 50 µs cathodic)", ylabel="JavaScript threshold (µA)")
ax[0].set_title(f"Thresholds, {th['n']} fibre/contact pairs\nmedian JS/NEURON = {th['ratio_median']:.3f}, "
                f"10–90 % = {th['ratio_p10']:.3f}–{th['ratio_p90']:.3f}, Spearman = {th['spearman']:.3f}", fontsize=10)
ax[0].legend(loc="upper left", fontsize=8)
cb = fig.colorbar(sc, ax=ax[0], ticks=range(1, 11)); cb.set_label("fascicle")
rows = R["anodal"]
lab = [f"AS{r['contact']} / fibre {r['fibre']}\n{r['anode_uA']:.0f} µA" for r in rows]
x = np.arange(len(rows))
ax[1].bar(x - 0.2, [r["neuron_APs"] for r in rows], 0.4, label="NEURON", color="#0072B2")
ax[1].bar(x + 0.2, [r["js_APs"] for r in rows], 0.4, label="JavaScript", color="#E69F00")
ax[1].set_xticks(x); ax[1].set_xticklabels(lab, rotation=90, fontsize=7)
ax[1].set(ylabel="AP crossings over all nodes (0 = anode did not fire the fibre)")
ax[1].set_title("Anodal 1 ms pulse alone: does the anode itself fire the fibre?", fontsize=10)
ax[1].legend(fontsize=8)
cv = R["cv"]
fig.suptitle(f"In-browser MRG fibre (viewer/mrg_fibre.js) against NEURON, same FEM potentials, 30 mm device   "
             f"(conduction velocity: NEURON {cv['neuron']:.1f} m/s, JS {cv['js']:.1f} m/s)", fontsize=11)
fig.tight_layout()
out = ROOT / "results" / "block" / "validate_mrg_js.png"
fig.savefig(out, dpi=150)
print(out)
