"""Statistical study, part 4: how well the activating function predicts the NEURON thresholds of the final patterns.

For every fibre line a power law threshold = a_i * AF^b is fitted on the single-contact data of part 3
(48 contacts, 10 um, 50 us; b is the global exponent of part 3, a_i is fitted per fibre in log-log). The law is
then applied to the AF of every fibre under each final pattern of part 4 (sheet *summary*) and compared with
the NEURON threshold of that pattern (sheet *thresholds_all*).

Inputs : results/stats/part3/part3_activation.xlsx, results/stats/part4/part4_patterns.xlsx (or two paths given
         on the command line: part3.xlsx part4.xlsx, e.g. older versions extracted from git).
Output : printed table, one row per fascicle: pattern, number of contacts, median |predicted/NEURON - 1| [%].
Run    : python scripts/stats/stats_part4_surrogate_error.py
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2] / "results" / "stats"


def main(p3_path: Path, p4_path: Path) -> None:
    p3 = pd.read_excel(p3_path, sheet_name="thresholds_all")
    if "diam_um" in p3:                                   # main run only (no diameter / pulse-width sweeps)
        p3 = p3[(p3.diam_um == 10) & (p3.width_us == 50)]
    p4 = pd.read_excel(p4_path, sheet_name="thresholds_all")
    summ = pd.read_excel(p4_path, sheet_name="summary")

    b = np.polyfit(np.log(p3.AFmax_nodes_Vpm2_per_uA), np.log(p3.threshold_uA), 1)[0]   # global exponent
    log_a = {f: float(np.mean(np.log(d.threshold_uA) - b * np.log(d.AFmax_nodes_Vpm2_per_uA)))
             for f, d in p3.groupby("fibre")}                                            # per-fibre prefactor

    print(f"global exponent b = {b:.3f}")
    print("fascicle  design              contacts  median |error| [%]")
    for _, row in summ.iterrows():
        design = str(row["pattern: design"])
        m = re.search(r"round (\d)", design)
        tag = f"r{m.group(1)}" if m else design             # thresholds_all labels LP rounds r0, r1, ...
        d = p4[(p4.target == row["fascicle"]) & (p4.design == tag)]
        if d.empty:
            print(f"F{row['fascicle']:<8} {design:<20} (no thresholds stored)")
            continue
        pred = np.exp([log_a[f] + b * np.log(a) for f, a in zip(d.fibre, d.AFmax_nodes_Vpm2_per_uA)])
        err = np.abs(pred / d.threshold_uA.values - 1) * 100
        print(f"F{row['fascicle']:<8} {design:<20} {int(row['pattern: contacts']):>8}  {np.nanmedian(err):6.1f}")


if __name__ == "__main__":
    if len(sys.argv) == 3:
        main(Path(sys.argv[1]), Path(sys.argv[2]))
    else:
        main(ROOT / "part3" / "part3_activation.xlsx", ROOT / "part4" / "part4_patterns.xlsx")
