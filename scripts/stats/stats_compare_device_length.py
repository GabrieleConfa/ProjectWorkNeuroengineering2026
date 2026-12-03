"""Statistical study: compare the results of the 30 mm device (current results/stats) with the 50 mm device (backup).

The device was shortened from 50 to 30 mm (sleeve ends at +-15 mm instead of +-25 mm); parts 1, 3, 4 and the uncertainty
table were re-run on the new FEM solution. This script puts the main numbers side by side.
    Part 1: access resistance and selectivity index per contact class (FEM).
    Part 3: per-contact th10 of the target fascicle and selective window (NEURON MRG), per-fascicle best selective recruitment.
    Part 4: per-fascicle selective recruitment, single contact vs pattern (8 nC and 40 nC).
    Uncertainty: the statistical table (estimate and CI95).
Output: results/stats/compare_30_vs_50mm.xlsx (one sheet per part) and a short text summary on stdout.
Run: python scripts/stats/stats_compare_device_length.py [path of the 50 mm backup]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
NEW = ROOT / "results" / "stats"
OLD = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / "archivio_risultati_vecchi" / "stats_50mm_device_backup_2026-12-02"


def side(a, b, key, cols):
    m = a[[key] + cols].merge(b[[key] + cols], on=key, suffixes=("_30mm", "_50mm"))
    for c in cols:
        is_id = any(w in c for w in ("contact", "fascicle", "design", "station"))
        if not is_id and np.issubdtype(m[c + "_30mm"].dtype, np.number) and np.issubdtype(m[c + "_50mm"].dtype, np.number):
            m[c + "_change_pct"] = (100 * (m[c + "_30mm"] / m[c + "_50mm"] - 1)).round(1)
    return m


def main():
    out, txt = {}, []
    # part 1
    a, b = (pd.read_excel(p / "part1" / "part1_model_values.xlsx", sheet_name="contacts") for p in (NEW, OLD))
    p1 = side(a, b, "contact", ["location_class", "R_access_kOhm", "target_fascicle", "selectivity_index"])
    out["part1_contacts"] = p1
    # the shank tips moved with the new device (other radius / angle), so each device is grouped by its own contact classes
    agg = lambda t: t.groupby("location_class").agg(n=("contact", "size"), R_mean_kOhm=("R_access_kOhm", "mean"), SI_median=("selectivity_index", "median"))
    cls = agg(a).join(agg(b), lsuffix="_30mm", rsuffix="_50mm").round(3)
    out["part1_by_class"] = cls.reset_index()
    same = (p1.target_fascicle_30mm == p1.target_fascicle_50mm).sum()
    moved = int(((a.radius_mm - b.radius_mm).abs() > 1e-3).sum())
    txt.append(f"Part 1: {moved}/48 contacts at another position (new shank layout): contact-by-contact changes mix length and layout")
    txt.append(f"Part 1: access resistance change {p1.R_access_kOhm_change_pct.min():+.1f} .. {p1.R_access_kOhm_change_pct.max():+.1f} % "
               f"(median {p1.R_access_kOhm_change_pct.median():+.1f} %); same AF target fascicle on {same}/{len(p1)} contacts")
    # part 3
    a, b = (pd.read_csv(p / "part3" / "part3_contacts.csv") for p in (NEW, OLD))
    p3 = side(a, b, "contact", ["target_fascicle", "th10_target_uA", "th90_target_uA", "selective_window", "max_selective_recruitment"])
    out["part3_contacts"] = p3
    same = (p3.target_fascicle_30mm == p3.target_fascicle_50mm).sum()
    txt.append(f"Part 3: th10 of the target change median {p3.th10_target_uA_change_pct.median():+.1f} % "
               f"(range {p3.th10_target_uA_change_pct.min():+.1f} .. {p3.th10_target_uA_change_pct.max():+.1f} %); same NEURON target on {same}/{len(p3)} contacts")
    a, b = (pd.read_csv(p / "part3" / "part3_fascicles.csv") for p in (NEW, OLD))
    f3 = side(a, b, "fascicle", ["best_selective_recruitment", "best_contact", "lowest_th10_uA", "contact_with_lowest_th10"])
    out["part3_fascicles"] = f3
    # part 4
    a, b = (pd.read_excel(p / "part4" / "part4_patterns.xlsx", sheet_name="summary") for p in (NEW, OLD))
    cols = [c for c in ["single: best contact", "single: selective 8 nC", "pattern: design", "pattern: contacts", "pattern: selective 8 nC",
                        "pattern: selective 40 nC", "pattern: margin M"] if c in a.columns and c in b.columns]
    p4 = side(a, b, "fascicle", cols)
    out["part4_summary"] = p4
    for c in ["single: selective 8 nC", "pattern: selective 8 nC", "pattern: selective 40 nC"]:
        if c + "_30mm" in p4:
            txt.append(f"Part 4: {c}: mean {p4[c + '_30mm'].mean():.2f} (30 mm) vs {p4[c + '_50mm'].mean():.2f} (50 mm); "
                       f"fascicles at >= 0.9: {(p4[c + '_30mm'] >= 0.9).sum()} vs {(p4[c + '_50mm'] >= 0.9).sum()}")
    # uncertainty
    a, b = (pd.read_excel(p / "uncertainty.xlsx", sheet_name="statistical") for p in (NEW, OLD))
    out["uncertainty"] = side(a, b, "quantity", ["estimate", "CI95_low", "CI95_high"])
    with pd.ExcelWriter(NEW / "compare_30_vs_50mm.xlsx") as w:
        pd.DataFrame({"item": ["what", "new", "old", "change_pct"],
                      "description": ["results of the 30 mm device against the 50 mm device, same pipeline", str(NEW.relative_to(ROOT)),
                                      "50 mm backup (" + OLD.name + ")", "100 * (30 mm / 50 mm - 1)"]}).to_excel(w, sheet_name="README", index=False)
        for k, v in out.items():
            v.to_excel(w, sheet_name=k, index=False)
    print("\n".join(txt))
    print(cls.to_string())
    print(f3.to_string(index=False))
    print(p4.to_string(index=False))
    print(NEW / "compare_30_vs_50mm.xlsx")


if __name__ == "__main__":
    main()
