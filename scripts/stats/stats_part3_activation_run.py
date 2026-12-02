"""Statistical study, part 3 (computation): activation thresholds of every fibre with the MRG model in NEURON.

What it runs (results/stats/part3/raw/, one CSV per run, written as soon as it is done, so the script can be
stopped and started again: finished runs are skipped)
    main   every contact (48) x every fibre line (402), 10 um MRG fibre, one cathodic rectangular pulse of
           50 us (Zelechowski 2020), monopolar (return = the grounded outer boundary of the FEM model).
           Threshold = smallest current that sends at least one action potential (AP) to either end of
           the fibre (detection nodes 5 mm from the ends). Search: doubling from a first guess, then
           bisection to 2 % (src/block/fibre_jobs.py threshold_job); NaN = no AP up to 2 mA.
    diam   four representative contacts x four other fibre diameters (5.7, 8.7, 12.8, 16 um): how the
           thresholds change with the fibre size (the median nerve has a spread of diameters).
    sd     strength-duration: two contacts, the fibres of their target fascicle, pulse widths 20 ... 1000 us
           (rheobase and chronaxie).
How the fibres sit: straight, parallel to the nerve, one per 0.1 mm grid point inside the fascicles (the
fibre lines of scripts/export_block_profiles.m). For each contact the fibre is built with a node of Ranvier
in the plane of that contact's station (best alignment; the node position relative to the contact is the
largest source of threshold scatter, see the report). The potential along each fibre is the FEM solution
for that contact (results/block/UA01_fibre_profiles.h5), scaled with the current (linear model).

First guess of each search (speed only, the result does not depend on it): threshold ~ k / AFmax, AFmax =
largest activating function at the nodes of that fibre; k is calibrated on the cached thresholds of AS 2
(results/block/volley/, computed by notebooks/block_volley.ipynb with the same settings).

Run: python scripts/stats/stats_part3_activation_run.py [main|diam|sd|all] [--workers 6]
Time: about 1 h for main, 30 min for diam, a few minutes for sd (6 worker processes).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "block"))
import fibre_jobs  # noqa: E402
from stats_common import STATS_DIR, load_profiles  # noqa: E402

RAW = STATS_DIR / "part3" / "raw"
H5 = ROOT / "results" / "block" / "UA01_fibre_profiles.h5"
MECH = ROOT / "results" / "mrg" / "model"
P = json.loads((ROOT / "results" / "block" / "UA01_block_params.json").read_text())
MRG = P["mrg"]
T_ON_S, T_AFTER_S = 0.5e-3, 2.0e-3      # rest before the pulse; time after it for the AP to reach the ends
MAX_A, TOL = 2e-3, 0.02                 # search limit and relative tolerance
DIAM_SWEEP = [5.7, 8.7, 12.8, 16.0]
DIAM_CONTACTS = [2, 28, 5, 17]          # shank in the epineurium, shank in a fascicle, two cuff pads
SD_CONTACTS = [28, 5]                   # one shank, one cuff pad
SD_WIDTHS_S = [20e-6, 50e-6, 100e-6, 200e-6, 500e-6, 1000e-6]


def af_at_nodes(V_fib: np.ndarray, z_m: np.ndarray, z_nodes: np.ndarray) -> np.ndarray:
    """Largest cathodic activating function at the nodes of each fibre [V/m^2 per A] (first guess only)."""
    Vn = np.array([np.interp(z_nodes, z_m, v) for v in V_fib])
    d = np.diff(z_nodes).mean()
    af = -(Vn[:, :-2] - 2 * Vn[:, 1:-1] + Vn[:, 2:]) / d ** 2
    return np.maximum(af.max(axis=1), 1e-3)


def calibrate_k(prof: dict, runner) -> float:
    """k in threshold ~ k / AFmax (median over fibres), from AS 2 thresholds with the same fibre settings.

    Uses the cache results/block/volley/ if it exists; otherwise (the cache belonged to the previous device length) the thresholds of
    40 fibres evenly spread over the nerve are searched here (doubling from 50 uA); only the speed of the later searches depends on it."""
    cache = ROOT / "results" / "block" / "volley" / "UA01_AS2_D10_thresholds.csv"
    c = list(prof["contact"]).index(2)
    if cache.exists():
        th = pd.read_csv(cache)["threshold_A"].to_numpy()
        af = af_at_nodes(prof["V"][c], prof["z_m"], runner.fibre.z_node_m)
    else:
        fib = np.linspace(0, len(prof["fascicle"]) - 1, 40).astype(int)
        jobs = [(int(i), {2: -1.0}, T_ON_S, 50e-6, T_ON_S + 50e-6 + T_AFTER_S, 50e-6, MAX_A, TOL) for i in fib]
        th = np.asarray(runner.map(fibre_jobs.threshold_job, jobs, chunksize=2), dtype=float)
        af = af_at_nodes(prof["V"][c][fib], prof["z_m"], runner.fibre.z_node_m)
    ok = np.isfinite(th)
    return float(np.median(th[ok] * af[ok]))


def run_contact(runner, prof, contact, k, width_s, fibres, label) -> pd.DataFrame:
    """Threshold search on the given fibres for one contact (cathodic, monopolar); returns one row per fibre."""
    c = list(prof["contact"]).index(contact)
    af = af_at_nodes(prof["V"][c][fibres], prof["z_m"], runner.fibre.z_node_m)
    guess = np.clip(0.6 * k / af * (50e-6 / width_s) ** 0.7, 1e-6, MAX_A / 2)   # wider pulse -> lower guess
    t_stop = T_ON_S + width_s + T_AFTER_S
    jobs = [(int(i), {contact: -1.0}, T_ON_S, width_s, t_stop, float(g), MAX_A, TOL) for i, g in zip(fibres, guess)]
    th = runner.map(fibre_jobs.threshold_job, jobs, chunksize=2)
    return pd.DataFrame({"run": label, "contact": contact, "diam_um": runner.fibre.diam_um, "width_us": width_s * 1e6,
                         "fibre": fibres, "fascicle": prof["fascicle"][fibres], "x_mm": prof["x_m"][fibres] * 1e3,
                         "y_mm": prof["y_m"][fibres] * 1e3, "threshold_uA": np.asarray(th) * 1e6,
                         "AFmax_nodes_Vpm2_per_uA": af * 1e-6})


def runs_for(phase: str, prof: dict) -> list:
    """List of (label, contact, diam, width, fibres) for a phase."""
    allf = np.arange(len(prof["fascicle"]))
    if phase == "main":
        return [(f"main_AS{c:02d}", c, 10.0, 50e-6, allf) for c in prof["contact"]]
    if phase == "diam":
        return [(f"diam_AS{c:02d}_D{d:g}", c, d, 50e-6, allf) for c in DIAM_CONTACTS for d in DIAM_SWEEP]
    if phase == "sd":
        part1 = pd.read_csv(STATS_DIR / "part1" / "part1_contacts.csv").set_index("contact")
        out = []
        for c in SD_CONTACTS:
            fib = allf[prof["fascicle"] == part1.loc[c, "target_fascicle"]]
            out += [(f"sd_AS{c:02d}_W{int(w * 1e6)}", c, 10.0, w, fib) for w in SD_WIDTHS_S]
        return out
    raise ValueError(phase)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("phase", nargs="?", default="all", choices=["main", "diam", "sd", "all"])
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    prof = load_profiles(H5)
    station_z = dict(zip(prof["contact"].tolist(), prof["contact_z_m"].tolist()))
    todo = []
    for ph in (["main", "diam", "sd"] if a.phase == "all" else [a.phase]):
        todo += [r for r in runs_for(ph, prof) if not (RAW / f"{r[0]}.csv").exists()]
    print(f"{len(todo)} runs to do ({a.phase}), {a.workers} workers", flush=True)
    if not todo:
        return
    # first-guess constant, on the fibre of the cached AS 2 thresholds (10 um, node at station -4). Done
    # before any pool exists: fibre_jobs keeps ONE fibre per process, and every FibreRunner resets it.
    kr = fibre_jobs.FibreRunner(H5, MRG, 10.0, -10.3e-3, MECH, 1)
    k = calibrate_k(prof, kr)
    kr.close()
    print(f"first-guess constant k = {k:.3g} A*V/m^2", flush=True)
    # group by (diameter, node alignment): one pool of workers per group (the fibre object depends on both)
    groups = {}
    for r in todo:
        groups.setdefault((r[2], round(station_z[r[1]], 6)), []).append(r)
    t_all = time.time()
    for (diam, z_al), runs in sorted(groups.items()):
        runner = fibre_jobs.FibreRunner(H5, MRG, diam, z_al, MECH, a.workers)
        try:
            for label, contact, d, w, fib in runs:
                t0 = time.time()
                df = run_contact(runner, prof, contact, k, w, fib, label)
                df.to_csv(RAW / f"{label}.csv", index=False)
                ok = np.isfinite(df.threshold_uA)
                print(f"{label}: {ok.sum()}/{len(df)} fibres fire below 2 mA, min {df.threshold_uA.min():.1f} uA  "
                      f"[{time.time() - t0:.0f} s, total {(time.time() - t_all) / 60:.0f} min]", flush=True)
        finally:
            runner.close()


if __name__ == "__main__":
    main()
