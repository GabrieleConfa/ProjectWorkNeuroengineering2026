"""Search for an anodal block of the volley of one fascicle, with the MRG fibre (viewer/mrg_fibre.js, validated against NEURON).

Question (user, 2026-12-02): which anodes (how many, which contacts, how much current) stop the action potentials of a target
fascicle on their way to the muscle, without the anodes firing fibres themselves? "Physiologically correct": MRG fibre, FEM
potentials of this nerve (30 mm device), safe charge per contact (Shannon / charge density) reported next to every result.

Method
    1. stimulus A = cathode on AS 2 (station -4); target fascicle = the one with the lowest threshold; A = 1.2 x its 10 % threshold;
    2. block configurations from the mixed-integer program of src/block/anode_design.py (N contacts, K consecutive nodes
       hyperpolarised around z0, depolarisation of every node of every fibre bounded), for N = 1..4;
    3. each design scaled in current and simulated with the MRG fibre: (a) A + B on the fibres of the target fascicle that A fires:
       how many still reach the muscle end; (b) B alone on a sample of fibres of all fascicles: how many it fires itself.
    "Blocked" = fibres of the target that A fires and that no longer reach the muscle; "extra" = fibres fired by B alone.
Output: results/block/explore_block_js.csv and a summary on the terminal (best settings: most blocked with extra = 0).
Run: <python with NEURON env> scripts/explore_block_js.py       (about 10-20 min)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src" / "block"))
sys.path.insert(0, str(ROOT / "scripts"))
import anode_design as ad  # noqa: E402
import validate_mrg_js as vj  # noqa: E402

H5, PAR, DIAM = vj.H5, vj.PAR, vj.DIAM
T_A = 1.2                                          # ms: A is launched while the block B is on its plateau


def main():
    import h5py
    with h5py.File(H5, "r") as f:
        cid = f["contact_id"][:].ravel().astype(int)
        z_c = f["contact_z_m"][:].ravel()
        fasc = f["fascicle"][:].ravel().astype(int)
        z = f["z_m"][:].ravel()
        V = f["V_perA"][:]
    row = {int(c): k for k, c in enumerate(cid)}
    z_prox = float(z_c[row[1]])
    zn = ad.node_positions(DIAM, PAR["mrg"]["fibreLength_m"], z_prox)
    nN = len(zn)
    base = {"nNodes": nN, "diam": DIAM, "zFirstNode_mm": float(zn[0] * 1e3)}
    rng = np.random.default_rng(3)
    # ---- 1. stimulus and target -------------------------------------------------------------------------------------------
    stride3 = np.arange(0, V.shape[1], 3)
    prof = {"a": np.concatenate([V[row[2], i].astype(float) for i in stride3]).tolist()}
    jobs = [{"kind": "threshold", "profile": "a", "fibre": q, "onset_ms": 0.5, "width_ms": 0.05, "tStop_ms": 3.0, "startA": 5e-6,
             "maxA": 2e-3, "tol": 0.03} for q in range(len(stride3))]
    th = np.array(vj.run_js({**base, "nZ": len(z), "zProf_mm": (z * 1e3).tolist(), "profiles": prof, "jobs": jobs}, "ex_th"), dtype=float)
    fs = fasc[stride3]
    th10 = {k: np.nanpercentile(th[fs == k], 10) for k in range(1, 11) if np.isfinite(th[fs == k]).any()}
    target = min(th10, key=th10.get)
    I_A = 1.2 * th10[target]
    print("10 % thresholds of AS2 per fascicle (uA):", {k: round(v * 1e6, 1) for k, v in th10.items()})
    print(f"target F{target}, stimulus AS2 -{I_A*1e6:.0f} uA")
    # fibres: all fibres of the target + a sample of 6 per fascicle for the self-excitation check
    tgt = np.flatnonzero(fasc == target)
    samp = np.concatenate([rng.choice(np.flatnonzero(fasc == k), size=min(6, (fasc == k).sum()), replace=False) for k in range(1, 11)])
    fib = np.unique(np.concatenate([tgt, samp]))
    # ---- 2. reference: which fibres A fires and sends to the muscle ----------------------------------------------------------
    def drive_job(q, drives):
        return {"kind": "run", "drives": drives, "fibre": q, "tStop_ms": 6.0}
    profs = {"a": np.concatenate([V[row[2], i].astype(float) for i in fib]).tolist()}
    nm = int(np.argmin(np.abs(zn - 0.029)))
    nb = int(np.argmin(np.abs(zn + 0.029)))
    ref = vj.run_js({**base, "nZ": len(z), "zProf_mm": (z * 1e3).tolist(), "profiles": profs,
                     "jobs": [drive_job(q, [{"profile": "a", "pulses": [[T_A, T_A + 0.05, -I_A]]}]) for q in range(len(fib))]}, "ex_ref")
    def reached(ev, n):                                  # only APs after A: those born at the flanks of B during its ramp do not count
        return any(nn == n and t > T_A for nn, t in zip(ev["n"], ev["t"]))
    fired_to_muscle = np.array([reached(e, nm) for e in ref])
    is_t = np.isin(fib, tgt)
    print(f"A alone: {int((fired_to_muscle & is_t).sum())} of {int(is_t.sum())} target fibres reach the muscle end;"
          f" other fascicles (sample): {int((fired_to_muscle & ~is_t).sum())} of {int((~is_t).sum())}")
    # ---- 3. block designs ------------------------------------------------------------------------------------------------------
    A = ad.unit_af(H5, zn)
    tfib_idx = [int(i) for i in np.flatnonzero(is_t & fired_to_muscle)]          # positions in `fib` of the fibres to block
    rows = []
    allowed = [int(c) for c in cid if c > 24]                                     # distal contacts (stations +1 ... +4)
    for z0_mm in (4.0, 6.0, 8.0):
        n0 = int(np.argmin(np.abs(zn * 1e3 - z0_mm)))
        for K in (1, 2, 3):
            nodes = list(range(n0, n0 + K))
            for N in (1, 2, 3, 4):
                d = ad.design(A["A"], A["contact_id"], allowed=allowed, target_fibres=[int(fib[i]) for i in tfib_idx], block_nodes=nodes,
                              protect_nodes=[], n_max=N, time_limit_s=60)
                if d is None:
                    continue
                w = d["weights"]
                bprof = {"b": np.concatenate([sum(float(wc) * V[row[int(c)], i].astype(float) for c, wc in w.items()) for i in fib]).tolist()}
                profB = {**profs, **bprof}
                # currents: scale of the largest contact (A) 5 ... 400 uA
                for s in (5e-6, 10e-6, 20e-6, 40e-6, 80e-6, 160e-6, 320e-6):
                    stair = [[0.2 + 0.3 * j / 6, 0.2 + 0.3 * (j + 1) / 6, s * (j + 1) / 6] for j in range(6)] + [[0.5, 2.5, s]] + \
                            [[2.5 + 0.3 * j / 6, 2.5 + 0.3 * (j + 1) / 6, s * (6 - j - 1) / 6] for j in range(6)]
                    jobs = [drive_job(q, [{"profile": "a", "pulses": [[T_A, T_A + 0.05, -I_A]]}, {"profile": "b", "pulses": stair}]) for q in tfib_idx]
                    jobs += [drive_job(q, [{"profile": "b", "pulses": stair}]) for q in range(len(fib))]
                    out = vj.run_js({**base, "nZ": len(z), "zProf_mm": (z * 1e3).tolist(), "profiles": profB, "jobs": jobs}, "ex_b")
                    with_b = out[:len(tfib_idx)]; alone = out[len(tfib_idx):]
                    still = sum(reached(e, nm) for e in with_b)
                    brain_still = sum(reached(e, nb) for e in with_b)
                    extra = sum(len(e["t"]) > 0 for e in alone)
                    rows.append({"z0_mm": z0_mm, "K": K, "N": N, "contacts": json.dumps({k: round(v, 3) for k, v in w.items()}),
                                 "ratio": d["ratio"], "I_max_uA": s * 1e6, "target_fibres": len(tfib_idx), "still_reach_muscle": int(still),
                                 "blocked_pct": 100 * (1 - still / len(tfib_idx)), "reach_brain": int(brain_still),
                                 "fibres_fired_by_B_alone": int(extra), "of_fibres_sampled": len(fib)})
                    print(rows[-1]["z0_mm"], K, N, f"{s*1e6:.0f} uA", f"blocked {rows[-1]['blocked_pct']:.0f} %", f"B alone fires {extra}/{len(fib)}", flush=True)
                    if extra > 0.5 * len(fib):
                        break                                                           # larger currents only fire more
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "results" / "block" / "explore_block_js.csv", index=False)
    clean = df[df.fibres_fired_by_B_alone == 0].sort_values("blocked_pct", ascending=False)
    print("\nBest settings WITHOUT fibres fired by the block itself:")
    print(clean.head(8).to_string() if len(clean) else "none")
    print("\nBest settings overall (blocked %):")
    print(df.sort_values(["blocked_pct", "fibres_fired_by_B_alone"], ascending=[False, True]).head(8).to_string())


if __name__ == "__main__":
    main()
