"""Where and when does an anode fire a fibre?  (MRG fibre of viewer/mrg_fibre.js, FEM potentials of the 30 mm device)

For a single anodic contact driven by a trapezoid (ramp, plateau, ramp) the script reports, per amplitude, how many of the sampled
fibres fire, WHERE the first action potential starts (distance of the node from the contact, in mm) and WHEN (during the ramp up,
the plateau, the ramp down or after the end of the pulse). Distinguishes virtual-cathode excitation (next to the anode, during the
pulse) from anodal-break excitation (after the pulse) and from artefacts at the fibre ends.
Run: python scripts/block_diagnose.py [contact] [z_mm]
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import validate_mrg_js as vj
import h5py
import anode_design as ad

def trapezoid(t0, ramp, plateau, amp):
    """pulses list of 40 steps per ramp (the driver sums step pulses): amplitude amp at the plateau."""
    n = 40
    up = [[t0 + ramp * j / n, t0 + ramp * (j + 1) / n, 0.0] for j in range(n)]
    p = []
    # cumulative steps: each step adds amp/n from its start time up to the end of the down ramp
    t_end = t0 + ramp + plateau + ramp
    for j in range(n):
        p.append([t0 + ramp * j / n, t_end - ramp * j / n, amp / n])        # up step j on, off in the ramp down
    return p

def main(contact=29, per_fasc=4):
    with h5py.File(vj.H5, "r") as f:
        cid = f["contact_id"][:].ravel().astype(int); z_c = f["contact_z_m"][:].ravel()
        fasc = f["fascicle"][:].ravel().astype(int); z = f["z_m"][:].ravel(); V = f["V_perA"][:]
    row = {int(c): k for k, c in enumerate(cid)}
    zn = ad.node_positions(vj.DIAM, vj.PAR["mrg"]["fibreLength_m"], float(z_c[row[1]]))
    base = {"nNodes": len(zn), "diam": vj.DIAM, "zFirstNode_mm": float(zn[0] * 1e3), "nZ": len(z), "zProf_mm": (z * 1e3).tolist()}
    rng = np.random.default_rng(1)
    fib = np.concatenate([rng.choice(np.flatnonzero(fasc == k), size=min(per_fasc, (fasc == k).sum()), replace=False) for k in range(1, 11)])
    prof = {"b": np.concatenate([V[row[contact], i].astype(float) for i in fib]).tolist()}
    zc_mm = float(z_c[row[contact]] * 1e3)
    print(f"anode = contact {contact} (z = {zc_mm:.1f} mm), {len(fib)} fibres")
    for ramp, plateau in ((0.05, 0.5), (0.3, 1.0), (3.0, 3.0), (10.0, 10.0)):
        for s in (10e-6, 20e-6, 40e-6, 80e-6, 160e-6):
            T = 0.2 + 2 * ramp + plateau
            jobs = [{"kind": "run", "drives": [{"profile": "b", "pulses": trapezoid(0.2, ramp, plateau, s)}], "fibre": q, "tStop_ms": T + 3} for q in range(len(fib))]
            out = vj.run_js({**base, "profiles": prof, "jobs": jobs}, "diag")
            fired = [e for e in out if len(e["t"])]
            if not fired:
                print(f"ramp {ramp:5.2f} plateau {plateau:5.1f} ms  {s*1e6:5.0f} uA : no fibre fires"); continue
            first = [min(range(len(e["t"])), key=lambda k: e["t"][k]) for e in fired]
            d = [abs(zn[e["n"][k]] * 1e3 - zc_mm) for e, k in zip(fired, first)]
            ph = [("ramp up" if e["t"][k] < 0.2 + ramp else "plateau" if e["t"][k] < 0.2 + ramp + plateau else "ramp down" if e["t"][k] < T else "AFTER")
                  for e, k in zip(fired, first)]
            cnt = {p: ph.count(p) for p in set(ph)}
            print(f"ramp {ramp:5.2f} plateau {plateau:5.1f} ms  {s*1e6:5.0f} uA : {len(fired):2d}/{len(fib)} fire; start {np.median(d):.1f} mm from the contact "
                  f"(range {min(d):.1f}-{max(d):.1f}); phase {cnt}", flush=True)

if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 29)
