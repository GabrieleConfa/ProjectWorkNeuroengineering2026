"""Cathodic (depolarisation) block with a long pulse on the FEM potentials of the 30 mm device (MRG fibre of viewer/mrg_fibre.js).

B = long cathodic pulse (ramp r ms, plateau P ms) on the given contacts; A = AS2 -I_A (0.1 ms) at t_A on the plateau. Per sampled fibre:
does the AP of A reach the muscle end (far node) after t_A?  does the onset (before t_A) reach the ends?  Anodes can be added to the pattern
("+" sign) to see whether they confine the block / suppress the onset.   Run: python scripts/block_cathodic_fem.py "-29" [ramp] [plateau] [I_A_uA] [amps_mA]
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np, h5py
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "block")); sys.path.insert(0, str(Path(__file__).resolve().parent))
import validate_mrg_js as vj
import anode_design as ad

spec = sys.argv[1]
ramp = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
plateau = float(sys.argv[3]) if len(sys.argv) > 3 else 14.0
I_A = (float(sys.argv[4]) if len(sys.argv) > 4 else 70.0) * 1e-6
AMPS = [float(x) * 1e-3 for x in sys.argv[5].split(",")] if len(sys.argv) > 5 else [0.1e-3, 0.2e-3, 0.5e-3, 1e-3, 2e-3, 4e-3]
with h5py.File(vj.H5, "r") as f:
    cid = f["contact_id"][:].ravel().astype(int); z_c = f["contact_z_m"][:].ravel(); fasc = f["fascicle"][:].ravel().astype(int)
    z = f["z_m"][:].ravel(); V = f["V_perA"][:]
row = {int(c): k for k, c in enumerate(cid)}
W = {}
for it in spec.split(","):
    W[int(it.lstrip("+-"))] = -1.0 if it.startswith("-") else 1.0      # "-29": cathode 29 ; "+31": anode 31 (current ratio 1)
zn = ad.node_positions(vj.DIAM, vj.PAR["mrg"]["fibreLength_m"], float(z_c[row[1]]))
base = {"nNodes": len(zn), "diam": vj.DIAM, "zFirstNode_mm": float(zn[0] * 1e3), "nZ": len(z), "zProf_mm": (z * 1e3).tolist()}
rng = np.random.default_rng(3)
fib = np.concatenate([rng.choice(np.flatnonzero(fasc == k), size=min(6, (fasc == k).sum()), replace=False) for k in range(1, 11)])
nm = int(np.argmin(np.abs(zn - 0.029))); nb = int(np.argmin(np.abs(zn + 0.029)))
prof = {"a": np.concatenate([V[row[2], i].astype(float) for i in fib]).tolist(),
        "b": np.concatenate([sum(w * V[row[c], i].astype(float) for c, w in W.items()) for i in fib]).tolist()}
t0 = 0.2; tA = t0 + ramp + 6.0; T = t0 + 2 * ramp + plateau
def trap(amp, n=20):
    return [[t0 + ramp * j / n, T - ramp * j / n, amp / n] for j in range(n)]
def run(jobs): return vj.run_js({**base, "profiles": prof, "jobs": jobs}, "cat")
mk = lambda drives: [{"kind": "run", "drives": drives, "fibre": q, "tStop_ms": T + 3, "dt_ms": 0.005} for q in range(len(fib))]
pulse = [[tA, tA + 0.1, -I_A]]
ref = run(mk([{"profile": "a", "pulses": pulse}]))
fires = np.array([any(k == nm and t > tA for k, t in zip(e["n"], e["t"])) for e in ref])
print(f"pattern {spec}: ramp {ramp} ms, plateau {plateau} ms, A at {tA:.1f} ms; A alone reaches the muscle in {fires.sum()} of {len(fib)} sampled fibres")
for s in AMPS:
    ab = run(mk([{"profile": "a", "pulses": pulse}, {"profile": "b", "pulses": trap(s)}])); b = run(mk([{"profile": "b", "pulses": trap(s)}]))
    reach = np.array([any(k == nm and t > tA for k, t in zip(e["n"], e["t"])) for e in ab])
    reach_b = np.array([any(k == nb and t > tA for k, t in zip(e["n"], e["t"])) for e in ab])
    onset = np.array([any(k in (nm, nb) and t < tA for k, t in zip(e["n"], e["t"])) for e in b])
    print(f"  B {s*1e3:5.2f} mA: AP of A reaches the muscle in {(fires & reach).sum():2d} of {fires.sum()} (blocked {(fires & ~reach).sum():2d}); brain side {reach_b[fires].sum():2d}/{fires.sum()}; "
          f"onset reaches the ends in {onset.sum()} of {len(fib)} fibres", flush=True)
