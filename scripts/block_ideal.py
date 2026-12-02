"""Does the MRG fibre block anodally at all?  Idealised test without cuff end effects.

Point-source anode (and cathode) in an infinite homogeneous medium (sigma = 0.3 S/m), fibre at distance r from the anode.
Cathode for the volley at z = -20 mm; anode at z = 0. For each anode current and waveform: does the volley reach z = +25 mm?
does the anode alone fire the fibre (virtual cathodes on the flanks)? Compare r = 0.4, 0.8 mm.
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "block")); sys.path.insert(0, str(Path(__file__).resolve().parent))
import validate_mrg_js as vj
import anode_design as ad

SIG = 0.3
LINE = [float(x) for x in sys.argv[1].split(",")] if len(sys.argv) > 1 else [0.0]
def pot(z, zs, r):   # V per A of a point source (positive = current out of the electrode)
    return 1.0 / (4 * np.pi * SIG * np.sqrt((z - zs) ** 2 + r ** 2))
def step(t0, t1, a): return [[t0, t1, a]]
def trap(t0, ramp, plateau, amp, n=40):
    t_end = t0 + 2 * ramp + plateau
    return [[t0 + ramp * j / n, t_end - ramp * j / n, amp / n] for j in range(n)]

zn = ad.node_positions(10.0, 0.068, -10.3e-3)
z = np.linspace(-34.5, 34.5, 1381)
base = {"nNodes": len(zn), "diam": 10.0, "zFirstNode_mm": float(zn[0] * 1e3), "nZ": len(z), "zProf_mm": z.tolist()}
nm = int(np.argmin(np.abs(zn - 0.025)))
def reach(ev, n, t_min=-1.0): return any(k == n and t > t_min for k, t in zip(ev["n"], ev["t"]))   # only APs after t_min: those born at the flanks of the anode during its ramp are not the volley of A
for r in (0.4,):
    prof = {"a": pot(z * 1e-3, -20e-3, r * 1e-3).tolist(), "b": (sum(pot(z * 1e-3, zs * 1e-3, r * 1e-3) for zs in LINE) / len(LINE)).tolist()}
    # cathode threshold for a 0.1 ms pulse at z=-20
    th = vj.run_js({**base, "profiles": {"a": prof["a"]}, "jobs": [{"kind": "threshold", "profile": "a", "fibre": 0, "onset_ms": 0.5, "width_ms": 0.1,
          "tStop_ms": 4, "startA": 1e-5, "maxA": 1e-1, "tol": 0.02}]}, "id")[0]
    IA = 1.5 * th
    print(f"\nr = {r} mm: cathode threshold (0.1 ms) {th*1e6:.0f} uA; stimulus A = {IA*1e6:.0f} uA", flush=True)
    for name, wf in (("ramp 1 / plateau 8 ms", (1.0, 8.0)), ("ramp 5 / plateau 10 ms", (5.0, 10.0))):
        for s in (0.2e-3, 0.5e-3, 1e-3, 2e-3, 5e-3, 10e-3, 20e-3):
            t0 = 0.2; ramp, plat = wf
            tA = t0 + ramp + 1.0   # volley launched 1 ms after the plateau begins
            jobs = [{"kind": "run", "drives": [{"profile": "a", "pulses": step(tA, tA + 0.1, -IA)}, {"profile": "b", "pulses": trap(t0, ramp, plat, s)}],
                     "fibre": 0, "tStop_ms": t0 + 2 * ramp + plat + 4, "dt_ms": 0.005},
                    {"kind": "run", "drives": [{"profile": "b", "pulses": trap(t0, ramp, plat, s)}], "fibre": 0, "tStop_ms": t0 + 2 * ramp + plat + 4, "dt_ms": 0.005}]
            e_ab, e_b = vj.run_js({**base, "profiles": prof, "jobs": jobs}, "id")
            # anode: negative amplitude in "pulses" means cathodic in the driver (V = amp * prof) -> anode is +s with prof>0
            print(f"  {name:26s} anode {s*1e3:5.1f} mA : A+B reaches the muscle (after A): {reach(e_ab, nm, tA)}   B alone fires: {len(e_b['t'])>0}"
                  f" (first at z = {zn[e_b['n'][int(np.argmin(e_b['t']))]]*1e3:.1f} mm)" if len(e_b['t']) else
                  f"  {name:26s} anode {s*1e3:5.1f} mA : A+B reaches the muscle (after A): {reach(e_ab, nm, tA)}   B alone fires: False", flush=True)
