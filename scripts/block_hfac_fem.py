"""High-frequency (kHz) block on the FEM potentials of the 30 mm device (MRG fibre of viewer/mrg_fibre.js).

Stimulus A = cathode on contact 2 (-I_A, 0.1 ms) at t = 16 ms; block = sinusoid of f kHz on the given contact(s) (ramp 2 ms, on from 0.2 to 22 ms).
Per fibre sampled (6 per fascicle): (i) A alone reaches the muscle end?  (ii) A + HF reaches it?  (iii) HF alone: onset spikes
(first 6 ms) and spikes after that.   Run: python scripts/block_hfac_fem.py <contact[,contact...]> [f_kHz] [I_A_uA]
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np, h5py
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "block")); sys.path.insert(0, str(Path(__file__).resolve().parent))
import validate_mrg_js as vj
import anode_design as ad

# contact list: "+29,-35" = contact 29 with + sign and 35 with - sign; "ring4.3-ring6.3" = all contacts of the station at z=4.3 vs 6.3 mm
spec = sys.argv[1]
f_khz = float(sys.argv[2]) if len(sys.argv) > 2 else 20.0
I_A = float(sys.argv[3]) * 1e-6 if len(sys.argv) > 3 else 70e-6
AMPS = [float(x) * 1e-3 for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else [0.05e-3, 0.1e-3, 0.2e-3, 0.5e-3, 1e-3]
with h5py.File(vj.H5, "r") as f:
    cid = f["contact_id"][:].ravel().astype(int); z_c = f["contact_z_m"][:].ravel(); fasc = f["fascicle"][:].ravel().astype(int)
    z = f["z_m"][:].ravel(); V = f["V_perA"][:]
row = {int(c): k for k, c in enumerate(cid)}
zn = ad.node_positions(vj.DIAM, vj.PAR["mrg"]["fibreLength_m"], float(z_c[row[1]]))
base = {"nNodes": len(zn), "diam": vj.DIAM, "zFirstNode_mm": float(zn[0] * 1e3), "nZ": len(z), "zProf_mm": (z * 1e3).tolist()}
rng = np.random.default_rng(3)
fib = np.concatenate([rng.choice(np.flatnonzero(fasc == k), size=min(6, (fasc == k).sum()), replace=False) for k in range(1, 11)])
nm = int(np.argmin(np.abs(zn - 0.029)))
nb = int(np.argmin(np.abs(zn + 0.029)))      # far nodes: the field of the HF contacts is negligible there, so spikes there are real APs
def parse(spec):
    w = {}
    if spec.startswith("ring"):
        za, zb = (float(x) for x in spec[4:].split("-ring"))
        for c, zc_ in zip(cid, z_c * 1e3):
            if abs(zc_ - za) < 0.1: w[int(c)] = 1.0
            if abs(zc_ - zb) < 0.1: w[int(c)] = -1.0
        na = sum(v > 0 for v in w.values()); nb = sum(v < 0 for v in w.values())
        return {c: (1.0 / na if v > 0 else -1.0 / nb) for c, v in w.items()}
    items = spec.split(",")
    for it in items:
        sg = -1.0 if it.startswith("-") else 1.0
        w[int(it.lstrip("+-"))] = sg
    pos = sum(v > 0 for v in w.values()); neg = sum(v < 0 for v in w.values())
    return {c: (v / pos if v > 0 else v / neg) for c, v in w.items()}
W = parse(spec); contacts = list(W)
prof = {"a": np.concatenate([V[row[2], i].astype(float) for i in fib]).tolist(),
        "b": np.concatenate([sum(wc * V[row[c], i].astype(float) for c, wc in W.items()) for i in fib]).tolist()}
nz = len(z)
def run(jobs): return vj.run_js({**base, "profiles": prof, "jobs": jobs}, "hff")
pulse = [[16.0, 16.1, -I_A]]
ref = run([{"kind": "run", "drives": [{"profile": "a", "pulses": pulse}], "fibre": q, "tStop_ms": 24, "dt_ms": 0.002, "vThr_mV": 20} for q in range(len(fib))])
fires = np.array([any(k == nm for k in e["n"]) for e in ref])
print(f"pattern {spec} ({len(contacts)} contacts), {f_khz:g} kHz; A = AS2 -{I_A*1e6:.0f} uA reaches the muscle in {fires.sum()} of {len(fib)} sampled fibres")
for s in AMPS:
    sine = {"profile": "b", "sine": {"t_on": 0.2, "t_off": 22.0, "amp": s, "f_kHz": f_khz, "ramp_ms": 2.0}}
    jobs = [{"kind": "run", "drives": [{"profile": "a", "pulses": pulse}, sine], "fibre": q, "tStop_ms": 24, "dt_ms": 0.002, "vThr_mV": 20} for q in range(len(fib))]
    jobs += [{"kind": "run", "drives": [sine], "fibre": q, "tStop_ms": 24, "dt_ms": 0.002, "vThr_mV": 20} for q in range(len(fib))]
    out = run(jobs); ab, b = out[:len(fib)], out[len(fib):]
    reach = np.array([any(k == nm and t > 16.0 for k, t in zip(e["n"], e["t"])) for e in ab])
    onset = np.array([sum(t < 12.0 for k, t in zip(e["n"], e["t"]) if k in (nm, nb)) for e in b]); late = np.array([sum(t >= 12.0 for k, t in zip(e["n"], e["t"]) if k in (nm, nb)) for e in b])
    blocked = (fires & ~reach).sum()
    print(f"  {s*1e3:5.2f} mA : blocked {blocked:2d}/{fires.sum()} of the fibres fired by A; still reach {(fires & reach).sum()}; "
          f"onset volley reaches the far ends in {int((onset > 0).sum())} fibres, spikes there after 12 ms in {int((late > 0).sum())}", flush=True)
