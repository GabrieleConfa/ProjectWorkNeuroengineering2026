"""High-frequency (kHz) conduction block with the MRG fibre, idealised point source: does the volley of the cathode at z=-20 mm
reach z=+25 mm while a sinusoid of frequency f and amplitude I is applied at z=0 (ramped 2 ms)? Does the sinusoid alone fire the fibre (onset)?"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "block")); sys.path.insert(0, str(Path(__file__).resolve().parent))
import validate_mrg_js as vj
import anode_design as ad
SIG = 0.3
pot = lambda z, zs, r: 1.0 / (4 * np.pi * SIG * np.sqrt((z - zs) ** 2 + r ** 2))
zn = ad.node_positions(10.0, 0.068, -10.3e-3); z = np.linspace(-34.5, 34.5, 1381)
base = {"nNodes": len(zn), "diam": 10.0, "zFirstNode_mm": float(zn[0] * 1e3), "nZ": len(z), "zProf_mm": z.tolist()}
nm = int(np.argmin(np.abs(zn - 0.025)))
r = float(sys.argv[1]) if len(sys.argv) > 1 else 0.4
prof = {"a": pot(z * 1e-3, -20e-3, r * 1e-3).tolist(), "b": pot(z * 1e-3, 0.0, r * 1e-3).tolist()}
IA = 1.5e-4 if r < 0.6 else 2.5e-4
AMPS = [float(x) * 1e-3 for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [0.5e-3, 1e-3, 2e-3, 4e-3, 8e-3]
FREQ = [float(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else [10, 20, 30]
for f in FREQ:
    for s in AMPS:
        sine = {"profile": "b", "sine": {"t_on": 0.2, "t_off": 14.0, "amp": s, "f_kHz": f, "ramp_ms": 2.0}}
        jobs = [{"kind": "run", "drives": [{"profile": "a", "pulses": [[8.0, 8.1, -IA]]}, sine], "fibre": 0, "tStop_ms": 16, "dt_ms": 0.002, "vThr_mV": 20},
                {"kind": "run", "drives": [sine], "fibre": 0, "tStop_ms": 16, "dt_ms": 0.002, "vThr_mV": 20}]
        e_ab, e_b = vj.run_js({**base, "profiles": prof, "jobs": jobs}, "hf", nproc=2)
        reach = any(k == nm and t > 8.0 for k, t in zip(e_ab["n"], e_ab["t"]))
        early = sum(t < 6.0 for t in e_b["t"]); late = sum(t >= 6.0 for t in e_b["t"])
        print(f"r={r} f={f:g} kHz  amp {s*1e3:5.3f} mA : volley reaches muscle {reach!s:5}  sine alone: {early} APs in the first 6 ms (onset), {late} afterwards", flush=True)
