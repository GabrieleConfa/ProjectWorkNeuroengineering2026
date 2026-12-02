"""Export the FEM potential at the nodes of Ranvier of every fibre, for the in-browser fibre simulation of the viewer.

What it does
    Reads results/block/<id>_fibre_profiles.h5 (scripts/export_block_profiles.m: FEM potential of each of the 48 contacts for
    1 A along ~400 straight fibres inside the fascicles) and samples it at the nodes of Ranvier of a 10 um MRG fibre (internode
    1.15 mm, a node exactly at the proximal station, as in the NEURON study of docs/block.md) and at 3 points between nodes
    (4 samples per internode: the MRG model interpolates linearly between samples; scripts/validate_mrg_js.py measures the
    effect of this sampling on the thresholds). The result is written as results/viewer/<id>/fibres.js (int16, one scale per
    contact, gzip + base64) and read by viewer/index.html,
    which sums the contacts with the user's currents and simulates every fibre with viewer/mrg_fibre.js (MRG model).

Run (after export_block_profiles):  python scripts/export_viewer_fibres.py [UA01]
"""
from __future__ import annotations

import base64
import gzip
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src" / "block"))
from anode_design import node_positions  # noqa: E402

DIAM_UM = 10.0
PER_INTERNODE = 4                      # profile samples per internode


def main(pid: str = "UA01") -> Path:
    import h5py
    h5 = ROOT / "results" / "block" / f"{pid}_fibre_profiles.h5"
    par = json.loads((ROOT / "results" / "block" / f"{pid}_block_params.json").read_text())
    with h5py.File(h5, "r") as f:
        cid = f["contact_id"][:].ravel().astype(int)
        z_c = f["contact_z_m"][:].ravel()
        z = f["z_m"][:].ravel()
        x, y = f["x_m"][:].ravel(), f["y_m"][:].ravel()
        fasc = f["fascicle"][:].ravel().astype(int)
        V = f["V_perA"][:]                                   # (contacts, fibres, z) float32
    z_prox = float(z_c[list(cid).index(1)])
    zn = node_positions(DIAM_UM, par["mrg"]["fibreLength_m"], z_prox)
    nC, nF, nN = V.shape[0], V.shape[1], len(zn)
    zs = np.linspace(zn[0], zn[-1], PER_INTERNODE * (nN - 1) + 1)        # profile samples: nodes and points in between
    Vn = np.empty((nC, nF, len(zs)), dtype=np.float32)
    for c in range(nC):
        for i in range(nF):
            Vn[c, i] = np.interp(zs, z, V[c, i])
    scale = np.abs(Vn).reshape(nC, -1).max(axis=1) / 32767.0   # V per A per integer step
    q = np.round(Vn / scale[:, None, None]).astype(np.int16)
    raw = gzip.compress(q.tobytes(), compresslevel=9)
    data = {"id": pid, "diam_um": DIAM_UM, "nFibres": nF, "nNodes": nN, "contacts": [int(c) for c in cid],
            "contact_z_mm": [round(float(v) * 1e3, 3) for v in z_c], "scale": [float(s) for s in scale],
            "x_mm": [round(float(v) * 1e3, 4) for v in x], "y_mm": [round(float(v) * 1e3, 4) for v in y],
            "fascicle": [int(k) for k in fasc], "z_nodes_mm": [round(float(v) * 1e3, 4) for v in zn],
            "nZ": len(zs), "zProf_mm": [round(float(v) * 1e3, 5) for v in zs], "zFirstNode_mm": round(float(zn[0]) * 1e3, 5),
            "z_proximal_station_mm": round(z_prox * 1e3, 3), "gz": True,
            "data": base64.b64encode(raw).decode("ascii")}
    out = ROOT / "results" / "viewer" / pid / "fibres.js"
    out.write_text("NV.setFibres(" + json.dumps(data, separators=(",", ":")) + ");\n", encoding="utf-8")
    print(f"{out}  {out.stat().st_size/1e6:.1f} MB  ({nF} fibres, {nN} nodes, {len(zs)} samples, {nC} contacts)")
    return out


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "UA01")
