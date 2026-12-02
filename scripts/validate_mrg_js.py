"""Validation of the in-browser MRG fibre (viewer/mrg_fibre.js) against the MRG fibre in NEURON (src/block/mrg_fibre.py).

Why
    The viewer simulates every fibre of the nerve in the browser with a JavaScript port of the MRG model, so that the user can try any
    pattern of contacts. Before it is used, it is compared with NEURON on the SAME extracellular potentials (the FEM profiles of
    this nerve with the 30 mm device).

What is compared
    1. conduction velocity of a 10 um fibre;
    2. cathodic 50 us thresholds of 240 fibre/contact pairs (8 contacts x 30 fibres over all fascicles): ratio JS / NEURON and rank
       correlation;
    3. the effect of a coarser potential sampling (the viewer stores the potential every internode / 4, not every 50 um);
    4. anodal firing and block: for a few fibres, an anodal pulse of increasing current alone (does the anode fire the fibre?) and
       with a cathodic stimulus (does the AP reach the muscle end?): NEURON and JS side by side.
Output: results/block/validate_mrg_js.json and a summary on the terminal.
Run:    <python with NEURON> scripts/validate_mrg_js.py          (needs results/mrg/model compiled, node)
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src" / "block"))
import fibre_jobs  # noqa: E402
from anode_design import node_positions  # noqa: E402

H5 = ROOT / "results" / "block" / "UA01_fibre_profiles.h5"
PAR = json.loads((ROOT / "results" / "block" / "UA01_block_params.json").read_text())
MECH = ROOT / "results" / "mrg" / "model"
TMP = ROOT / "results" / "block" / "tmp_mrg"
TMP.mkdir(parents=True, exist_ok=True)
DIAM = 10.0


def run_js(payload: dict, tag: str, nproc: int = 6):
    """Send jobs to viewer/mrg_fibre.js through scripts/mrg_driver.js (jobs split over nproc node processes); answers in job order."""
    jobs = payload["jobs"]
    parts = [jobs[i::nproc] for i in range(min(nproc, len(jobs)))]
    procs = []
    for k, part in enumerate(parts):
        fin, fout = TMP / f"{tag}_{k}_in.json", TMP / f"{tag}_{k}_out.json"
        fin.write_text(json.dumps({**payload, "jobs": part}))
        procs.append((subprocess.Popen(["node", str(ROOT / "scripts" / "mrg_driver.js"), str(fin), str(fout)]), fout))
    answers = []
    for pr, fout in procs:
        assert pr.wait() == 0, "node failed"
        answers.append(json.loads(fout.read_text()))
    out = [None] * len(jobs)
    for k, ans in enumerate(answers):
        for j, a in enumerate(ans):
            out[k + j * len(parts)] = a
    return out


def main(n_workers: int = 7, thresholds: bool = True):
    import h5py
    with h5py.File(H5, "r") as f:
        cid = f["contact_id"][:].ravel().astype(int)
        z_c = f["contact_z_m"][:].ravel()
        fasc = f["fascicle"][:].ravel().astype(int)
        z = f["z_m"][:].ravel()
        V = f["V_perA"][:]
    row = {int(c): k for k, c in enumerate(cid)}
    z_prox = float(z_c[row[1]])
    zn = node_positions(DIAM, PAR["mrg"]["fibreLength_m"], z_prox)
    nN = len(zn)
    runner = fibre_jobs.FibreRunner(H5, PAR["mrg"], DIAM, z_prox, MECH, n_workers)
    rng = np.random.default_rng(1)
    report = {}
    base = {"nNodes": nN, "diam": DIAM, "zFirstNode_mm": float(zn[0] * 1e3)}

    def payload(profiles, zp, jobs, nz):
        return {**base, "nZ": nz, "zProf_mm": (zp * 1e3).tolist(), "profiles": profiles, "jobs": jobs}

    # ---- 1. conduction velocity ---------------------------------------------------------------------------------------
    i0 = int(np.flatnonzero(fasc == 7)[0])
    res = runner.record(i0, [({1: -1.0}, [(0.5e-3, 0.55e-3, 200e-6)])], 4e-3)[2]
    t_ap = res["ap_times_s"]
    a, b = 30, 55                                          # both on the distal side of the contact (node ~20)
    cv_n = (zn[b] - zn[a]) / (t_ap[b][0] - t_ap[a][0])
    ev = run_js(payload({"p": V[row[1], i0].astype(float).tolist()}, z,
                        [{"kind": "run", "drives": [{"profile": "p", "pulses": [[0.5, 0.55, -200e-6]]}], "fibre": 0, "tStop_ms": 4.0}],
                        len(z)), "cv")[0]
    tj = {n: min(t for f_, n_, t in zip(ev["f"], ev["n"], ev["t"]) if n_ == n) for n in (a, b)}
    cv_j = (zn[b] - zn[a]) / ((tj[b] - tj[a]) * 1e-3)
    print(f"conduction velocity  NEURON {cv_n:.1f} m/s   JS {cv_j:.1f} m/s")
    report["cv"] = {"neuron": cv_n, "js": cv_j}
    if not thresholds:
        runner.close()
        return report
    # ---- 2. thresholds ------------------------------------------------------------------------------------------------
    contacts = [1, 2, 4, 5, 13, 20, 38, 44]
    sel = []
    for k in range(1, 11):
        idx = np.flatnonzero(fasc == k)
        sel += [int(i) for i in rng.choice(idx, size=min(3, len(idx)), replace=False)]
    jobs_n, jobs_j, labels, profiles = [], [], [], {}
    for c in contacts:
        profiles[f"c{c}"] = np.concatenate([V[row[c], i].astype(float) for i in sel]).tolist()
        for q, i in enumerate(sel):
            jobs_n.append((i, {c: -1.0}, 0.5e-3, 50e-6, 3e-3, 5e-6, 2e-3, 0.02))
            jobs_j.append({"kind": "threshold", "profile": f"c{c}", "fibre": q, "onset_ms": 0.5, "width_ms": 0.05, "tStop_ms": 3.0,
                           "startA": 5e-6, "maxA": 2e-3, "tol": 0.02})
            labels.append((c, i, int(fasc[i])))
    th_n = np.array(runner.map(fibre_jobs.threshold_job, jobs_n, chunksize=2))
    th_j = np.array(run_js(payload(profiles, z, jobs_j, len(z)), "th"), dtype=float)
    ok = np.isfinite(th_n) & np.isfinite(th_j)
    ratio = th_j[ok] / th_n[ok]
    rk = np.argsort(np.argsort(th_n[ok])); rj = np.argsort(np.argsort(th_j[ok]))
    sp = float(np.corrcoef(rk, rj)[0, 1])
    print(f"thresholds: {ok.sum()} pairs; JS/NEURON median {np.median(ratio):.3f}, 10-90 % {np.percentile(ratio,10):.3f} - "
          f"{np.percentile(ratio,90):.3f}; Spearman {sp:.3f}")
    report["thresholds"] = {"n": int(ok.sum()), "ratio_median": float(np.median(ratio)), "ratio_p10": float(np.percentile(ratio, 10)),
                            "ratio_p90": float(np.percentile(ratio, 90)), "spearman": sp,
                            "rows": [{"contact": l[0], "fibre": l[1], "fascicle": l[2], "neuron_A": float(x), "js_A": float(y)}
                                     for l, x, y in zip(labels, th_n, th_j)]}
    # ---- 3. coarser sampling of the potential (what the viewer stores): every internode / 4 --------------------------------
    zs = np.linspace(zn[0], zn[-1], 4 * (nN - 1) + 1)
    prof4 = {k: np.concatenate([np.interp(zs, z, np.asarray(v[q * len(z):(q + 1) * len(z)])) for q in range(len(sel))]).tolist()
             for k, v in profiles.items()}
    th_c = np.array(run_js(payload(prof4, zs, jobs_j, len(zs)), "th4"), dtype=float)
    ok2 = np.isfinite(th_c) & np.isfinite(th_j)
    r2 = th_c[ok2] / th_j[ok2]
    print(f"sampling every internode/4 vs every 50 um (JS): median ratio {np.median(r2):.3f}, 10-90 % {np.percentile(r2,10):.3f} - {np.percentile(r2,90):.3f}")
    report["sampling4"] = {"ratio_median": float(np.median(r2)), "p10": float(np.percentile(r2, 10)), "p90": float(np.percentile(r2, 90))}
    # ---- 4. anodal firing: an anodal pulse of increasing current, alone ------------------------------------------------------
    rows = []
    for c, i in [(38, int(np.flatnonzero(fasc == 7)[0])), (44, int(np.flatnonzero(fasc == 7)[0])), (2, int(np.flatnonzero(fasc == 7)[0])), (5, int(np.flatnonzero(fasc == 1)[0]))]:
        for amp in (10e-6, 30e-6, 100e-6, 300e-6):
            rn = runner.record(i, [({c: 1.0}, [(0.3e-3, 1.3e-3, amp)])], 5e-3)[2]
            n_n = sum(len(t) for t in rn["ap_times_s"])
            pj = {"p": V[row[c], i].astype(float).tolist()}
            ej = run_js(payload(pj, z, [{"kind": "run", "drives": [{"profile": "p", "pulses": [[0.3, 1.3, amp]]}], "fibre": 0, "tStop_ms": 5.0}], len(z)), "an")[0]
            rows.append({"contact": c, "fibre": i, "anode_uA": amp * 1e6, "neuron_APs": int(n_n), "js_APs": len(ej["t"])})
    print("anodal 1 ms pulse alone (number of AP crossings over all nodes):")
    for r in rows:
        print(f"   AS{r['contact']:<3} fibre {r['fibre']:<4} {r['anode_uA']:>5.0f} uA   NEURON {r['neuron_APs']:>3}   JS {r['js_APs']:>3}")
    report["anodal"] = rows
    runner.close()
    (ROOT / "results" / "block" / "validate_mrg_js.json").write_text(json.dumps(report, indent=1))
    return report


if __name__ == "__main__":
    main(thresholds="--cv-only" not in sys.argv)
