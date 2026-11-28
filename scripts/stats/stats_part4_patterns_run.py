"""Statistical study, part 4 (computation): multi-contact patterns that activate one chosen fascicle.

Why
    Every contact of the device can be driven freely (any current, either polarity); the only bound is the
    safe charge per phase on each contact. Part 3 used single contacts and found 9/10 fascicles selective,
    F9 never. Because the FEM is linear, the potential of any pattern is the weighted sum of the 48 solved
    single-contact potentials (superposition), so patterns can be designed without new FEM solves.

Design (per target fascicle T and focus station z0, a linear program, scipy HiGHS)
    Unknowns: the signed current w_c of every contact (w < 0 cathodic, w > 0 anodic, same 50 us pulse).
    Activating function at node n of fibre i (nodes of a 10 um MRG fibre aligned with z0):
        f_in(w) = sum_c w_c * D2[V_c]_in,   D2[V]_n = (V_{n-1} - 2 V_n + V_{n+1}) / L^2   (linear in w)
    maximise   sum_{i in T} min(f_i,n0 / theta_i^T, 1)  -  eps * sum_c |w_c| / I_max
    subject to f_jn <= m * theta_j^low   for every fibre j outside T and every node n    (no other fascicle)
               |w_c| <= I_max = Q_max / PW                                                 (safe charge)
    n0 = the node at z0; theta = activating-function value at which the fibre fires, first taken from the NEURON
    thresholds of part 3 (theta = threshold x AFmax of that fibre and contact, median over the 48 contacts, for
    every fibre). The minimum over the contacts was tried first and is far too conservative (it comes from
    distant contacts with a broad AF, while a nearby pattern makes a sharp AF that needs a higher value: the
    threshold ~ AF^-0.57 law of part 3): it predicted e.g. 0-37 % for F5, which one contact recruits fully.
    m = 0.8 safety margin, eps = 0.01 (prefers few contacts and small currents). The best z0 is kept.
Check (NEURON, the same MRG model and threshold search as part 3)
    The pattern is normalised to its strongest contact (weight -1 or +1) and the threshold of every fibre is
    searched on the amplitude A of that contact (charge on every contact <= A x PW). Search limit 800 uA
    (40 nC at 50 us), so the result can be read at both charge limits (8 nC and 40 nC).
Refinement (NEURON in the loop, up to 3 rounds)
    The activating function only approximates the threshold. After each check, theta of every fibre that
    fired is replaced by its measured value for this pattern (f at threshold; for the fibres that must stay
    silent the smaller of the old and the measured value), the program is solved again and the new pattern is
    checked. It stops early when NEURON confirms 100 % selective recruitment within 40 nC. Every round is kept;
    the analysis takes the best.

NEURON-driven search (phase "steer", for the targets the LP could not handle)
    The activating function cannot predict multipolar patterns (anodes create virtual cathodes and block APs
    on their way to the fibre ends: the per-fibre power law has a median error of 20-150 % on them, against
    3 % on single-contact-like patterns). So for the hard targets two-contact patterns are searched directly
    in NEURON: main cathode (the 2 best single contacts for T) + one partner at the same or the adjacent station, as a
    second cathode or an anode (ratio -0.5, +0.3, +0.7 of the main current). Each candidate: thresholds
    of the target fibres, then one run per competing fibre (fascicles within 2x of the best th10 at the main or partner contact) at the target order-statistic amplitudes (binary
    search for the largest selective fraction, amplitude <= 160 uA = 8 nC). The 3 best get the full check.
Exact check (phase "exact", after stats_part4_exact.m)
    The final patterns re-solved with all their contacts conducting at once (the production idle contacts
    are insulating, so superposition is approximate); NEURON is run again on those potentials.

Outputs (results/stats/part4/raw/, resumable): lp_designs.csv (every T x z0), pattern_T<k>_r<round>.csv
(weights), thr_T<k>_r<round>.csv (NEURON threshold of every fibre), exact_T<k>.csv (exact check).
         screen_T<k>_main<c>.csv and thr_T<k>_s<j>.csv / pattern_T<k>_s<j>.csv (NEURON search).
Run: python scripts/stats/stats_part4_patterns_run.py [design|steer|exact] [--targets 9 7 5] [--workers 7]
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, vstack, identity

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "block"))
import fibre_jobs  # noqa: E402
from stats_common import STATS_DIR, load_profiles  # noqa: E402

RAW = STATS_DIR / "part4" / "raw"
H5 = ROOT / "results" / "block" / "UA01_fibre_profiles.h5"
MECH = ROOT / "results" / "mrg" / "model"
MRG = json.loads((ROOT / "results" / "block" / "UA01_block_params.json").read_text())["mrg"]
PW_S = 50e-6
Q_DESIGN_C = 8e-9                       # design limit: Pt 20 uC/cm^2 on the 0.04 mm^2 pad (most conservative)
I_MAX_A = Q_DESIGN_C / PW_S             # 160 uA per contact
MAX_SEARCH_A = 40e-9 / PW_S             # 800 uA = 40 nC (Pt 100 uC/cm^2): the NEURON search limit
T_ON_S, T_AFTER_S, TOL = 0.5e-3, 2.0e-3, 0.02
MARGIN, EPS = 0.8, 0.01


def node_af_matrix(prof: dict, z_nodes: np.ndarray) -> np.ndarray:
    """D2 of every contact's potential at the interior nodes: (contacts, fibres, nodes-2) [V/m^2 per A]."""
    V = prof["V"]
    Vn = np.empty(V.shape[:2] + (len(z_nodes),))
    for c in range(V.shape[0]):
        for i in range(V.shape[1]):
            Vn[c, i] = np.interp(z_nodes, prof["z_m"], V[c, i])
    L = np.diff(z_nodes).mean()
    return (Vn[:, :, :-2] - 2 * Vn[:, :, 1:-1] + Vn[:, :, 2:]) / L ** 2


def thetas_from_part3(n_fibres: int) -> tuple[np.ndarray, np.ndarray]:
    """theta^low (min over contacts) and theta^med (median) of AF x threshold per fibre [V/m^2]."""
    vals = []
    for f in sorted((STATS_DIR / "part3" / "raw").glob("main_AS*.csv")):
        d = pd.read_csv(f).sort_values("fibre")
        vals.append((d.threshold_uA * d.AFmax_nodes_Vpm2_per_uA).to_numpy())
    P = np.array(vals)                                    # contacts x fibres
    assert P.shape[1] == n_fibres
    return np.nanmin(P, axis=0), np.nanmedian(P, axis=0)


def solve_lp(A: np.ndarray, fas: np.ndarray, T: int, n0: int, th_low: np.ndarray, th_tgt: np.ndarray):
    """The pattern LP for target T with the focus node n0. Returns (weights [A], objective, LP status)."""
    nC = A.shape[0]
    tgt = np.where(fas == T)[0]
    oth = np.where(fas != T)[0]
    nT = len(tgt)
    # variables: w+ (nC), w- (nC), u (nT); w = w+ - w-
    At = A[:, tgt, n0].T                                  # nT x nC: f at the focus node per unit current
    rows_t = hstack([csr_matrix(-At), csr_matrix(At), csr_matrix(np.diag(th_tgt[tgt]))])
    Ao = A[:, oth, :].transpose(1, 2, 0).reshape(-1, nC)  # (others x nodes) x nC
    rows_o = hstack([csr_matrix(Ao), csr_matrix(-Ao), csr_matrix((Ao.shape[0], nT))])
    b = np.concatenate([np.zeros(nT), MARGIN * np.repeat(th_low[oth], A.shape[2])])
    cost = np.concatenate([np.full(2 * nC, EPS / I_MAX_A), -np.ones(nT)])
    bounds = [(0, I_MAX_A)] * (2 * nC) + [(None, 1.0)] * nT
    r = linprog(cost, A_ub=vstack([rows_t, rows_o]).tocsr(), b_ub=b, bounds=bounds, method="highs")
    if r.status != 0:
        return np.zeros(nC), np.nan, r.status
    w = r.x[:nC] - r.x[nC:2 * nC]
    w[np.abs(w) < 1e-3 * I_MAX_A] = 0.0                   # numerical dust
    return w, -r.fun, r.status


def predicted_fraction(A, fas, T, n0, w, th_tgt) -> float:
    """Fraction of the target fibres whose AF at the focus node reaches theta^T (surrogate)."""
    tgt = fas == T
    f = np.tensordot(w, A[:, tgt, n0], axes=(0, 0))
    return float(np.mean(f >= th_tgt[tgt]))


def check_pattern(runner, prof, A, w, label) -> pd.DataFrame:
    """NEURON threshold of every fibre for the pattern w (normalised to its strongest contact)."""
    wn = w / np.max(np.abs(w))
    pattern = {int(c): float(x) for c, x in zip(prof["contact"], wn) if x != 0}
    f = np.tensordot(wn, A, axes=(0, 0))                  # fibres x nodes, per A on the strongest contact
    fmax = f.max(axis=1)
    _, th_med = THETA
    guess = np.where(fmax > 0, 0.7 * th_med / np.maximum(fmax, 1e-9), 1e-4)
    guess = np.clip(guess, 2e-6, MAX_SEARCH_A / 2)
    t_stop = T_ON_S + PW_S + T_AFTER_S
    jobs = [(i, pattern, T_ON_S, PW_S, t_stop, float(g), MAX_SEARCH_A, TOL) for i, g in enumerate(guess)]
    th = runner.map(fibre_jobs.threshold_job, jobs, chunksize=2)
    return pd.DataFrame({"run": label, "fibre": np.arange(len(fmax)), "fascicle": prof["fascicle"],
                         "threshold_uA": np.asarray(th) * 1e6, "AFmax_nodes_Vpm2_per_uA": fmax * 1e-6})


THETA = (None, None)
N_ROUNDS = 3


def selective(d: pd.DataFrame, T: int, limit_uA: float = MAX_SEARCH_A * 1e6) -> float:
    """Largest fraction of fascicle T recruited (NEURON) while every other fascicle stays below 10 %, A <= limit."""
    th = d.threshold_uA.to_numpy()
    fas = d.fascicle.to_numpy()
    others = []
    for k in np.unique(fas):
        if k == T:
            continue
        t = np.sort(np.where(np.isfinite(th[fas == k]), th[fas == k], np.inf))
        others.append(t[int(np.ceil(0.1 * len(t))) - 1])   # current at which 10 % of fascicle k fire
    a_sel = min(min(others) * (1 - 1e-9), limit_uA)
    tt = th[fas == T]
    return float(np.mean(np.isfinite(tt) & (tt <= a_sel)))


def run_exact(workers: int) -> None:
    """NEURON thresholds on the EXACT multi-contact solutions (stats_part4_exact.m -> pattern_profiles_exact.h5).

    Each profile is the potential of one whole pattern per 1 A on its strongest contact (signs included), so
    it is driven as one "contact" {100 + T: +1}; same search settings as the superposed check.
    """
    h5x = STATS_DIR / "part4" / "pattern_profiles_exact.h5"
    px = load_profiles(h5x)
    groups = {}
    for k, cid in enumerate(px["contact"]):
        groups.setdefault(round(float(px["contact_z_m"][k]), 6), []).append((k, int(cid)))
    for z0, items in sorted(groups.items()):
        todo = [(k, c) for k, c in items if not (RAW / f"exact_T{c - 100}.csv").exists()]
        if not todo:
            continue
        runner = fibre_jobs.FibreRunner(h5x, MRG, 10.0, z0, MECH, workers)
        try:
            zn = np.asarray(runner.fibre.z_node_m)
            for k, cid in todo:
                t0 = time.time()
                V = px["V"][k]                                     # fibres x z, per 1 A on the strongest contact
                Vn = np.array([np.interp(zn, px["z_m"], v) for v in V])
                L = np.diff(zn).mean()
                fmax = ((Vn[:, :-2] - 2 * Vn[:, 1:-1] + Vn[:, 2:]) / L ** 2).max(axis=1)
                guess = np.clip(np.where(fmax > 0, 0.7 * THETA[1] / np.maximum(fmax, 1e-9), 1e-4), 2e-6, MAX_SEARCH_A / 2)
                t_stop = T_ON_S + PW_S + T_AFTER_S
                jobs = [(i, {cid: 1.0}, T_ON_S, PW_S, t_stop, float(g), MAX_SEARCH_A, TOL) for i, g in enumerate(guess)]
                th = runner.map(fibre_jobs.threshold_job, jobs, chunksize=2)
                d = pd.DataFrame({"run": f"exact_T{cid - 100}", "fibre": np.arange(len(fmax)), "fascicle": px["fascicle"],
                                  "threshold_uA": np.asarray(th) * 1e6, "AFmax_nodes_Vpm2_per_uA": fmax * 1e-6})
                d.to_csv(RAW / f"exact_T{cid - 100}.csv", index=False)
                print(f"exact F{cid - 100}: selective recruitment {selective(d, cid - 100):.2f} [{time.time() - t0:.0f} s]",
                      flush=True)
        finally:
            runner.close()


ALPHAS = [-0.5, 0.3, 0.7]          # partner current / main-cathode current (< 0 cathode, > 0 anode)


def fires_at(runner, pattern: dict, fibres: np.ndarray, amp_A: float) -> np.ndarray:
    """One NEURON run per fibre at amplitude amp_A: True where an AP reaches either detection node."""
    t_stop = T_ON_S + PW_S + T_AFTER_S
    jobs = [(int(i), [(pattern, [(T_ON_S, T_ON_S + PW_S, amp_A)])], t_stop) for i in fibres]
    return np.array([sum(r) > 0 for r in runner.run(jobs)])


def screen_pattern(runner, pattern, T, fas, screen_fibres, th10_guess_A) -> dict:
    """Selective recruitment of T (NEURON) on a screening set of competing fibres, amplitude <= 8 nC limit.

    1. thresholds of every fibre of T (bisection); 2. binary search over the target order statistics: the
    largest k such that at the k-th target threshold every screened fascicle has < 10 % of its fibres firing.
    """
    tgt = np.where(fas == T)[0]
    t_stop = T_ON_S + PW_S + T_AFTER_S
    jobs = [(int(i), pattern, T_ON_S, PW_S, t_stop, float(th10_guess_A), I_MAX_A, TOL) for i in tgt]
    th = np.sort(np.where(np.isfinite(x := np.asarray(runner.map(fibre_jobs.threshold_job, jobs, chunksize=1))), x, np.inf))
    ok_k = 0
    lo, hi = 1, int(np.sum(np.isfinite(th)))
    frac_at = {}
    while lo <= hi:                                       # largest k with a selective amplitude th[k-1]
        k = (lo + hi) // 2
        f = fires_at(runner, pattern, screen_fibres, th[k - 1] * (1 + 1e-6))
        worst = max(np.mean(f[fas[screen_fibres] == F]) for F in np.unique(fas[screen_fibres]))
        frac_at[k] = worst
        if worst < 0.1:
            ok_k, lo = k, k + 1
        else:
            hi = k - 1
    return {"selective": ok_k / len(tgt), "worst_other_at_best": frac_at.get(ok_k, np.nan),
            "I_best_uA": th[ok_k - 1] * 1e6 if ok_k else np.nan}


def run_steer(targets: list, workers: int) -> None:
    """NEURON-driven search of two-contact patterns (main cathode + partner) for the given targets."""
    prof = load_profiles(H5)
    fas = prof["fascicle"]
    cz = dict(zip(prof["contact"].tolist(), prof["contact_z_m"].tolist()))
    th10 = pd.read_excel(STATS_DIR / "part3" / "part3_activation.xlsx", sheet_name="th10_uA", index_col=0)
    for T in targets:
        col = f"F{T}"
        ratio = th10[col] / th10.drop(columns=[col]).min(axis=1)
        mains, seen = [], set()
        for c in ratio.sort_values().index:               # best single contacts, one per mirror pair
            key = (round(abs(cz[c]), 6), round(th10.loc[c, col], 0))
            if key in seen:
                continue
            seen.add(key)
            mains.append(int(c))
            if len(mains) == 2:
                break
        rows = []
        for m in mains:
            fscreen_out = RAW / f"screen_T{T}_main{m}.csv"
            if fscreen_out.exists():
                rows.append(pd.read_csv(fscreen_out))
                continue
            partners = [int(c) for c in prof["contact"] if c != m and abs(cz[c] - cz[m]) <= 2.1e-3]
            def competitors(c: int) -> set:
                """Fascicles whose th10 at contact c is within 2x of the lowest one (screened for c)."""
                r = th10.loc[c].drop(col)
                return set(int(k[1:]) for k in r.index[r <= 2 * min(r.min(), th10.loc[c, col])])

            runner = fibre_jobs.FibreRunner(H5, MRG, 10.0, cz[m], MECH, workers)
            out = []
            try:
                g = th10.loc[m, col] * 1e-6 * 0.5
                for p in partners:
                    # screening set of this candidate: the competitors of the main cathode and of the partner
                    comp = competitors(m) | competitors(p)
                    screen = np.where(np.isin(fas, sorted(comp)))[0]
                    for al in ALPHAS:
                        t0 = time.time()
                        pattern = {m: -1.0, p: float(al)}
                        s = screen_pattern(runner, pattern, T, fas, screen, g)
                        out.append({"target": T, "main": m, "partner": p, "alpha": al, "z0_mm": cz[m] * 1e3,
                                    "screened_fascicles": " ".join(map(str, sorted(comp))), **s})
                        print(f"F{T} main AS{m} + AS{p} x {al:+.1f}: selective {s['selective']:.2f} "
                              f"[{time.time() - t0:.0f} s]", flush=True)
            finally:
                runner.close()
            df = pd.DataFrame(out)
            df.to_csv(fscreen_out, index=False)
            rows.append(df)
        allc = pd.concat(rows, ignore_index=True)
        top = allc.sort_values(["selective", "worst_other_at_best"], ascending=[False, True]).head(3)
        # full check of the 3 best candidates on all 402 fibres (same output format as the LP rounds)
        for k, (_, r) in enumerate(top.iterrows()):
            fthr = RAW / f"thr_T{T}_s{k}.csv"
            if fthr.exists():
                continue
            w = np.zeros(len(prof["contact"]))
            ci = list(prof["contact"])
            w[ci.index(int(r.main))] = -I_MAX_A
            w[ci.index(int(r.partner))] = r.alpha * I_MAX_A
            pd.DataFrame({"contact": prof["contact"], "w_uA": w * 1e6, "z0_mm": r.z0_mm}) \
              .to_csv(RAW / f"pattern_T{T}_s{k}.csv", index=False)
            runner = fibre_jobs.FibreRunner(H5, MRG, 10.0, r.z0_mm * 1e-3, MECH, workers)
            try:
                zn = np.asarray(runner.fibre.z_node_m)
                d = check_pattern(runner, prof, node_af_matrix(prof, zn), w, f"T{T}_s{k}")
            finally:
                runner.close()
            d.to_csv(fthr, index=False)
            print(f"full check F{T} candidate {k} (AS{int(r.main)} + AS{int(r.partner)} x {r.alpha:+.1f}): "
                  f"selective {selective(d, T, I_MAX_A * 1e6):.2f} within 8 nC", flush=True)


def main() -> None:
    global THETA
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("phase", nargs="?", default="design", choices=["design", "steer", "exact"])
    ap.add_argument("--targets", type=int, nargs="*", default=[9])
    ap.add_argument("--workers", type=int, default=7)
    a = ap.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    prof = load_profiles(H5)
    if a.phase in ("exact", "steer"):
        THETA = thetas_from_part3(len(prof["fascicle"]))
        if a.phase == "exact":
            run_exact(a.workers)
        else:
            run_steer(a.targets, a.workers)
        return
    fas = prof["fascicle"]
    th_low, th_med = thetas_from_part3(len(fas))
    THETA = (th_low, th_med)
    stations = sorted(set(np.round(prof["contact_z_m"], 6)))
    fascicles = sorted(set(fas.tolist()))

    # --- 1. node geometry and AF matrices per focus station (one fibre object per alignment) ----------------
    Amat, n0of = {}, {}
    for z0 in stations:
        r = fibre_jobs.FibreRunner(H5, MRG, 10.0, z0, MECH, 1)
        zn = np.asarray(r.fibre.z_node_m)
        r.close()
        Amat[z0] = node_af_matrix(prof, zn)
        n0of[z0] = int(np.argmin(np.abs(zn - z0))) - 1     # interior-node index of the node at z0
    print(f"AF matrices ready for {len(stations)} focus stations", flush=True)

    # --- 2. LP designs for every target x focus station -------------------------------------------------------
    lp_file = RAW / "lp_designs.csv"
    if lp_file.exists():
        LP = pd.read_csv(lp_file)
    else:
        rows = []
        for T in fascicles:
            for z0 in stations:
                t0 = time.time()
                w, obj, st = solve_lp(Amat[z0], fas, T, n0of[z0], th_med, th_med)
                pf = predicted_fraction(Amat[z0], fas, T, n0of[z0], w, th_med) if st == 0 else np.nan
                rows.append({"target": T, "z0_mm": z0 * 1e3, "status": st, "objective": obj, "predicted_fraction": pf,
                             "n_contacts": int(np.sum(w != 0)),
                             **{f"w_AS{c:02d}_uA": x * 1e6 for c, x in zip(prof["contact"], w)}})
                print(f"LP F{T} z0 {z0 * 1e3:+.1f} mm: status {st}, predicted {pf:.2f}, {int(np.sum(w != 0))} contacts "
                      f"[{time.time() - t0:.1f} s]", flush=True)
        LP = pd.DataFrame(rows)
        LP.to_csv(lp_file, index=False)
    wcols = [f"w_AS{c:02d}_uA" for c in prof["contact"]]
    best = LP[LP.status == 0].sort_values(["target", "objective"], ascending=[True, False]).groupby("target").head(1)

    # --- 3. NEURON check, then one refinement round -------------------------------------------------------------
    by_z = {}
    for _, r in best.iterrows():
        by_z.setdefault(round(r.z0_mm * 1e-3, 6), []).append(r)
    t_all = time.time()
    for z0, rows in sorted(by_z.items()):
        runner = fibre_jobs.FibreRunner(H5, MRG, 10.0, z0, MECH, a.workers)
        try:
            for r in rows:
                T = int(r.target)
                w = r[wcols].to_numpy(float) * 1e-6
                tl, tm = th_med.copy(), th_med.copy()
                for rnd in range(N_ROUNDS):
                    fthr = RAW / f"thr_T{T}_r{rnd}.csv"
                    if not fthr.exists():
                        t0 = time.time()
                        pd.DataFrame({"contact": prof["contact"], "w_uA": w * 1e6, "z0_mm": z0 * 1e3}) \
                          .to_csv(RAW / f"pattern_T{T}_r{rnd}.csv", index=False)
                        d = check_pattern(runner, prof, Amat[z0], w, f"T{T}_r{rnd}")
                        d.to_csv(fthr, index=False)
                        print(f"check F{T} round {rnd}: selective recruitment {selective(d, T):.2f} "
                              f"[{time.time() - t0:.0f} s, total {(time.time() - t_all) / 60:.0f} min]", flush=True)
                    d = pd.read_csv(fthr)
                    if rnd == N_ROUNDS - 1 or selective(d, T) >= 0.999:
                        break
                    # refinement: measured theta of every fibre that fired (AF at threshold for THIS pattern)
                    meas = d.threshold_uA.to_numpy() * d.AFmax_nodes_Vpm2_per_uA.to_numpy()   # V/m^2
                    ok = np.isfinite(meas)
                    tl[ok & (fas != T)] = np.minimum(tl, meas)[ok & (fas != T)]
                    tm[ok & (fas == T)] = meas[ok & (fas == T)]
                    w, obj, st = solve_lp(Amat[z0], fas, T, n0of[z0], tl, tm)
                    if st != 0 or not np.any(w):
                        print(f"F{T}: refinement LP status {st}, stopping at round {rnd}", flush=True)
                        break
        finally:
            runner.close()


if __name__ == "__main__":
    main()
