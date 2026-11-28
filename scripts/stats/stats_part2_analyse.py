"""Statistical study, part 2 (analysis): toy experiments on generated patients and on the pierce probability.

Inputs
    results/stats/part2/mc/*.csv   insertion Monte Carlo (stats_part2_insertion_mc.m): 10 generated patients x
                                   5 pierce settings x 3 random insertion streams, 8 stations each
    results/stats/part2/fem/*      full FEM of 3 other patients and 2 other pierce settings (stats_part2_fem.m)
    results/stats/part1/           the reference patient UA01 (seed 1, default pierce setting)
What it computes
    A. Patients: fascicle areas and positions of every generated patient (the generator fixes the literature
       totals: 10 fascicles, 5.01 mm^2 in total, the largest 1.49 mm^2; sizes of the others and positions are
       random).
    B. Pierce probability (r50 of P = 1/(1 + (r50/r)^6) cos^2(gamma)): per setting, over patients and streams,
       the number of insertion attempts needed per station, fascicles pierced per lead, shank pads that end
       inside a fascicle (of 32), fascicles that get at least one pad inside, and the distance from every
       fascicle to the nearest pad (a measure of how well the device reaches it).
    C. FEM: access resistance of the shank contacts, and selectivity / coverage from the activating function
       (AF10 per fascicle, as in part 1), for every configuration next to UA01.
    Statistics: medians and interquartile ranges over patients x streams; Kruskal-Wallis test across settings
    (rank-based, no normality assumed) and Spearman correlation with r50.
Outputs (results/stats/part2/): part2_toy_experiments.xlsx and figures fig1_* ... fig9_*.png
Run: python scripts/stats/stats_part2_analyse.py
"""
from __future__ import annotations

import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse
from scipy.io import loadmat
from scipy.stats import chi2_contingency, kruskal, spearmanr

from stats_common import FASCICLE_CMAP, OKABE_ITO, STATS_DIR, save, set_style, write_workbook

OUT = STATS_DIR / "part2"
MC = OUT / "mc"
FEM = OUT / "fem"
SETTINGS = ["never", "low", "default", "high", "always"]
R50_MM = {"never": 1000.0, "low": 0.60, "default": 0.38, "high": 0.25, "always": 1e-6}
SET_LABEL = {"never": "never\n(r50 = ∞)", "low": "low\n(0.60 mm)", "default": "default\n(0.38 mm)",
             "high": "high\n(0.25 mm)", "always": "always\n(r50 = 0)"}
NERVE_AXES_MM = (2.17332, 1.34746)            # generator: same area and roundness for every patient
REACH_MM = 0.1                                 # "reached": a pad within 0.1 mm of the fascicle


def af10_table(afmax: np.ndarray, fascicle: np.ndarray, contact: np.ndarray) -> pd.DataFrame:
    """AF10 (90th percentile of the fibre maxima) per contact x fascicle."""
    F = np.unique(fascicle)
    return pd.DataFrame({f"F{k}": np.quantile(afmax[fascicle == k, :], 0.9, axis=0) for k in F},
                        index=pd.Index(contact, name="contact"))


def selectivity(A: pd.DataFrame) -> pd.DataFrame:
    """Target, selectivity index and second fascicle from an AF10 table."""
    v = A.to_numpy()
    o = np.argsort(-v, axis=1)
    return pd.DataFrame({"target": [int(A.columns[i][1:]) for i in o[:, 0]],
                         "SI": v[np.arange(len(v)), o[:, 0]] / v[np.arange(len(v)), o[:, 1]]}, index=A.index)


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8")       # the Windows console is cp1252 (≥, µ)
    set_style()
    cmap = plt.get_cmap(FASCICLE_CMAP)
    pat = pd.concat([pd.read_csv(f) for f in sorted(MC.glob("patients_*.csv"))], ignore_index=True)
    st = pd.concat([pd.read_csv(f) for f in sorted(MC.glob("stations_*.csv"))], ignore_index=True)
    reach = pd.concat([pd.read_csv(f) for f in sorted(MC.glob("reach_*.csv"))], ignore_index=True)
    failed = pd.concat([pd.read_csv(f) for f in sorted(MC.glob("failed_*.csv"))], ignore_index=True) \
        if list(MC.glob("failed_*.csv")) else pd.DataFrame(columns=["patient_seed", "setting", "rep", "reason"])
    # a scenario can appear in more than one tag (seeds 2 and 3 failed in tag "a" because of a patient-generator bug,
    # fixed in randomFascicleShapes.m, and were re-run as tag "b"): a success replaces the old failure
    pat = pat.drop_duplicates(["patient_seed", "fascicle"], keep="last")
    key = ["patient_seed", "setting", "rep"]
    # the same scenario can also be in two files of one tag (a patient's settings re-run in parallel processes,
    # files <tag>_s<seed>_<setting>): the draws are deterministic, so the copies are identical -> keep one
    st = st.drop_duplicates(key + ["station"], keep="last").reset_index(drop=True)
    reach = reach.drop_duplicates(key + ["fascicle"], keep="last").reset_index(drop=True)
    done = set(map(tuple, st[key].drop_duplicates().to_numpy()))
    failed = failed[[tuple(r) not in done for r in failed[key].to_numpy()]].drop_duplicates(key, keep="last")
    failed = failed.reset_index(drop=True)
    for df in (st, reach, failed):
        df["setting"] = pd.Categorical(df["setting"], SETTINGS, ordered=True)

    # --- A. patients ---------------------------------------------------------------------------------------------
    pat = pat.sort_values(["patient_seed", "area_mm2"], ascending=[True, False])
    pat["size_rank"] = pat.groupby("patient_seed").cumcount() + 1      # 1 = largest fascicle of that patient
    pstat = pat.groupby("patient_seed").agg(
        n_fascicles=("fascicle", "size"), total_area_mm2=("area_mm2", "sum"), largest_mm2=("area_mm2", "max"),
        smallest_mm2=("area_mm2", "min"), median_area_mm2=("area_mm2", "median"),
        mean_distance_from_centre_mm=("r_centre_mm", "mean"))
    area = pat.area_mm2.to_numpy()
    pstat["CV_area_others"] = pat[pat.size_rank > 1].groupby("patient_seed").area_mm2.agg(lambda a: a.std() / a.mean())

    # --- B. per scenario (patient x setting x rep) ----------------------------------------------------------------
    sc = st.groupby(["patient_seed", "setting", "rep"], observed=True).agg(
        attempts_mean=("attempts", "mean"), fascicles_pierced=("fascicles_pierced", "sum"),
        pads_in_fascicle=("pads_in_fascicle", "sum"), max_dev_mm=("max_lateral_deviation_mm", "max")).reset_index()
    rc = reach.groupby(["patient_seed", "setting", "rep"], observed=True).agg(
        fascicles_with_pad_inside=("pads_inside", lambda v: int(np.sum(v > 0))),
        fascicles_within_0p1mm=("distance_to_nearest_pad_mm", lambda d: int(np.sum(d <= REACH_MM))),
        worst_distance_mm=("distance_to_nearest_pad_mm", "max")).reset_index()
    sc = sc.merge(rc, on=["patient_seed", "setting", "rep"])
    sc["acceptance_pct"] = 100 / sc.attempts_mean
    metrics = {"attempts_mean": "insertion attempts per station (mean)",
               "fascicles_pierced": "fascicles pierced (8 leads)",
               "pads_in_fascicle": "shank pads inside a fascicle (of 32)",
               "fascicles_with_pad_inside": "fascicles with ≥ 1 pad inside (of 10)",
               "fascicles_within_0p1mm": "fascicles with a pad within 0.1 mm (of 10)",
               "worst_distance_mm": "distance from the worst-served fascicle to the nearest pad [mm]"}
    rows = []
    for m in metrics:
        groups = [sc[sc.setting == s][m].dropna().to_numpy() for s in SETTINGS if (sc.setting == s).any()]
        H, pval = kruskal(*groups) if len(groups) > 1 and all(len(g) > 1 for g in groups) else (np.nan, np.nan)
        rr = spearmanr(sc.setting.map(R50_MM).astype(float), sc[m], nan_policy="omit")
        row = {"metric": metrics[m], "Kruskal-Wallis H": H, "p (settings differ)": pval,
               "Spearman rho with r50": rr.statistic, "p (trend)": rr.pvalue}
        for s in SETTINGS:
            v = sc[sc.setting == s][m]
            row[f"{s}: median [IQR]"] = f"{v.median():.2f} [{v.quantile(0.25):.2f}-{v.quantile(0.75):.2f}]" if len(v) else "-"
        rows.append(row)
    TEST = pd.DataFrame(rows)
    # per fascicle size: is a small fascicle harder to reach?
    reach = reach.merge(pat[["patient_seed", "fascicle", "area_mm2", "size_rank"]], on=["patient_seed", "fascicle"])
    bysize = reach.groupby(["setting", "size_rank"], observed=True).agg(
        area_mm2_median=("area_mm2", "median"), p_pad_inside=("pads_inside", lambda v: np.mean(v > 0)),
        distance_median_mm=("distance_to_nearest_pad_mm", "median")).reset_index()
    # patient effect at the default setting
    pdef = sc[sc.setting == "default"].groupby("patient_seed")[list(metrics)].mean()
    # how much of the spread comes from the patient (anatomy) and how much from the random insertion stream:
    # one-way intraclass correlation ICC(1) with patient as group (3 streams per patient), plus Kruskal-Wallis
    # across patients; computed at the production setting
    prow = []
    dsc = sc[sc.setting == "default"]
    for m_ in metrics:
        g_ = dsc.groupby("patient_seed")[m_]
        k_ = g_.size().mean()
        msb, msw = k_ * g_.mean().var(ddof=1), g_.var(ddof=1).mean()
        prow.append({"metric": metrics[m_], "ICC(1): share of variance between patients": (msb - msw) / (msb + (k_ - 1) * msw),
                     "Kruskal-Wallis across patients: p": kruskal(*[v.to_numpy() for _, v in g_]).pvalue,
                     "patient means: min": g_.mean().min(), "patient means: max": g_.mean().max()})
    PEFF = pd.DataFrame(prow)
    # feasibility: for how many (patient, stream) pairs could a full 8-station scenario be built at all?
    failed["station"] = failed.reason.str.extract(r"station ([+-]?\d+)", expand=False)
    ok = sc.assign(built=1)[key + ["built"]]
    allk = pd.MultiIndex.from_product([sorted(pat.patient_seed.unique()), SETTINGS, [1, 2, 3]], names=key).to_frame(index=False)
    allk["setting"] = pd.Categorical(allk["setting"], SETTINGS, ordered=True)
    feas = allk.merge(ok, on=key, how="left").fillna({"built": 0})
    FEAS = feas.groupby("setting", observed=True).built.agg(scenarios="size", built="sum").reset_index()
    FEAS["built_pct"] = 100 * FEAS.built / FEAS.scenarios
    FEAS["patients_with_no_valid_scenario"] = [int((feas[feas.setting == s_].groupby("patient_seed").built.sum() == 0).sum())
                                               for s_ in FEAS.setting]
    ct = np.array([FEAS.built, FEAS.scenarios - FEAS.built])
    chi = chi2_contingency(ct[:, ct.sum(axis=0) > 0]) if (ct[1] > 0).any() else None
    FEAS["chi2 test across settings: p"] = chi.pvalue if chi is not None else np.nan
    FEASP = feas.groupby(["patient_seed", "setting"], observed=True).built.sum().unstack()[SETTINGS]

    # --- C. FEM toy configurations ----------------------------------------------------------------------------
    p1 = pd.read_csv(STATS_DIR / "part1" / "part1_contacts.csv")
    AF10_ua01 = pd.read_excel(STATS_DIR / "part1" / "part1_model_values.xlsx", sheet_name="AF10_per_fascicle", index_col=0)
    shank = p1[p1.type == "shank"]
    fem_rows, fem_sel = [], []
    order = ["S1_lowpierce", "UA01 (S1, default)", "S1_highpierce", "S2", "S3", "S4"]     # by r50, then patients
    found = {f.stem.replace("_contacts", ""): f for f in FEM.glob("*_contacts.csv")}
    found["UA01 (S1, default)"] = None
    cfgs = [(n, found[n]) for n in order if n in found] + [(n, f) for n, f in found.items() if n not in order]
    for name, f in cfgs:
        if f is None:
            C = shank[["contact", "location", "R_access_kOhm"]].rename(columns={"R_access_kOhm": "R_kOhm"})
            A = AF10_ua01.loc[shank.contact]
        else:
            C = pd.read_csv(f).rename(columns={"id": "contact"})
            m = loadmat(FEM / f"{name}_af.mat")
            A = af10_table(m["afmax"], m["fascicle"].ravel().astype(int), m["contact"].ravel().astype(int))
        sel = selectivity(A)
        C = C.merge(sel, left_on="contact", right_index=True)
        C["config"] = name
        C["in_fascicle"] = C.location.str.contains("F")
        fem_rows.append(C)
        tg = C.groupby("target").SI.max()
        fem_sel.append({"config": name, "contacts": len(C), "R_median_kOhm": C.R_kOhm.median(),
                        "R_IQR_kOhm": f"{C.R_kOhm.quantile(0.25):.1f}-{C.R_kOhm.quantile(0.75):.1f}",
                        "contacts_in_a_fascicle": int(C.in_fascicle.sum()), "SI_median": C.SI.median(),
                        "fascicles_targeted": int(C.target.nunique()),
                        "fascicles_targeted_with_SI_above_2": int((tg > 2).sum())})
    FR = pd.concat(fem_rows, ignore_index=True)
    FS = pd.DataFrame(fem_sel)

    # --- workbook --------------------------------------------------------------------------------------------------
    readme = [
        ("What", "Part 2 of the statistical study: toy experiments. (A) differences between patients made by our generator; "
                 "(B) what the pierce probability changes; (C) the electrical consequences with the full 3D FEM."),
        ("Patients", "Generator src/geometry/makePatient.m (config/pw6_3d_params.m) with seeds 1-10: same nerve (oval, 9.20 mm2, "
                     "roundness 0.62) and same literature totals (10 fascicles, 5.01 mm2, largest 1.49 mm2); the other sizes "
                     "(log-normal, CV 0.5) and the positions are random. Seed 1 = UA01. Irregular outlines as in production."),
        ("Pierce settings", "P(pierce) = 1/(1 + (r50/r)^6) * cos(gamma)^2 (src/insertion/pierceProbability.m), r = equivalent "
                            "fascicle radius, gamma = contact angle. Only r50 varies: never (no fascicle pierced), low 0.60 mm, "
                            "default 0.38 mm (production), high 0.25 mm, always (r50 -> 0: only the angle matters)."),
        ("Scenario", "One accepted lead per station, as the 3D model draws it (insertionScenario: first random insertion that "
                     "crosses the nerve wall to wall with its 4 pads inside). 3 independent random streams per patient and "
                     "setting. Numerical speed-up: leads still inside the nerve after 20 mm of path are rejected (loops)."),
        ("stations", "One row per (patient, setting, stream, station): attempts needed, fascicles pierced / slid around, pads "
                     "inside a fascicle and the tissue of each pad (0 = epineurium, k = fascicle k), lateral deviation."),
        ("scenarios", "One row per (patient, setting, stream): totals over the 8 stations; fascicles reached (pad inside, or "
                      "within 0.1 mm), distance from the worst-served fascicle to its nearest pad."),
        ("tests", "Medians [IQR] per setting, Kruskal-Wallis test across the five settings, Spearman correlation with r50."),
        ("by_fascicle_size", "Per setting and size rank (1 = largest fascicle of the patient): probability that a pad ends inside, "
                             "median distance to the nearest pad."),
        ("patients", "Anatomy of each generated patient (one row per fascicle) and per-patient summary."),
        ("fem_contacts / fem_summary", "Full 3D FEM: 32 shank contacts per configuration (UA01 from part 1; S2-S4 other patients; "
                                       "S1_lowpierce / S1_highpierce UA01's anatomy with another r50): access resistance, tissue, "
                                       "target fascicle and selectivity index from the activating function (AF10, part-1 "
                                       "definition)."),
        ("failed", "Patient x setting x stream for which no valid insertion was found at some station in 3000 draws "
                   "(station = the first station that failed)."),
        ("feasibility", "Per setting: how many patient x stream scenarios could be built (a valid lead at all 8 stations), "
                        "patients for which none of the 3 streams worked, chi-square test of independence across settings."),
        ("feasibility_by_patient", "Scenarios built (of 3 streams) per patient and setting."),
        ("patient_effect", "At the production setting: share of the variance of each metric that comes from the patient "
                           "(ICC(1), one-way, patient = group, 3 insertion streams each; 1 = all from the anatomy, 0 = all "
                           "from the random insertion), Kruskal-Wallis across patients, range of the patient means."),
    ]
    write_workbook(OUT / "part2_toy_experiments.xlsx",
                   {"tests": TEST, "scenarios": sc, "stations": st, "by_fascicle_size": bysize,
                    "patients_summary": pstat, "patients": pat, "default_by_patient": pdef,
                    "fem_summary": FS, "fem_contacts": FR, "failed": failed, "feasibility": FEAS,
                    "feasibility_by_patient": FEASP, "patient_effect": PEFF}, readme)

    # --- figures ----------------------------------------------------------------------------------------------------
    # fig 1: the 10 generated patients (equivalent circles of the fascicles)
    seeds = sorted(pat.patient_seed.unique())
    rank_cmap = plt.get_cmap("viridis")                  # sequential: dark = largest, yellow = smallest
    fig, axs = plt.subplots(2, 5, figsize=(20, 7.5))
    for ax in axs.ravel()[len(seeds):]:
        ax.axis("off")                                   # fewer patients than panels
    for ax, s in zip(axs.ravel(), seeds):
        ax.add_patch(Ellipse((0, 0), 2 * NERVE_AXES_MM[0], 2 * NERVE_AXES_MM[1], fc="#f3e6cf", ec="k", lw=1.2))
        for _, r in pat[pat.patient_seed == s].iterrows():
            k = int(r.size_rank)                         # iterrows gives floats: a float would be read as a fraction
            ax.add_patch(Circle((r.x_mm, r.y_mm), np.sqrt(r.area_mm2 / np.pi), fc=rank_cmap((k - 1) / 9), ec="k",
                                lw=0.6, alpha=0.9))
            ax.text(r.x_mm, r.y_mm, str(k), ha="center", va="center", fontsize=8 if r.area_mm2 > 0.08 else 6.5,
                    color="w" if k <= 5 else "k")
        ax.set_xlim(-2.4, 2.4); ax.set_ylim(-1.6, 1.6); ax.set_aspect("equal"); ax.grid(False)
        ax.set_title(f"seed {s}" + (" (UA01)" if s == 1 else ""), fontsize=13)
        ax.set_xticks([-2, 0, 2]); ax.set_yticks([-1, 0, 1])
    for ax in axs[1]:
        ax.set_xlabel("x [mm]")
    for ax in axs[:, 0]:
        ax.set_ylabel("y [mm]")
    fig.suptitle("Generated patients: same totals, different sizes and positions\n(number and colour = size rank, "
                 "1 = largest; fascicles drawn as circles of equal area)", fontsize=14)
    save(fig, OUT / "fig1_generated_patients.png")

    # fig 2: fascicle sizes per patient
    fig, ax = plt.subplots(figsize=(12, 5.5))
    for s in seeds:
        g = pat[pat.patient_seed == s]
        ax.scatter(np.full(len(g), s) + np.linspace(-0.25, 0.25, len(g)), g.area_mm2, c=[cmap((r - 1) % 10) for r in g.size_rank],
                   edgecolor="k", s=55)
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(plt.FixedLocator([0.05, 0.1, 0.2, 0.5, 1, 1.5]))
    ax.yaxis.set_major_formatter(plt.FormatStrFormatter("%g"))
    ax.yaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xticks(seeds, [f"{s}\n(UA01)" if s == 1 else str(s) for s in seeds])
    ax.set(xlabel="patient (generator seed)", ylabel="fascicle area [mm²] (log)",
           title="Fascicle sizes of each patient (largest fixed at 1.49 mm², total fixed at 5.01 mm²;\n"
                 "colour = size rank within the patient)")
    save(fig, OUT / "fig2_fascicle_sizes.png")

    # fig 3: effect of the pierce setting on the main metrics (box over patients x streams)
    show = ["fascicles_pierced", "pads_in_fascicle", "fascicles_with_pad_inside", "attempts_mean"]
    short = {"never": "never\n∞", "low": "low\n0.60", "default": "default\n0.38", "high": "high\n0.25", "always": "always\n0"}
    fig, axs = plt.subplots(1, 4, figsize=(22, 6.4))
    for ax, m in zip(axs, show):
        data = [sc[sc.setting == s][m].to_numpy() for s in SETTINGS]
        ax.boxplot(data, widths=0.55, showfliers=False)
        rng = np.random.default_rng(2)
        for i, d in enumerate(data, start=1):
            ax.scatter(i + rng.uniform(-0.15, 0.15, len(d)), d, s=14, color=OKABE_ITO[0], alpha=0.6, zorder=3)
            if len(d) == 0:                              # e.g. "never": no scenario could be built
                ax.text(i, 0.5, "no valid\ninsertion", transform=ax.get_xaxis_transform(), ha="center",
                        va="center", fontsize=10, color="0.4", rotation=90)
        ax.set_xticks(range(1, 6), [short[s] for s in SETTINGS], fontsize=11)
        ax.set_xlabel("pierce setting, r50 [mm]")
        p = TEST.loc[TEST.metric == metrics[m], "p (settings differ)"].iloc[0]
        ax.set_title(f"{metrics[m]}\nKruskal-Wallis p = {p:.1e}", fontsize=12)
        if m == "attempts_mean":
            ax.set_yscale("log")
            ax.yaxis.set_major_formatter(plt.FormatStrFormatter("%g"))
    fig.suptitle("What the pierce probability changes (each dot = one patient × one random insertion stream; 8 stations)",
                 fontsize=15, y=1.03)
    save(fig, OUT / "fig3_pierce_setting_effects.png")

    # fig 4: patient x setting heatmap of fascicles with a pad inside
    H = sc.groupby(["patient_seed", "setting"], observed=True).fascicles_with_pad_inside.mean().unstack()           .reindex(index=sorted(pat.patient_seed.unique()), columns=SETTINGS)
    fig, ax = plt.subplots(figsize=(9, 7))
    im = ax.imshow(H.values, cmap="YlGnBu", vmin=0, vmax=10, aspect="auto")
    for i in range(H.shape[0]):
        for j in range(H.shape[1]):
            if np.isfinite(H.values[i, j]):
                ax.text(j, i, f"{H.values[i, j]:.1f}", ha="center", va="center", fontsize=11,
                        color="w" if H.values[i, j] > 6 else "k")
            else:
                ax.text(j, i, "no valid\ninsertion", ha="center", va="center", fontsize=8.5, color="0.35")
    ax.set_xticks(range(5), [SET_LABEL[s] for s in SETTINGS], fontsize=11)
    ax.set_yticks(range(len(H)), [f"seed {s}" + (" (UA01)" if s == 1 else "") for s in H.index])
    ax.grid(False)
    ax.set(xlabel="pierce setting", title="Fascicles with at least one shank pad inside\n(mean of 3 random insertion streams, of 10)")
    fig.colorbar(im, ax=ax, label="fascicles with a pad inside")
    save(fig, OUT / "fig4_patient_by_setting_reach.png")

    # fig 5: reach by fascicle size rank
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(16, 5.8))
    for i, s in enumerate(SETTINGS):
        g = bysize[bysize.setting == s]
        if g.empty:                                      # no valid scenario at this setting
            continue
        a1.plot(g.size_rank, 100 * g.p_pad_inside, "o-", color=OKABE_ITO[i], lw=2, label=SET_LABEL[s].replace("\n", " "))
        a2.plot(g.size_rank, g.distance_median_mm, "o-", color=OKABE_ITO[i], lw=2)
    a1.set(xlabel="fascicle size rank (1 = largest of the patient)", ylabel="probability of ≥ 1 pad inside [%]",
           title="Large fascicles get pads inside; small ones almost never")
    a2.set(xlabel="fascicle size rank (1 = largest of the patient)", ylabel="median distance to the nearest pad [mm]",
           title="How far the nearest pad is from each fascicle")
    a2.axhline(REACH_MM, color="k", ls=":", lw=1)
    a1.legend(title="pierce setting", loc="upper right")
    for a in (a1, a2):
        a.set_xticks(range(1, 11))
    save(fig, OUT / "fig5_reach_by_fascicle_size.png")

    # fig 6: patient-to-patient variability at the default setting
    fig, ax = plt.subplots(figsize=(12, 5.5))
    m = sc[sc.setting == "default"]
    for i, (col, lab) in enumerate([("pads_in_fascicle", "pads inside a fascicle (of 32)"),
                                    ("fascicles_with_pad_inside", "fascicles with a pad inside (of 10)"),
                                    ("fascicles_pierced", "fascicles pierced (8 leads)")]):
        g = m.groupby("patient_seed")[col]
        mu = g.mean()                                    # patients with >= 1 valid scenario at this setting
        ax.errorbar(mu.index.to_numpy(dtype=float) + (i - 1) * 0.2, mu.to_numpy(),
                    yerr=[(mu - g.min()).to_numpy(), (g.max() - mu).to_numpy()],
                    fmt="o", ms=8, capsize=4, color=OKABE_ITO[i], label=lab)
    ax.set_xticks(seeds, [f"{s}\n(UA01)" if s == 1 else str(s) for s in seeds])
    ax.set(xlabel="patient (generator seed)", ylabel="count", title="Patient-to-patient variability at the production pierce "
                                                                   "setting (dot = mean, bar = range of 3 insertion streams)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3)
    save(fig, OUT / "fig6_patient_variability_default.png")

    # fig 7: FEM access resistance per configuration
    names = FS.config.tolist()
    LBL = {"UA01 (S1, default)": "UA01\n0.38", "S1_lowpierce": "S1\n0.60", "S1_highpierce": "S1\n0.25"}
    labels = [LBL.get(n, n + "\n0.38") for n in names]
    xlab = "configuration: patient (seed) and pierce r50 [mm]"
    leg_h = [plt.Line2D([], [], marker="o", ls="", mfc=OKABE_ITO[2], mec="k", ms=8),
             plt.Line2D([], [], marker="o", ls="", mfc=OKABE_ITO[0], mec="k", ms=8)]
    leg_l = ["contact inside a fascicle", "contact in the epineurium"]
    fig, ax = plt.subplots(figsize=(13, 6))
    rng = np.random.default_rng(3)
    for i, n in enumerate(names, start=1):
        g = FR[FR.config == n]
        ax.boxplot([g.R_kOhm], positions=[i], widths=0.5, showfliers=False)
        ax.scatter(i + rng.uniform(-0.14, 0.14, len(g)), g.R_kOhm, c=np.where(g.in_fascicle, OKABE_ITO[2], OKABE_ITO[0]),
                   edgecolor="k", s=40, zorder=3)
    ax.set_xticks(range(1, len(names) + 1), labels)
    ax.set(xlabel=xlab, ylabel="access resistance [kΩ]", title="Shank contacts: access resistance in every FEM configuration")
    ax.legend(leg_h, leg_l, loc="upper right")
    save(fig, OUT / "fig7_fem_resistance_by_config.png")

    # fig 8: FEM selectivity per configuration
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(16, 6))
    for i, n in enumerate(names, start=1):
        g = FR[FR.config == n]
        a1.boxplot([g.SI], positions=[i], widths=0.5, showfliers=False)
        a1.scatter(i + rng.uniform(-0.14, 0.14, len(g)), g.SI, c=np.where(g.in_fascicle, OKABE_ITO[2], OKABE_ITO[0]),
                   edgecolor="k", s=36, zorder=3)
    a1.set_yscale("log")
    a1.yaxis.set_major_locator(plt.FixedLocator([1, 2, 5, 10, 20, 50]))
    a1.yaxis.set_major_formatter(plt.FormatStrFormatter("%g"))
    a1.yaxis.set_minor_formatter(plt.NullFormatter())
    a1.legend(leg_h, leg_l, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2, fontsize=11)
    a1.axhline(1, color="k", lw=1)
    a1.set_xticks(range(1, len(names) + 1), labels, fontsize=10.5)
    a1.set(xlabel=xlab, ylabel="selectivity index (AF10 target / second)", title="Selectivity of the 32 shank contacts")
    xx = np.arange(len(names))
    a2.bar(xx - 0.2, FS.fascicles_targeted, 0.4, color=OKABE_ITO[5], edgecolor="k", label="target of ≥ 1 contact")
    a2.bar(xx + 0.2, FS.fascicles_targeted_with_SI_above_2, 0.4, color=OKABE_ITO[2], edgecolor="k", label="… with SI > 2")
    a2.set_xticks(xx, labels, fontsize=10.5)
    a2.set(xlabel=xlab, ylabel="fascicles (of 10)", ylim=(0, 10.5), title="Fascicles the shank contacts can address")
    a2.legend(loc="upper right")
    save(fig, OUT / "fig8_fem_selectivity_by_config.png")

    # fig 9: feasibility of the insertion per patient and setting
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(17, 6.5), gridspec_kw={"width_ratios": [1.1, 1]})
    im = a1.imshow(FEASP.values, cmap="RdYlGn", vmin=0, vmax=3, aspect="auto")
    for i in range(FEASP.shape[0]):
        for j in range(FEASP.shape[1]):
            a1.text(j, i, f"{int(FEASP.values[i, j])}/3", ha="center", va="center", fontsize=11)
    a1.set_xticks(range(5), [SET_LABEL[s_] for s_ in SETTINGS], fontsize=11)
    a1.set_yticks(range(len(FEASP)), [f"seed {s_}" + (" (UA01)" if s_ == 1 else "") for s_ in FEASP.index])
    a1.grid(False)
    a1.set(xlabel="pierce setting", title="Random insertion streams that gave a valid lead\nat all 8 stations (of 3)")
    a2.bar(range(5), FEAS.built_pct, color=[OKABE_ITO[i] for i in range(5)], edgecolor="k")
    for i, (b, n) in enumerate(zip(FEAS.built, FEAS.scenarios)):
        a2.text(i, FEAS.built_pct.iloc[i] + 2, f"{int(b)}/{int(n)}", ha="center", fontsize=11)
    a2.set_xticks(range(5), [SET_LABEL[s_] for s_ in SETTINGS], fontsize=11)
    pchi = FEAS["chi2 test across settings: p"].iloc[0]
    a2.set(xlabel="pierce setting", ylabel="scenarios built [%]", ylim=(0, 112),
           title=f"Feasibility over all patients (chi-square p = {pchi:.1e})")
    save(fig, OUT / "fig9_insertion_feasibility.png")
    print(TEST.to_string())
    print(FEAS.to_string())
    print(FS.to_string())


if __name__ == "__main__":
    main()
