"""Runs every analysis from the data files and writes the result tables.

Usage: python scripts/analysis.py
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
import stats_utils as su

ROOT = Path(__file__).resolve().parents[1]
REP, DIG, OUT = ROOT / "data/reported", ROOT / "data/digitised", ROOT / "results"
OUT.mkdir(exist_ok=True)
SEED, DRAWS = 20261222, 200_000
rng = np.random.default_rng(SEED)
key = {}


def save(df, name, nd=4):
    df.round(nd).to_csv(OUT / name, index=False)
    print(f"\n== {name}\n{df.round(3).to_string(index=False)}")


def q(x):
    return [float(v) for v in np.percentile(x, [2.5, 97.5])]


# ---------------------------------------------------------------- 1. response rates
orr = pd.read_csv(REP / "orr_by_reader.csv")
ci = [su.clopper_pearson(x, n) for x, n in zip(orr.x, orr.n)]
orr["pct"] = 100 * orr.x / orr.n
orr["lo"], orr["hi"] = [100 * c[0] for c in ci], [100 * c[1] for c in ci]
save(orr, "response_rates.csv", 2)

# ---------------------------------------------------------------- 2. paired reads
rows = []
for r in pd.read_csv(REP / "paired_reads.csv").itertuples():
    a, b, c, d = r.both, r.read1_only, r.read2_only, r.neither
    e, lo, hi = su.paired_difference(a, b, c, d)
    k, kl, kh = su.cohen_kappa(a, b, c, d)
    rows.append(dict(read_1=r.read_1, read_2=r.read_2, both=a, read1_only=b, read2_only=c, neither=d,
                     pct_1=100 * (a + b) / r.n, pct_2=100 * (a + c) / r.n, diff_pp=100 * e, lo=100 * lo,
                     hi=100 * hi, p_mcnemar=su.mcnemar_exact(b, c), agreement=a + d,
                     agreement_pct=100 * (a + d) / r.n, kappa=k, kappa_lo=kl, kappa_hi=kh))
paired = pd.DataFrame(rows)
save(paired, "paired_reads.csv")

# ---------------------------------------------------------------- 3. timing of response
tm = pd.read_csv(REP / "adult_nci_response_timing.csv")
fu = pd.read_csv(DIG / "adult_nci_followup.csv")
tr = pd.read_csv(DIG / "adult_nci_trajectories.csv")
assert len(tm) == 21 and tm.onset_cycles.median() == 12 and (tm.onset_cycles.min(), tm.onset_cycles.max()) == (4, 54)
N = 33
rows = []
for c in (4, 8, 12, 16, 24, 36, 60):
    conf, ons = int((tm.confirmed_cycles <= c).sum()), int((tm.onset_cycles <= c).sum())
    reached = int((fu.cycles_completed >= c).sum())
    off = int(((fu.cycles_completed < c) & (fu.on_treatment_at_cutoff == 0)).sum())
    adm = int(((fu.cycles_completed < c) & (fu.on_treatment_at_cutoff == 1)).sum())
    scanned = int((tr.after_cycles == c).sum())
    lo, hi = su.clopper_pearson(conf, N)
    rows.append(dict(cycles=c, onset_cumulative=ons, confirmed_cumulative=conf, pct_of_33=100 * conf / N,
                     lo=100 * lo, hi=100 * hi, completed_cycle=reached, stopped_before=off,
                     censored_by_cutoff=adm, scan_available=scanned,
                     reached_without_scan=max(reached - scanned, 0)))
timing = pd.DataFrame(rows)
save(timing, "adult_nci_confirmed_response_by_cycle.csv", 2)

on = pd.read_csv(REP / "onset_reported.csv")[["cohort", "after_cycles", "n_onset", "n_responders", "n_analysed"]]
ttr = pd.read_csv(REP / "komet_ttr_final.csv")
cum = np.round((1 - ttr.response_free_pct / 100) * ttr.n_responders).astype(int).tolist()   # 8, 10, 14, 16
kom = pd.DataFrame(dict(cohort="KOMET", after_cycles=[4, 8, 12, 16, 24],
                        n_onset=[cum[0], cum[1] - cum[0], cum[2] - cum[1], cum[3] - cum[2], 17 - cum[3]],
                        n_responders=17, n_analysed=71))
nci = pd.DataFrame([dict(cohort="NCI adult trial", after_cycles=c, n_onset=int((tm.onset_cycles == c).sum()),
                         n_responders=21, n_analysed=33) for c in sorted(tm.onset_cycles.unique())])
onset = pd.concat([on, nci, kom])
onset["cumulative"] = onset.groupby("cohort").n_onset.cumsum()
save(onset, "response_onset.csv")
rows = []
for name, g in onset.groupby("cohort", sort=False):
    x, n, m = int(g[g.after_cycles <= 12].n_onset.sum()), int(g.n_responders.iloc[0]), int(g.n_analysed.iloc[0])
    lo, hi = su.clopper_pearson(x, n)
    rows.append(dict(cohort=name, onset_by_12=x, responders=n, share=x / n, lo=lo, hi=hi, analysed=m,
                     rate_12_pct=100 * x / m, rate_any_pct=100 * n / m))
early = pd.DataFrame(rows).set_index("cohort")
save(early.reset_index(), "early_response_share.csv")

# ---------------------------------------------------------------- 4. reader, window, remainder
s = pd.read_csv(REP / "paired_reads.csv").iloc[0]
cells = np.array([s.both, s.read1_only, s.read2_only, s.neither])
komet = np.array([14, 3, 54])  # confirmed by cycle 16; confirmed later; no confirmed response at final cut-off
D = rng.dirichlet(cells + 0.5, DRAWS)
K = rng.dirichlet(komet + 0.5, DRAWS)


def account(p_nci, p_icr, k16, kfin):
    tot_l, tot_a = np.log(p_nci / k16), p_nci - k16
    return dict(reader_pp=100 * (p_nci - p_icr), window_pp=100 * (kfin - k16), remainder_pp=100 * (p_icr - kfin),
                total_pp=100 * tot_a,
                reader_share_log=100 * np.log(p_nci / p_icr) / tot_l, window_share_log=100 * np.log(kfin / k16) / tot_l,
                remainder_share_log=100 * np.log(p_icr / kfin) / tot_l,
                reader_share_abs=100 * (p_nci - p_icr) / tot_a, window_share_abs=100 * (kfin - k16) / tot_a,
                remainder_share_abs=100 * (p_icr - kfin) / tot_a,
                reader_ratio=p_icr / p_nci, window_ratio=k16 / kfin, remainder_ratio=kfin / p_icr)


pt = account(33 / 50, 22 / 50, 14 / 71, 17 / 71)
sim = account(D[:, 0] + D[:, 1], D[:, 0] + D[:, 2], K[:, 0], K[:, 0] + K[:, 1])
acc = pd.DataFrame([dict(quantity=k, estimate=pt[k], lo=q(sim[k])[0], hi=q(sim[k])[1]) for k in pt])
save(acc, "reader_window_remainder.csv")
rows = []
for lab, x in (("first central review", 22), ("second central review", 20)):
    lo, hi = su.miettinen_nurminen(x, 50, 17, 71)
    rows.append(dict(comparison=f"SPRINT {lab} vs KOMET final", x1=x, n1=50, x2=17, n2=71,
                     diff_pp=100 * (x / 50 - 17 / 71), lo=100 * lo, hi=100 * hi))
for lab, rc in (("investigator", (13, 6)), ("central review", (10, 5))):
    lo, hi = su.miettinen_nurminen(rc[0], 16, rc[1], 16)
    rows.append(dict(comparison=f"Chinese phase 1 children vs adults, {lab}", x1=rc[0], n1=16, x2=rc[1], n2=16,
                     diff_pp=100 * (rc[0] - rc[1]) / 16, lo=100 * lo, hi=100 * hi))
for lab, a in (("ReNeu 24 cycles", (29, 56, 24, 58)), ("ReNeu with extension", (31, 56, 27, 58)),
               ("Korean phase 2", (55, 59, 26, 30)), ("SPRINT vs NCI adult trial (separate studies)", (33, 50, 21, 33))):
    lo, hi = su.miettinen_nurminen(*a)
    rows.append(dict(comparison=f"{lab} children vs adults", x1=a[0], n1=a[1], x2=a[2], n2=a[3],
                     diff_pp=100 * (a[0] / a[1] - a[2] / a[3]), lo=100 * lo, hi=100 * hi))
save(pd.DataFrame(rows), "rate_differences.csv", 2)

# ---------------------------------------------------------------- 5. transported predictions for KOMET
W = {"selumetinib (NCI adult trial)": (13, 8, 12), "mirdametinib (ReNeu adults)": (17, 7, 34)}
rows, R = [], (D[:, 0] + D[:, 2]) / (D[:, 0] + D[:, 1])
sens, fpos = D[:, 0] / (D[:, 0] + D[:, 1]), D[:, 2] / (D[:, 2] + D[:, 3])
for lab, (early_n, late_n, non) in W.items():
    A = rng.dirichlet(np.array([early_n, late_n, non]) + 0.5, DRAWS)
    n = early_n + late_n + non
    for win, x, p, obs in (("confirmed by cycle 16", early_n, A[:, 0], 14), ("any time", early_n + late_n, A[:, 0] + A[:, 1], 17)):
        if "ReNeu" in lab:      # SPRINT NCI rate scaled by the ReNeu adult:child ratio, reader ratio and window share
            C = rng.dirichlet(np.array([29, 27]) + 0.5, DRAWS)
            pred, est = (D[:, 0] + D[:, 2]) * p / C[:, 0], 22 / 50 * (x / n) / (29 / 56)
            models = [("ratio", est, pred)]
        else:
            models = [("ratio", x / n * 22 / 33, p * R), ("conditional", x / n * 21 / 33 + (1 - x / n) * 1 / 17, p * sens + (1 - p) * fpos)]
        for m, est, pred in models:
            pred = np.clip(pred, 0, 1)
            y = rng.binomial(71, pred)
            rows.append(dict(source=lab, window=win, model=m, predicted_pct=100 * est, lo=100 * q(pred)[0], hi=100 * q(pred)[1],
                             observed=obs, observed_pct=100 * obs / 71, pred_int_lo=100 * np.percentile(y, 2.5) / 71,
                             pred_int_hi=100 * np.percentile(y, 97.5) / 71, prob_at_or_below_observed=float((y <= obs).mean())))
pred = pd.DataFrame(rows)
save(pred, "transported_predictions.csv")

base = 21 / 33
grid = pd.DataFrame([dict(reader_ratio=r, early_share=w, predicted_pct=100 * base * r * w)
                     for r in np.round(np.arange(0.40, 1.001, 0.05), 2) for w in np.round(np.arange(0.40, 1.001, 0.05), 2)])
save(grid, "sensitivity_grid.csv")
tip = pd.DataFrame([
    dict(target="KOMET primary 14/71", held="early share 13/21", solved="reader ratio", value=14 / 71 / (13 / 33)),
    dict(target="KOMET primary 14/71", held="reader ratio 22/33", solved="early share", value=14 / 71 / (base * 22 / 33)),
    dict(target="KOMET primary 14/71", held="early share 14/17 (KOMET)", solved="reader ratio", value=14 / 71 / (base * 14 / 17)),
    dict(target="KOMET final 17/71", held="no window", solved="reader ratio", value=17 / 71 / base)])
save(tip, "tipping_points.csv")

# ---------------------------------------------------------------- 6. response threshold in KOMET
h = pd.read_csv(REP / "best_change_histograms.csv")
h = h[h.period.str.startswith("randomised")]


def ge(cohort, t):
    g = h[h.cohort == cohort]
    return int(g.loc[g.bin_upper <= -t, "count"].sum())


T = list(range(5, 55, 5))
xs, xp = np.array([ge("KOMET selumetinib", t) for t in T]), np.array([ge("KOMET placebo", t) for t in T])


# pointwise score intervals, and Bonferroni-adjusted score intervals for simultaneous coverage of all thresholds
crit = float(stats.norm.ppf(1 - 0.05 / (2 * len(T))))
rows = []
for t, a, b in zip(T, xs, xp):
    lo, hi = su.miettinen_nurminen(a, 71, b, 74)
    slo, shi = su.miettinen_nurminen(a, 71, b, 74, z=crit)
    rows.append(dict(threshold=t, selumetinib=a, placebo=b, pct_sel=100 * a / 71, pct_pbo=100 * b / 74, diff_pp=100 * (a / 71 - b / 74),
                     lo=100 * lo, hi=100 * hi, sim_lo=100 * slo, sim_hi=100 * shi))
thr = pd.DataFrame(rows)
key["bonferroni_z_ten_thresholds"] = crit
save(thr, "komet_threshold_differences.csv", 2)

# ---------------------------------------------------------------- 7. volume change by visit
v = pd.read_csv(REP / "volume_by_visit.csv")
half = stats.t.ppf(0.975, v.n - 1) * v.sd / np.sqrt(v.n)
v["mean_lo"], v["mean_hi"] = v["mean"] - half, v["mean"] + half
save(v.drop(columns=["source"]), "volume_by_visit.csv", 2)
rows = []
for a, b in (("ReNeu adults", "KOMET selumetinib"), ("ReNeu children", "SPRINT"), ("SPRINT", "KOMET selumetinib"), ("ReNeu children", "ReNeu adults"),
             ("KOMET selumetinib", "KOMET placebo")):
    for c in (4, 8, 12, 16, 20, 24):
        A, Bv = v[(v.cohort == a) & (v.after_cycles == c)], v[(v.cohort == b) & (v.after_cycles == c)]
        if len(A) and len(Bv):
            A, Bv = A.iloc[0], Bv.iloc[0]
            d, lo, hi = su.welch(A["mean"], A.sd, A.n, Bv["mean"], Bv.sd, Bv.n)
            rows.append(dict(a=a, b=b, after_cycles=c, n_a=A.n, n_b=Bv.n, diff_mean_pp=d, lo=lo, hi=hi, diff_median_pp=A["median"] - Bv["median"]))
save(pd.DataFrame(rows), "volume_differences_by_visit.csv", 2)

# ---------------------------------------------------------------- 8. depth within 12 cycles
nf = pd.read_csv(REP / "nf106_patient_volumes.csv")
nf_best = nf[["c4_pct", "c8_pct", "c12_pct"]].min(axis=1).dropna()
ad_best = tr[tr.after_cycles <= 12].groupby("participant")["pct_change"].min()
rows = []
for t in (20, 30, 40, 50):
    for lab, x, n, ev in (("KOMET selumetinib", ge("KOMET selumetinib", t), 71, 65), ("KOMET placebo", ge("KOMET placebo", t), 74, 71),
                          ("NCI adult trial", int((ad_best <= -t).sum()), 33, len(ad_best)), ("NF106 mirdametinib", int((nf_best <= -t).sum()), len(nf), len(nf_best))):
        lo, hi = su.clopper_pearson(x, n)
        rows.append(dict(cohort=lab, reduction_ge=t, x=x, n=n, evaluable=ev, pct=100 * x / n, lo=100 * lo, hi=100 * hi))
save(pd.DataFrame(rows), "best_reduction_within_12_cycles.csv", 2)

# ---------------------------------------------------------------- 9. bin placement
rows = []
for (co, asr, per), g in pd.read_csv(REP / "best_change_histograms.csv").groupby(["cohort", "assessor", "period"]):
    for pos, f in (("upper edge", 0), ("midpoint", 0.5), ("lower edge", 1)):
        x = np.repeat(g.bin_upper - f * (g.bin_upper - g.bin_lower), g["count"])
        rows.append(dict(cohort=co, assessor=asr, period=per, placement=pos, n=len(x), median=float(np.median(x)), mean=float(np.mean(x)),
                         n_ge20=int(g.loc[g.bin_upper <= -20, "count"].sum()), n_15_to_20=int(g.loc[g.bin_upper == -15, "count"].sum()),
                         n_20_to_25=int(g.loc[g.bin_upper == -20, "count"].sum())))
save(pd.DataFrame(rows), "bin_placement_sensitivity.csv", 2)

# number of best changes moved across the 20% threshold by a uniform 5-point shift
g = pd.read_csv(REP / "best_change_histograms.csv")
rows = []
for (co, asr, per, N0), d in g.groupby(["cohort", "assessor", "period", "N_denominator"]):
    f = lambda t: int(d.loc[d.bin_upper <= -t, "count"].sum())
    rows.append(dict(cohort=co, assessor=asr, period=per, n=N0, ge15=f(15), ge20=f(20), ge25=f(25),
                     pct_ge15=100 * f(15) / N0, pct_ge20=100 * f(20) / N0, pct_ge25=100 * f(25) / N0))
save(pd.DataFrame(rows), "threshold_shift.csv", 2)

key["seed"], key["draws"] = SEED, DRAWS
(OUT / "run_parameters.json").write_text(json.dumps(key, indent=1))
