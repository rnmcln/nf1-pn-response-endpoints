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
                     agreement_pct=100 * (a + d) / r.n, positive_agreement_pct=100 * 2 * a / (2 * a + b + c),
                     negative_agreement_pct=100 * 2 * d / (2 * d + b + c), kappa=k, kappa_lo=kl, kappa_hi=kh))
paired = pd.DataFrame(rows)
save(paired, "paired_reads.csv")
# separate the 20% threshold from confirmation: any scan with a reduction of at least 20% (confirmed or not)
x = pd.read_csv(REP / "sprint_category_crosstab.csv").set_index("central_first_review")
pr = ["confirmed PR", "unconfirmed PR"]
np_, nn_ = ["nci_confirmed_pr", "nci_unconfirmed_pr"], ["nci_stable", "nci_not_evaluable"]
no = ["stable", "not evaluable"]
a, b, c, d = (int(x.loc[i, j].to_numpy().sum()) for i, j in ((pr, np_), (no, np_), (pr, nn_), (no, nn_)))
e, lo, hi = su.paired_difference(a, b, c, d)
save(pd.DataFrame([dict(definition="reduction of at least 20% on any scan", both=a, nci_only=b, central_only=c, neither=d, diff_pp=100 * e,
                        lo=100 * lo, hi=100 * hi, p_mcnemar=su.mcnemar_exact(b, c),
                        nci_only_confirmed_central_unconfirmed=int(x.loc["unconfirmed PR", "nci_confirmed_pr"]),
                        nci_only_confirmed_central_stable=int(x.loc["stable", "nci_confirmed_pr"]))]), "sprint_threshold_vs_confirmation.csv")

# ---------------------------------------------------------------- 3. timing of response
tm = pd.read_csv(REP / "adult_nci_response_timing.csv")
fu = pd.read_csv(DIG / "adult_nci_followup.csv")
tr = pd.read_csv(DIG / "adult_nci_trajectories.csv")
assert len(tm) == 21 and tm.onset_cycles.median() == 12 and (tm.onset_cycles.min(), tm.onset_cycles.max()) == (4, 54)
N = 33
alt = tm.set_index("participant")[["onset_cycles", "confirmed_cycles"]].copy()
alt.loc[29] = [12, 16]          # alternative reading of participant 29
rows = []
for c in (4, 8, 12, 16, 24, 36, 60):
    conf, ons = int((tm.confirmed_cycles <= c).sum()), int((tm.onset_cycles <= c).sum())
    reached = int((fu.cycles_completed >= c).sum())
    off = int(((fu.cycles_completed < c) & (fu.on_treatment_at_cutoff == 0)).sum())
    adm = int(((fu.cycles_completed < c) & (fu.on_treatment_at_cutoff == 1)).sum())
    scanned = int((tr.after_cycles == c).sum())
    lo, hi = su.clopper_pearson(conf, N)
    rows.append(dict(cycles=c, onset_cumulative=ons, confirmed_cumulative=conf, pct_of_33=100 * conf / N,
                     lo=100 * lo, hi=100 * hi, confirmed_alternative=int((alt.confirmed_cycles <= c).sum()), completed_cycle=reached, stopped_before=off,
                     censored_by_cutoff=adm, scan_available=scanned,
                     reached_without_scan=max(reached - scanned, 0)))
timing = pd.DataFrame(rows)
save(timing, "adult_nci_confirmed_response_by_cycle.csv", 2)

on = pd.read_csv(REP / "onset_reported.csv")[["cohort", "after_cycles", "n_onset", "n_responders", "n_analysed"]]
ttr = pd.read_csv(REP / "komet_ttr_final.csv")
cum = np.round((1 - ttr.response_free_pct / 100) * ttr.n_responders).astype(int).tolist()   # 8, 10, 14, 16, 17
# months map to the nearest scheduled scan (cycle 4 = 3.7, 8 = 7.4, 12 = 11.0, 16 = 14.7, 20 = 18.4 months)
kom = pd.DataFrame(dict(cohort="KOMET", after_cycles=[4, 8, 12, 16, 20],
                        n_onset=[cum[0], cum[1] - cum[0], cum[2] - cum[1], cum[3] - cum[2], cum[4] - cum[3]],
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

h_ = pd.read_csv(REP / "confirmed_by_cycle.csv")
ci = [su.clopper_pearson(x, n) for x, n in zip(h_.x, h_.n)]
h_["pct"], h_["lo"], h_["hi"] = 100 * h_.x / h_.n, [100 * c[0] for c in ci], [100 * c[1] for c in ci]
save(h_[["study", "population", "reader", "cycles", "x", "n", "pct", "lo", "hi", "basis"]], "confirmed_by_cycle.csv", 2)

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
for lab, a in (("SPRINT first central review vs KOMET all selumetinib-treated", (22, 50, 29, 137)), ("KOMET Asia vs outside Asia, selumetinib", (9, 18, 5, 53))):
    lo, hi = su.miettinen_nurminen(*a)
    rows.append(dict(comparison=lab, x1=a[0], n1=a[1], x2=a[2], n2=a[3], diff_pp=100 * (a[0] / a[1] - a[2] / a[3]), lo=100 * lo, hi=100 * hi))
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

# ---------------------------------------------------------------- 5. predictions for KOMET at common cycles
# Priors: Dirichlet(0.5, ...) on the SPRINT paired table; Beta(0.5, 0.5) on each response proportion; all independent.
# predicted rate = adult rate at cycle c x reader ratio                                   (ratio model)
#                = p x P(central | NCI responder) + (1 - p) x P(central | NCI nonresponder) (conditional model)
# ReNeu version  = SPRINT central rate x (ReNeu adult rate at cycle c / ReNeu child rate at cycle 24)
# posterior predictive count = Binomial(71, predicted rate); probability reported is P(count <= observed)
R = (D[:, 0] + D[:, 2]) / (D[:, 0] + D[:, 1])
sens, fpos = D[:, 0] / (D[:, 0] + D[:, 1]), D[:, 2] / (D[:, 2] + D[:, 3])
obs = {12: 10, 16: 14, 24: 17, "data cutoff": 17}
nci_x = {12: 10, 16: 13, 24: 17, "data cutoff": 21}
ren_x = {12: 13, 16: 17, 24: 24}
beta = lambda x, n: rng.beta(x + 0.5, n - x + 0.5, DRAWS)
child = beta(29, 56)
rows = []


def add(source, cyc, model, est, pred):
    pred = np.clip(pred, 0, 1)
    y = rng.binomial(71, pred)
    rows.append(dict(source=source, cycles=cyc, model=model, predicted_pct=100 * est, lo=100 * q(pred)[0], hi=100 * q(pred)[1],
                     observed=obs[cyc], observed_pct=100 * obs[cyc] / 71, prob_at_or_below_observed=float((y <= obs[cyc]).mean())))


for cyc, x in nci_x.items():
    p = beta(x, 33)
    add("NCI adult trial", cyc, "ratio", x / 33 * 22 / 33, p * R)
    add("NCI adult trial", cyc, "conditional", x / 33 * 21 / 33 + (1 - x / 33) / 17, p * sens + (1 - p) * fpos)
p = beta(9, 33)
add("NCI adult trial, participant 29 alternative", 12, "ratio", 9 / 33 * 22 / 33, p * R)
for cyc, x in ren_x.items():
    add("ReNeu adults", cyc, "ratio", 22 / 50 * (x / 58) / (29 / 56), (D[:, 0] + D[:, 2]) * beta(x, 58) / child)
pred = pd.DataFrame(rows)
save(pred, "transported_predictions.csv")

base = 21 / 33
grid = pd.DataFrame([dict(reader_ratio=r, early_share=w, predicted_pct=100 * base * r * w)
                     for r in np.round(np.arange(0.40, 1.001, 0.05), 2) for w in np.round(np.arange(0.40, 1.001, 0.05), 2)])
save(grid, "sensitivity_grid.csv")
tip = pd.DataFrame([
    dict(target="KOMET primary 14/71", held="early share 13/21", solved="reader ratio", value=14 / 71 / (13 / 33)),
    dict(target="KOMET primary 14/71", held="reader ratio 22/33", solved="early share", value=14 / 71 / (base * 22 / 33)),
    dict(target="KOMET cycle 12, 10/71", held="NCI adult trial 10/33", solved="reader ratio", value=10 / 71 / (10 / 33)),
    dict(target="KOMET cycle 24, 17/71", held="NCI adult trial 17/33", solved="reader ratio", value=17 / 71 / (17 / 33)),
    dict(target="KOMET final 17/71", held="NCI adult trial at data cutoff 21/33", solved="reader ratio", value=17 / 71 / base)])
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
rr_ = (thr.selumetinib / 71) / (thr.placebo / 74).where(thr.placebo > 0)
se_ = np.sqrt(1 / thr.selumetinib - 1 / 71 + 1 / thr.placebo.where(thr.placebo > 0) - 1 / 74)
thr["rel_risk"], thr["rr_lo"], thr["rr_hi"] = rr_, rr_ * np.exp(-su.Z * se_), rr_ * np.exp(su.Z * se_)
dig_s = pd.read_csv(DIG / "komet_waterfall_lancet_vector.csv").best_pct_change
dig_p = pd.read_csv(DIG / "komet_waterfall_ema_raster.csv").query("arm != 'selumetinib'").best_pct_change
thr["sel_digitised"], thr["pbo_digitised"] = [int((dig_s <= -t).sum()) for t in T], [int((dig_p <= -t).sum()) for t in T]
lo, hi = su.miettinen_nurminen(28, 71, 10, 74)
save(pd.DataFrame([dict(band="reduction of 10% to less than 20%", selumetinib=int(xs[1] - xs[3]), placebo=int(xp[1] - xp[3]),
                        diff_pp=100 * (28 / 71 - 10 / 74), lo=100 * lo, hi=100 * hi)]), "komet_band_10_to_20.csv", 2)
assert (xs[1] - xs[3], xp[1] - xp[3]) == (28, 10)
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

# ---------------------------------------------------------------- 7b. participants without a scan
TOTAL = {"ReNeu adults": 58, "ReNeu children": 56, "KOMET selumetinib": 71, "KOMET placebo": 74, "SPRINT": 50}
rows, tips = [], []


def full(g, assumed):
    n, N_ = g.n, TOTAL[g.cohort]
    return (n * g["mean"] + (N_ - n) * assumed) / N_


for a_, b_ in (("ReNeu adults", "KOMET selumetinib"), ("SPRINT", "KOMET selumetinib"), ("KOMET selumetinib", "KOMET placebo")):
    for c in (4, 8, 12, 16, 20, 24):
        A, Bv = v[(v.cohort == a_) & (v.after_cycles == c)], v[(v.cohort == b_) & (v.after_cycles == c)]
        if not (len(A) and len(Bv)):
            continue
        A, Bv = A.iloc[0], Bv.iloc[0]
        for lab, fa, fb in (("same as scanned", A["mean"], Bv["mean"]), ("half the change of scanned", A["mean"] / 2, Bv["mean"] / 2),
                            ("no change", 0, 0), ("20% growth", 20, 20),
                            ("first group no change, second same as scanned", 0, Bv["mean"]),
                            ("first group same as scanned, second no change", A["mean"], 0)):
            ma, mb = full(A, fa), full(Bv, fb)
            rows.append(dict(a=a_, b=b_, after_cycles=c, unscanned_a=TOTAL[a_] - A.n, unscanned_b=TOTAL[b_] - Bv.n, assumption=lab,
                             mean_a=ma, mean_b=mb, diff=ma - mb))
        for lab, fb in (("same as scanned", Bv["mean"]), ("no change", 0)):
            mb, N_ = full(Bv, fb), TOTAL[a_]
            tips.append(dict(a=a_, b=b_, after_cycles=c, assumption_for_b=lab, mean_a_unscanned_for_no_difference=(N_ * mb - A.n * A["mean"]) / (N_ - A.n)))
save(pd.DataFrame(rows), "missing_scan_sensitivity.csv", 2)
save(pd.DataFrame(tips), "missing_scan_tipping.csv", 2)
save(pd.read_csv(REP / "volume_mixed_models.csv").assign(lo=lambda d: d.ls_mean - su.Z * d.se, hi=lambda d: d.ls_mean + su.Z * d.se)
     .drop(columns="source"), "volume_mixed_models.csv", 2)

# ---------------------------------------------------------------- 7c. KOMET by region and in the crossover group
g = pd.read_csv(REP / "komet_region.csv").drop(columns="source")
s_ = g[g.region != "Asia"].sum(numeric_only=True)
g = pd.concat([g, pd.DataFrame([dict(region="outside Asia", **s_.astype(int))])], ignore_index=True)
for arm in ("sel", "pbo"):
    ci = [su.clopper_pearson(int(x), int(n)) for x, n in zip(g["x_" + arm], g["n_" + arm])]
    g["pct_" + arm], g["lo_" + arm], g["hi_" + arm] = 100 * g["x_" + arm] / g["n_" + arm], [100 * c[0] for c in ci], [100 * c[1] for c in ci]
d_ = [su.miettinen_nurminen(int(r.x_sel), int(r.n_sel), int(r.x_pbo), int(r.n_pbo)) for r in g.itertuples()]
g["diff_pp"], g["diff_lo"], g["diff_hi"] = g.pct_sel - g.pct_pbo, [100 * d[0] for d in d_], [100 * d[1] for d in d_]
save(g, "komet_region.csv", 2)
x_ = pd.read_csv(REP / "komet_extended_cohort.csv")
xc, nc = int(x_.x[1] - x_.x[0]), int(x_.n[1] - x_.n[0])
rows = [dict(group=l, x=x, n=n, pct=100 * x / n, lo=100 * su.clopper_pearson(x, n)[0], hi=100 * su.clopper_pearson(x, n)[1])
        for l, x, n in (("randomised to selumetinib", 17, 71), ("crossed over from placebo", xc, nc), ("all treated with selumetinib", 29, 137))]
save(pd.DataFrame(rows), "komet_crossover.csv", 2)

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
