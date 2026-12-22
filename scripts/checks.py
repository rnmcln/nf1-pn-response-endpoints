"""Consistency checks between extracted, digitised and published values. Exits with an error if any fails."""
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
rep, dig = R / "data/reported", R / "data/digitised"
fails = 0


def check(label, ok):
    global fails
    fails += not ok
    print("pass" if ok else "FAIL", "-", label)


p = pd.read_csv(rep / "paired_reads.csv")
check("paired tables sum to 50", bool((p.both + p.read1_only + p.read2_only + p.neither == 50).all()))
check("SPRINT margins 33, 22, 20", [p.both[0] + p.read1_only[0], p.both[0] + p.read2_only[0], p.both[2] + p.read2_only[2]] == [33, 22, 20])
t = pd.read_csv(rep / "adult_nci_response_timing.csv")
check("NCI adult trial: 21 responses, median onset 12, range 4 to 54", len(t) == 21 and t.onset_cycles.median() == 12 and t.onset_cycles.min() == 4 and t.onset_cycles.max() == 54)
alt = t.onset_cycles.where(t.participant != 29, 12)
check("same median and range under the alternative reading of participant 29", alt.median() == 12 and alt.min() == 4 and alt.max() == 54)
f = pd.read_csv(dig / "adult_nci_followup.csv")
check("NCI adult trial: median 28 completed cycles, 19 of 33 on treatment", f.cycles_completed.median() == 28 and f.on_treatment_at_cutoff.sum() == 19)
tr = pd.read_csv(dig / "adult_nci_trajectories.csv")
w = pd.read_csv(dig / "adultp2_waterfall_raster.csv").set_index("participant").best_pct_change
d = (tr.groupby("participant")["pct_change"].min() - w).dropna()
check(f"spider and waterfall plots agree on best change within 1.5 points (max {d.abs().max():.2f})", bool(d.abs().max() < 1.5))
m = tr.merge(t, on="participant")
on = m[m.after_cycles == m.onset_cycles].set_index("participant")["pct_change"]
check("reduction of about 20% or more at every onset scan except participant 29", bool((on.drop(29) <= -19.5).all()))
k = pd.read_csv(rep / "komet_ttr_final.csv")
n = (1 - k.response_free_pct / 100) * k.n_responders
check("KOMET time-to-response percentages are whole participants of 17", bool(np.allclose(n, n.round(), atol=0.01)))
s = pd.read_csv(dig / "komet_swimmer_lancet_vector.csv")
s = s[s.best_response_category == "confirmed_response"].onset_response_months.dropna()
check(f"KOMET swimmer plot shows 14 or more confirmed responses (n = {len(s)})", len(s) >= 14)
o = pd.read_csv(rep / "onset_reported.csv")
r = pd.read_csv(dig / "reneu_swimmer_vector.csv").dropna(subset=["onset_confirmed_PR_day"])
r = r[r.best_confirmed_response_treatment_phase.str.contains("PR", na=False)]
for c, lab in (("child", "ReNeu children"), ("adult", "ReNeu adults")):
    days = r[r.cohort.str.startswith(c)].onset_confirmed_PR_day
    dug = int((days <= 12 * 28 + 28).sum())
    rp = int(o[(o.cohort == lab) & (o.after_cycles <= 12)].n_onset.sum())
    check(f"{lab}: onset by cycle 12, swimmer plot {dug} and published table {rp}", abs(dug - rp) <= 1)
h = pd.read_csv(rep / "best_change_histograms.csv")
sums = h.groupby(["cohort", "assessor", "period"])["count"].sum().tolist()
check(f"histogram counts {sums}", sorted(sums) == [48, 48, 65, 65, 65, 71])
q = pd.read_csv(rep / "search_pubmed_screening.csv")
check("82 screened records, 8 trials included", len(q) == 82 and (q.decision == "included").sum() == 8)
nf = pd.read_csv(rep / "nf106_patient_volumes.csv")
check("NF106: 19 participants", len(nf) == 19)
raise SystemExit(1 if fails else 0)
