# Study protocol, version 0.1 (10 May 2026)

This is the scientific content of the draft protocol, reproduced so that the reported analysis can be compared with the plan. Administrative sections (timeline, authorship, funding) are omitted. The protocol was not registered. All changes are listed in `deviations.md`.

## Objectives

Primary: to quantify, using public trial outputs and regulatory documents, the proportion of the SPRINT-KOMET difference in overall response rate attributable to (a) endpoint definition, (b) trial design and follow-up, (c) baseline tumour growth rate, and (d) residual age or biological effects.

Secondary:

1. Sensitivity of cross-trial response rates to the volumetric threshold (10%, 15%, 20%, 25%, 30%).
2. Reconstructed time-to-progression data from published Kaplan-Meier curves and a hazard ratio across age groups.
3. Concordance between volumetric response and patient-reported response.

Hypotheses:

- H1. Applying SPRINT's confirmation rule to KOMET narrows the difference by at least 10 percentage points.
- H2. The difference varies by at least 15 percentage points across thresholds of 10% to 30%.
- H3. Reconstructed data give a consistent hazard ratio for progression across age groups after adjustment for age and baseline growth.
- H4. Volumetric response shows imperfect concordance with patient-reported response (kappa below 0.60).

## Planned sources

Primary publications and supplements for SPRINT, the NCI adult trial and KOMET; FDA and EMA assessment documents; ClinicalTrials.gov results. ReNeu was planned as one sensitivity analysis.

## Planned methods

- Two independent reviewers for extraction, with kappa and ICC.
- Kaplan-Meier digitisation, twice at least one week apart, and reconstruction with the Guyot algorithm.
- Waterfall plot reconstruction.
- Response rates over a grid of thresholds, confirmation rules and time windows.
- Stepwise decomposition of the difference with bootstrap intervals.
- Stratified Cox model of reconstructed progression data; restricted mean survival time.
- Concordance between volumetric and patient-reported response by threshold.
