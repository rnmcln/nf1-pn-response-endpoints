# Response assessment in trials of MEK inhibitors for NF1 plexiform neurofibroma

Data and code for a re-analysis of published trials of selumetinib and mirdametinib in plexiform neurofibroma associated with neurofibromatosis type 1 (NF1).

The confirmed response rate was 66% in children (SPRINT) and 20% in adults (KOMET), both treated with selumetinib. The trials differed in who measured the tumours, how long participants were observed, and who was enrolled. The analysis examines how the reader, the observation period, the volume threshold, and missing follow-up scans affect reported efficacy.

## Reproduce

Python 3.12 or later.

    python -m venv .venv && source .venv/bin/activate
    pip install -r requirements.txt
    python scripts/checks.py      # consistency of extracted and published values
    python scripts/analysis.py    # writes results/
    python scripts/figures.py     # writes figures/

The random seed is fixed (20261222). The run takes less than one minute.

## Contents

| Path | Content |
|---|---|
| `data/reported/` | Values copied from articles and regulatory documents, with source and page |
| `data/digitised/` | Values read from published plots |
| `scripts/` | `stats_utils.py` (interval estimators), `analysis.py`, `figures.py`, `checks.py` |
| `results/` | One table per analysis |
| `figures/` | Figures 1 to 5 and S1 as PDF, SVG, EPS, TIFF and PNG |
| `docs/` | Protocol, deviations, search, source list, form for a second extraction |

### Main data files

| File | Content |
|---|---|
| `reported/paired_reads.csv` | SPRINT: response by NCI reader and by two central reviews in the same 50 participants |
| `reported/orr_by_reader.csv` | Confirmed response rates by trial, age group and reader |
| `reported/confirmed_by_cycle.csv` | Confirmed response by cycle 12, 16 and 24, with the basis of each count |
| `reported/endpoint_definitions.csv` | Response, confirmation and follow-up rules by trial |
| `reported/komet_region.csv`, `reported/komet_extended_cohort.csv` | KOMET response by region and after crossover |
| `reported/volume_mixed_models.csv` | Model-based volume change from the German dossiers |
| `reported/onset_reported.csv`, `reported/komet_ttr_final.csv` | Onset of confirmed response by cycle or month |
| `reported/adult_nci_response_timing.csv` | NCI adult trial: onset and confirmation for the 21 responders |
| `reported/best_change_histograms.csv` | Best volume change in 5-point bins |
| `reported/volume_by_visit.csv` | Mean, SD and median volume change by visit |
| `reported/trial_characteristics.csv` | Baseline characteristics and conduct |
| `digitised/adult_nci_trajectories.csv` | Serial volume change for 31 participants |

## Conventions

- Volume change is a percentage of baseline; negative values are reductions.
- `after_cycles` is the number of completed 28-day cycles at the scan. A scan "before cycle 13" is coded 12.
- Confirmed response: reduction of at least 20%, present again on the next scan 3 to 6 months later. Onset is the first scan of a response that was later confirmed.
- `NR`: not reported in the sources reviewed.

## Limits of the data

Values read from plots carry reading error of about 0.5 percentage points. In `adult_nci_response_timing.csv`, participant 29 has conflicting published plots; the text of the article was followed and the alternative is noted in the file. ReNeu counts in `reneu_cycle12_depth_from_figure.csv` are approximate because markers overlap. The sensitivity analysis for participants without scans uses assumed values; it does not estimate their true volume change. `docs/second_reader_form.csv` supports an independent second extraction.

## Responsibility

Study selection, data extraction and analysis: Aaron Lawson McLean.

## Licence

Code: MIT. Data, results and figures: CC BY 4.0. Source documents are not redistributed; see `docs/sources.md`.
