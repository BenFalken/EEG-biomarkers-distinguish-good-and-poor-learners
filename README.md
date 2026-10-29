# Spectral Correlates of Encoding Distinguish Good From Poor Learners: analysis code

This repository produces every number, test and figure in the manuscript (*Neuropsychology*, under review)
from one input: the trial-level spectral power table `powers_ltpFR2_FULL_FINAL.csv`. It holds one row per
encoding event from PEERS Experiment 4 (ltpFR2; raw data on OpenNeuro, ds004395 v2.0.0) and 8 ROIs ×
48 log-spaced frequencies (2–128 Hz) of z-scored log power. Disagreements between the manuscript, the code that
made the table, and this pipeline are listed in [`DISCREPANCIES.md`](DISCREPANCIES.md).

The input file is **never modified**. It is opened read-only, and its SHA-256 checksum is recorded in
`results/results.json`. The acceptance checks confirm the checksum is unchanged at the end of a run.

## Setup

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
Rscript -e 'install.packages(c("lme4", "lmerTest", "dplyr", "readr", "jsonlite"))'
cp config.example.toml config.toml   # then set power_csv
```

Tested with Python 3.13, R 4.5.1, lme4 1.1-37 and lmerTest 3.1-3. The versions of each run are written to
`results/versions.txt`.

## Run

```bash
python run_all.py                                       # all stages
python run_all.py --stages stats figures report checks  # a subset
```

| Stage | What it does | Output |
|---|---|---|
| `table` | Reads the power CSV; drops events with no valid power; ROI × band means; primary measures; accounting | `derived/trial_primary.csv`, `event_accounting.json`, `session_accounting.csv` |
| `stats` | `R/analyses.R` (lme4 + lmerTest, Satterthwaite df) | `results/stats_r.json`, `figure2_cells.csv`, `a4_a5_participant_level.csv` |
| `figures` | Figures 2–4 | `figures/Figure_{2,3,4}.{pdf,tif}` |
| `report` | Assemble everything | `results/results.json`, `figure_notes.md`, `MANUSCRIPT_UPDATE.md` |
| `versions` | Software versions | `results/versions.txt` |
| `checks` | Acceptance checks (exit code ≠ 0 on failure) | `results/acceptance_checks.json` |

### Runtime and memory (Apple M-series, 14 cores, 36 GB)

| Stage | Time | Memory |
|---|---|---|
| table | ~5 min | ~12 GB |
| stats, A1–A5 | ~30–60 min | ~8 GB |
| stats, Figure 2 grid (384 models) | a few hours with `r_cores = 6`; cached and resumable in `results/cache_fig2/` | ~5 GB + ~2 GB per core |
| figures, report, checks | < 1 min | < 1 GB |

## Outputs → manuscript

| Output | Manuscript |
|---|---|
| `results.json → event_accounting`, `descriptives` | Abstract; Participants; Transparency and Openness (exclusions) |
| `results.json → stats.A1` | Method, Computing the SME (hemispheric symmetry) |
| `results.json → stats.A2`, `stats.A2_session_LRT` | Results, Group-Level SMEs; Method, likelihood-ratio test; Abstract |
| `results.json → stats.A3` | Results, Does the SME Predict Participant-Level Recall?; Abstract |
| `results.json → stats.A4`, `figures/Figure_3.*` | Figure 3 |
| `results.json → stats.A5`, `figures/Figure_4.*` | Results, Post Hoc Analysis; Figure 4; Discussion |
| `results/figure2_cells.csv`, `figures/Figure_2.*` | Figure 2 |
| `results/figure_notes.md` | Figure 2–4 notes |
| `results/versions.txt` | Transparency and Openness (software versions) |
| `results/MANUSCRIPT_UPDATE.md` | Every statistic and placeholder in `main.tex`: old value, new value, source key |

Every p value in `results.json` has `p` (uncorrected), `p_fdr` (Benjamini–Hochberg) and `fdr_family`.
Primary families: A1 (12 symmetry tests), A2 (3 group SMEs), A3 (3 SME × recall-rate interactions),
A5 (3 variability correlations).

Figures are 600-dpi RGB TIFFs (no alpha) plus vector PDFs, 3.25 in (one column) or 6.875 in (two columns) wide,
with no titles inside the image. Figures 3 and 4 are grayscale; Figure 2 uses the original red-blue colour map
(blue = negative t, red = positive t) and needs colour reproduction.

## Layout

```
run_all.py            entry point
config.example.toml   copy to config.toml (git-ignored)
pipeline/             Python: read the power table, figures, report
R/analyses.R          all mixed models and tests
montage/              HydroCel electrode positions (OpenNeuro ds004395, sub-LTP093 ses-0); drawing only
legacy/               the lab-server code that produced the power table; not run (see legacy/README.md)
```
