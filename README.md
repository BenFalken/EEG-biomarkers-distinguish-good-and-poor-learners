# Spectral Correlates of Encoding Distinguish Good From Poor Learners

Analysis code for the manuscript (*Neuropsychology*, under review). It uses scalp EEG recorded while 98
participants studied word lists in PEERS Experiment 4 (ltpFR2). Raw EEG is on OpenNeuro,
[ds004395](https://openneuro.org/datasets/ds004395). The code tests whether spectral power at encoding
predicts later recall (the subsequent memory effect, SME) and whether this differs between good and poor learners.

This tutorial goes from a fresh clone to the paper's statistics and figures.

---

## 1. Get the code and install dependencies

You need Python ≥ 3.11 and R ≥ 4.3.

```bash
git clone https://github.com/BenFalken/EEG-biomarkers-distinguish-good-and-poor-learners.git
cd EEG-biomarkers-distinguish-good-and-poor-learners

python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

Rscript -e 'install.packages(c("lme4", "lmerTest", "dplyr", "readr", "jsonlite"))'
```

## 2. Make the figures (about one minute, no data needed)

The statistics behind Figures 2–4 are saved in `data/r_statistics/`, so the figures can be drawn straight away:

```bash
python run_all.py --stages figures
```

This writes `figures/Figure_2`, `Figure_3` and `Figure_4`, each as `.png`, `.pdf` and a 600-dpi `.tif`.

| Figure | Shows | Drawn from |
|---|---|---|
| 2 | Group-level SME (t) for 8 regions × 48 frequencies, 2–128 Hz | `sme_grouplevel_adj_tstat.json` |
| 3 | Participant-level SME by recall-accuracy quartile | `sme_quartile_data.json` |
| 4 | Correlation of power variability with recall | `sme_deviation_barplot_data.csv` |

## 3. Get the input data

The full analysis starts from one trial-level spectral power table. It has one row per encoding event, and its
columns are participant, session, list, serial position and recall outcome, plus z-scored log power for 8 regions
of interest × 48 log-spaced frequencies. The table is built from the ltpFR2 EEG on the Computational Memory Lab
server by the notebooks in [`preprocessing/`](preprocessing/README.md). Lab members can rebuild it there;
anyone else can ask the authors for a copy.

Point the pipeline at it:

```bash
cp config.example.toml config.toml
# then open config.toml and set power_csv to the path of the table
```

`config.toml` is git-ignored, so your local paths are never committed.

## 4. Run the analysis

```bash
python run_all.py
```

The stages run in order. Any subset can be rerun with `--stages`, e.g. `python run_all.py --stages stats report`.

| Stage | What it does | Writes |
|---|---|---|
| `table` | Reads the power table read-only, drops events with no valid power and averages each region × band | `derived/` |
| `stats` | Runs every mixed model and test in `R/analyses.R` (lme4 + lmerTest) | `results/stats_r.json`, `results/figure2_cells.csv` |
| `report` | Collects statistics, event counts and descriptives | `results/results.json` |
| `versions` | Records Python and R package versions | `results/versions.txt` |
| `checks` | Sanity checks (98 participants, frequency grid, input file unchanged); exits non-zero on failure | `results/acceptance_checks.json` |
| `figures` | Figures 2–4 (step 2) | `figures/` |

### How long it takes (Apple M-series laptop, 36 GB RAM)

| Stage | Time | Memory |
|---|---|---|
| `table` | ~5 min | ~12 GB |
| `stats`, main models | 30–60 min | ~8 GB |
| `stats`, Figure 2 grid (384 models) | a few hours with `r_cores = 6` | ~5 GB + ~2 GB per core |
| everything else | < 1 min | < 1 GB |

The Figure 2 grid is cached in `results/cache_fig2/`, so an interrupted run resumes where it stopped. Set
`skip_figure2_grid = true` in `config.toml` to skip it.

## 5. Read the results

`results/results.json` holds every statistic. Each p value is given uncorrected (`p`) and Benjamini–Hochberg
corrected (`p_fdr`), with its correction family (`fdr_family`).

| Key | Analysis |
|---|---|
| `event_accounting`, `descriptives` | Sample: participants, sessions, encoding events, recall rates |
| `stats.A1` | Hemispheric symmetry |
| `stats.A2` | Group-level SMEs: anterior theta (3–5 Hz), posterior alpha (10–12 Hz), posterior gamma (40–128 Hz) |
| `stats.A3` | SME × participant recall rate |
| `stats.A4` | SME by recall-accuracy quartile |
| `stats.A5` | Power variability vs. recall |
| `results/figure2_cells.csv` | t and p for each region × frequency cell |

## Repository layout

```
run_all.py            entry point
config.example.toml   template for config.toml
pipeline/             Python: read the power table, assemble results, draw figures
R/analyses.R          all mixed models and statistical tests
data/                 saved R statistics and the head drawing used by the figures
preprocessing/        lab-server notebooks that build the power table from EEG
requirements.txt      Python dependencies
```
