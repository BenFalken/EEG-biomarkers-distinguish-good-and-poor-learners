# Preprocessing: raw EEG → trial-level power table

These notebooks build the power table that `run_all.py` analyses (`data/powers_ltpFR2_FULL.csv`). They run
only on the Computational Memory Lab server (rhino), because they read EEG through the lab's `cmlreaders`,
`ptsa` and `cmldask` packages and submit jobs to its SLURM cluster.

## Before you start

```bash
ssh <user>@rhino2.psych.upenn.edu            # Penn VPN required off campus
export CML_PROTOCOLS_ROOT=/protocols         # root of the lab's data tree
cd EEG-biomarkers-distinguish-good-and-poor-learners/preprocessing
```

Run the notebooks from this folder. They read and write relative paths (`../data`, `../data_final`).

## Steps

| # | Notebook | What it does | Writes |
|---|---|---|---|
| 1 | `Generate_Bipolar_Pairings.ipynb` | Reads one HydroCel (LTP093) and one BioSemi (LTP393) recording to get the cap layouts, then computes bipolar channel pairs | `../data/hydrocel_cap_metadata`, `../data/biosemi_cap_metadata`, `../data/bipolar_pairs` |
| 2 | `Compare_Brain_Maps.ipynb` | Maps BioSemi channels to the nearest HydroCel channels so both caps share one montage | `../data/biosemi_to_hydrocel_mapping` |
| 3 | `generate_data.ipynb` | For each ltpFR2 participant with ≥ 16 sessions: load cleaned EEG for every encoding event, compute Morlet wavelet power (PyWavelets `cmor1.5-1.0`) at 48 log-spaced frequencies (2–128 Hz), then log-transform and z-score within session | `../data_final/ltpFR2/<subject>/session_<n>` |
| 4 | `generate_sme.ipynb` | Averages channels into the 8 regions of interest and joins recall outcomes, serial position, list and participant recall rate into one row per encoding event | `../data/powers_ltpFR2_FULL.csv` |

Steps 1–2 only need to be run once. The files steps 3–4 load from this folder (`HYDROCEL_MONTAGE`, `HYDROCEL_INFO`,
`HYDROCEL_BIPOLAR_PAIRS`, `BIOSEMI_INFO`, `BIOSEMI_TO_HYDROCEL_MAP`) are already committed, so you can start at step 3.
Steps 3–4 take several hours on the cluster.

Supporting modules: `const.py` (experiment, subjects, frequencies, ROIs), `utils.py` (subject and session
selection, montage mapping), `CMLTools.py` (JSON helpers), `imports.py`, `slurm.py` (cluster job settings).

## Known gap

`generate_data.ipynb` writes to `../data_final/` and re-references each channel to the mean of its bipolar
neighbours. `generate_sme.ipynb` reads `../data_final_MONOPOLAR/`, which no notebook here writes. The monopolar
variant of step 3 used for the paper is not in this repository. Before running step 4, either
recover that version from the lab server or point `generate_sme.ipynb` at `../data_final/`.

When the table is built, set `power_csv` in `config.toml` to its path and follow the main README.
