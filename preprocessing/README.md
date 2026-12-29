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

Run the notebooks from this folder. Everything they generate goes under the repository's `data/` folder
(`../data` from here) and is git-ignored.

## Steps

| # | Notebook | What it does | Writes |
|---|---|---|---|
| 1 | `Generate_Bipolar_Pairings.ipynb` | Reads one HydroCel (LTP093) and one BioSemi (LTP393) recording to get the cap layouts, then computes bipolar channel pairs | `../data/hydrocel_cap_metadata`, `../data/biosemi_cap_metadata`, `HYDROCEL_BIPOLAR_PAIRS` |
| 2 | `Compare_Brain_Maps.ipynb` | Maps BioSemi channels to the nearest HydroCel channels so both caps share one montage | `../data/biosemi_to_hydrocel_mapping` |
| 3 | `generate_data.ipynb` | For each ltpFR2 participant with ≥ 16 sessions: load cleaned EEG for every encoding event, compute Morlet wavelet power (PyWavelets `cmor1.5-1.0`) at 48 log-spaced frequencies (2–128 Hz), then log-transform and z-score within session | `../data/ltpFR2/<subject>/session_<n>` |
| 4 | `generate_sme.ipynb` | Reads step 3's output, averages channels into the 8 regions of interest and joins recall outcomes, serial position, list and participant recall rate into one row per encoding event | `../data/CSVs/<subject>_df.csv`, then `../data/powers_ltpFR2_FULL.csv` |

Steps 1–2 only need to be run once. The files steps 3–4 load from this folder (`HYDROCEL_MONTAGE`, `HYDROCEL_INFO`,
`HYDROCEL_BIPOLAR_PAIRS`, `BIOSEMI_INFO`, `BIOSEMI_TO_HYDROCEL_MAP`) are already committed, so you can start at step 3.
Steps 3–4 take several hours on the cluster.

Supporting modules: `const.py` (experiment, subjects, frequencies, ROIs), `utils.py` (subject and session
selection, montage mapping), `CMLTools.py` (JSON helpers), `imports.py`, `slurm.py` (cluster job settings).

## Referencing

`generate_data.ipynb` replaces each channel's signal with the average voltage difference over its bipolar pairs
in `HYDROCEL_BIPOLAR_PAIRS`, which step 1 builds from each channel's 6 nearest neighbours. BioSemi recordings are first mapped onto HydroCel channels with
`BIOSEMI_TO_HYDROCEL_MAP`. Step 2 writes its mapping as an index array to `../data/biosemi_to_hydrocel_mapping`;
the committed `BIOSEMI_TO_HYDROCEL_MAP` (channel name → channel name) is the version step 3 reads.

When the table is built, set `power_csv` in `config.toml` to its path and follow the main README.
