# Legacy code (not run by the pipeline)

The original lab-server code, kept so the provenance of the analysed power table
(`powers_ltpFR2_FULL_FINAL.csv`) can be traced. It reads the lab's internal server through `cmlreaders` and
cannot run outside it. The analysis pipeline is `run_all.py` at the repository root. `DISCREPANCIES.md`
lists where this code differs from the Method.

- `python/generate_data.ipynb`: EEG → per-channel Morlet power (PyWavelets `cmor1.5-1.0`, 48 log-spaced frequencies from `const.py`)
- `python/generate_sme.ipynb`: per-session power → the trial-level CSV
- `python/SME_Figure.ipynb`: the previous Figures 2 and 3
- `python/Compare_Brain_Maps.ipynb`, `python/Generate_Bipolar_Pairings.ipynb`, `python/BIOSEMI_TO_HYDROCEL_MAP`: montage helpers
- `r_scripts/`: the previous mixed models (they must be run in one R session, in order: `group_sme.r`,
  `group_sme_consolidated_bands.r`, `group_sme_trait_level_stats.r`, `group_sme_pearson_correlation.r`)

Internal file paths are read from the `CML_PROTOCOLS_ROOT` environment variable. Notebook outputs were cleared.
The ltpFR (PEERS 1–3) code paths were removed.
