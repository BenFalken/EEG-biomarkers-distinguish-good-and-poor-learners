# Discrepancies between the manuscript, the legacy code, and the reproducible pipeline

Manuscript = `main.tex` as of 2026-10-28. Analysed data = `powers_ltpFR2_FULL_FINAL.csv` (the only trial-level power
table still available; its checksum is in `results/results.json → input.sha256`), used exactly as it is.
Legacy code = `legacy/`. New pipeline = `run_all.py`, `pipeline/`, `R/analyses.R`.

Where the Method and the code disagree, the pipeline follows the Method wherever the data file allows it, and lists
the disagreement here. Items marked **Decision** need an author choice. The current values of every statistic are in
`results/results.json`, with old vs. new side by side in `results/MANUSCRIPT_UPDATE.md`.

## A. The analysed data file

| ID | Topic | Manuscript | What the data file / legacy code shows | Consequence |
|---|---|---|---|---|
| D-01 | Frequencies | "3–128 Hz … every 1 Hz in 3–12 Hz, every 4 Hz in 40–128 Hz … 33 frequencies" (said twice) | The file has **48 log-spaced frequencies, 2–128 Hz** (`np.logspace(1, 7, 48, base=2)`, as in `legacy/python/const.py`). With the paper's band limits, theta 3–5 Hz has **6** grid frequencies, alpha 10–12 Hz **2**, and gamma 40–128 Hz **14**. | Rewrite the frequency sentences in the Method. The previous statistics came from a different table with 34 frequencies that is no longer available, so **every model statistic changes** (see `MANUSCRIPT_UPDATE.md`). |
| D-02 | Wavelet | "Morlet (wave number = 6), implemented in Python using the SciPy package" | The committed code for this grid (`generate_data.ipynb`) uses PyWavelets `cmor1.5-1.0`, which equals a Morlet with ≈5.4 cycles. It takes `abs(coef)`, i.e. amplitude; z-scoring makes amplitude vs. power immaterial. | **Decision:** confirm what produced the file and describe that (likely "complex Morlet wavelets (PyWavelets, bandwidth 1.5, ≈5.4 cycles)"). |
| D-03 | Referencing | Common average over good channels | `generate_data.ipynb` as committed replaces each channel with the mean of bipolar differences to its 6 nearest neighbours. `generate_sme.ipynb` reads `data_final_MONOPOLAR/`, which no committed code writes. | **Decision:** the authors must state which reference the file used. The repository cannot determine it. |
| D-04 | Filtering and bad channels | 0.1-Hz high-pass, 58–62-Hz notch, log-variance/Hurst rule | The legacy code loads `cmlreaders … clean=True` (pre-cleaned files on the lab server). The cleaning itself is not in the repository. | Keep the description only if it matches what `clean=True` did. Say so in the Method or the code README. |
| D-05 | Data availability | "All raw and preprocessed data are publicly available on OpenNeuro" | OpenNeuro ds004395 has raw data only. The analysed table exists only as this local file. | **Deposit `powers_ltpFR2_FULL_FINAL.csv`** (e.g. OSF/Zenodo, with its SHA-256) and cite it. Without it the analyses cannot be reproduced. |
| D-06 | Rows without power | – | Some events have NaN for every power column; these come from sessions or events whose EEG could not be processed. `results.json → event_accounting` gives exact counts. | These events are excluded. Report the count in Transparency and Openness. |
| D-07 | Recall label on NaN rows | – | `generate_sme.ipynb` marks an event Recalled only if its power has no NaN. Every all-NaN row is therefore written as Recalled = False, including words that were recalled. | Confirmed in this file: all 45,197 all-NaN rows have Recalled = False. Harmless for the models, because all-NaN rows are excluded first. It matters for any recall rate computed over all rows, which the legacy R code did (`mean(Recalled == TRUE)`). |
| D-08 | Participant recall rate | "MeanParticipantRecallRate" | The legacy R code mean-centred a rate computed over all CSV rows (biased by D-07). The file also has `Subject_Recall`, the mean of each participant's session recall proportions computed from the behavioural events of all their sessions. | Uses `Subject_Recall`, uncentred, so β is on the raw-proportion scale. It is the file's own measure of "recall across all encoding events" and is unaffected by EEG dropouts. Centring changes the Recalled main effect, not the interaction β. Alternative (`recall_rate_source = "analyzed_events"`) available in `config.toml`. |

## A2. Where the submitted numbers came from

Traced from the authors' local analysis folder (`LMEs ltpFR2/`, not in this repository) on 2026-10-28.

| Manuscript result | Produced by | Input file | Band definitions | Notes |
|---|---|---|---|---|
| Group-level SMEs (β = 0.031, −0.0665, −0.0002; F = 1022.81, 2455.49, 0.03) | `group_smes_final_2D_consolidated.r`, output `sme_consolidated_results.json` (2026-04-03; rows AI_Theta, PS_Alpha, PS_Gamma) | `powers_ltpFR2_FULL.csv`: 34 linear frequencies (2–12 Hz in 1-Hz steps, 40–128 Hz in 4-Hz steps) | theta 3,4,5; **alpha 8,9,10**; gamma 40–128 in 4-Hz steps (23 frequencies) | The alpha numbers in the paper use 8–10 Hz, not the 10–12 Hz stated in the Method. |
| Variability correlations (r = −.112, −.148, −.223) | `pearson_test_consolidated.r`, output `consolidated_subject_deviation_corr_results_NEW_ALPHA.json` (2026-07-14) | `powers_ltpFR2_FULL.csv` | theta 3,4,5; alpha 10,11,12; gamma 40–128 in 4-Hz steps | Recall rate = mean(Recalled) over all rows; model without Recalled; p uncorrected. |
| Figure 4 alpha bar (r = −.075) | `graph_it_paper.py` reading `sme_deviation_barplot_data.csv` (2026-07-06) | `powers_ltpFR2_FULL.csv` | alpha 8,9,10 | Made before the alpha band was changed to 10–12 Hz; never regenerated. |
| SME × recall-rate interactions (β = −0.1235, 0.0857, −0.0499) | No surviving output contains these values | – | – | Probably an earlier run of `group_sme_final_2D_consolidated_NEW_TRAIT.r` whose output was overwritten. |

`powers_ltpFR2_FULL.csv` no longer exists on this computer. The same folder's `R_output/` (2026-07-18/19) holds runs on
`powers_ltpFR2_FULL_FINAL.csv`, and they match this pipeline: group-level β = 0.0333, −0.0604, −0.0011 (F = 1012.11,
1783.83, 0.76); variability r = −.120, −.159, −.192 with the legacy recall rate. Those runs were never copied into the
manuscript.

## B. Sample description

| ID | Topic | Manuscript | Data | Action |
|---|---|---|---|---|
| D-09 | Sessions | "Each participant completed 24 sessions" (abstract, Participants) | Inclusion was ≥ 16 sessions (`thresh=16`). The file has fewer than 24 sessions for many participants: 12–24 sessions present per participant, 11–24 with usable EEG (M = 22.3; 35 of 98 have all 24). So the file also contains participants below the stated 16-session threshold, presumably because sessions without EEG were never written to it. | Say "16–24 sessions (M = …)". |
| D-10 | Demographics | 52 F / 46 M; 18–30 years, M = 21.45, SD = 3.06; right-handed | Not in the analysed file. The public `participants.tsv` is incomplete for these 98 (sex missing for 39, age for 34) and lists one participant (LTP303) as 17. | **Decision:** source these figures or soften the wording. |
| D-11 | Sample size statement | "includes all 98 participants who completed PEERS Experiment 4" | 127 people have ltpFR2 data; 98 met the ≥ 16-session rule | Say so. |
| D-12 | Event count | "over 1.3 million encoding events" | See `event_accounting.n_events_retained` | Use the exact number. |

## C. Statistics

| ID | Topic | Manuscript | Legacy code | Pipeline |
|---|---|---|---|---|
| D-13 | Hemispheric symmetry | "All **twenty-four** ROI-frequency pairs … p ≥ .494" | 4 pairs × 3 bands = **12** tests. Power is z-scored within each session for every channel, so each ROI's mean is ~0 by construction. In this file the largest per-participant mean L−R difference is 9.2e-5 z units (nonzero only because of the 14,707 partially-NaN rows); the tests run on near-zero noise (min p = .157 uncorrected, .933 FDR). | Implemented as written (author decision). `stats.A1.max_abs_mean_diff` shows the degeneracy. **Decision:** reword. Mean-power differences cannot test symmetry after within-session z-scoring. |
| D-14 | Mixed alpha definitions | Group alpha β = −0.0665, F(1, 55692) = 2455.49 | That number comes from an April 2026 run with a different alpha definition. The paper's A3/A5 alpha numbers come from a later run. | One definition (10–12 Hz) throughout. |
| D-15 | FDR | "All p values reported below were FDR corrected"; "Following FDR correction … significant within the gamma band" | No legacy model script applied FDR. The reported p values were uncorrected. | BH-FDR within the 4 confirmed families (A1 12, A2 3, A3 3, A5 3). Uncorrected and FDR p are both reported for every test. Secondary families (session LRTs, A3 main effects, the 384 Figure 2 cells) are labelled. |
| D-16 | Session LRT | "adding a random intercept for session did not improve model fit … all χ²(1) = 0, p = 1.000" | Legacy `(1 \| Session)` uses session **number**, crossed across participants. χ² = 0 is guaranteed because within-session z-scoring makes every session mean 0. | Both codings are reported: `(1 \| Session)` and `(1 \| Participant:Session)`. Suggest explaining that the result is by construction, and write p > .999 (APA). |
| D-17 | Session-level model | "session- or participant-level recall averages" | No session-level model is reported | Delete "session- or". |
| D-18 | Reporting | Only lme4 named; "β ± x" | F tests use lmerTest/Satterthwaite | Name lmerTest/Satterthwaite in the Method. Report β, SE and 95% CI. |
| D-19 | Convergence | Not reported | Not saved | Stored in `stats.*.diagnostics`. |
| D-20 | Legacy R scripts not runnable | – | `group_sme.r` uses `df` before reading it. The scripts share workspace objects. The quartile and asymmetry scripts were never committed. | Replaced by `R/analyses.R`. |

## D. Figures

| ID | Figure | Problem in the submitted version | New version |
|---|---|---|---|
| D-21 | Figure 2 | Colour scale clipped at ±5, saturating most cells. Colour bar has no label. Title inside the image. Head-model panel was a static image. The figure's grid matched this file, but the statistics in the text came from the 34-frequency table. | Same data as the statistics. Symmetric limits at max \|t\| (nothing clipped). "t" colour bar. Red-blue map kept (RdBu_r, author choice); it needs colour reproduction, because both extremes are dark in grayscale. The 3 analysed ROI × band cells are outlined. Electrode panel drawn by code. No title. Computation in `results/figure_notes.md`. |
| D-22 | Figure 3 | Caption: random intercepts subtracted, per-participant t, averaged per quartile. The figure was actually made by an uncommitted script from an older March 2026 table: random-slope BLUPs, then a t test across participants within each quartile. No error bars; "Subject-Level"; title inside the image. | Built as the caption describes. Per participant: Welch two-sample t test of adjusted power, recalled vs. not recalled. Quartile means with **95% CI**; dotted OLS line; "Participant-level"; no title. Caption: change "one-sample t test … against zero" to "two-sample (Welch) t test of recalled vs. not-recalled adjusted power". |
| D-23 | Figure 4 | Plotted a stale alpha r (−.075) that disagrees with the text (−.148). Error bars labelled "SEM" are √((1−r²)/(n−2)). Stars use uncorrected p. Title says variability "predicts" recall. | Fisher-z 95% CI error bars. Stars from BH-FDR p. No title. Caption: "error bars denote 95% confidence intervals". |
| D-24 | All | PNG only, no print size | TIFF 600 dpi RGB without alpha, plus vector PDF. 3.25 in (Figure 4) or 6.875 in (Figures 2 and 3) wide. |

## E. Repository hygiene

| ID | Change |
|---|---|
| D-25 | Notebook outputs (username, `rhino2.psych.upenn.edu`, `/home1/...`) cleared. Internal paths read from `CML_PROTOCOLS_ROOT`. |
| D-26 | ltpFR (PEERS 1–3) code deleted (author decision). |
| D-27 | The pipeline needs only the power CSV. No lab server, OpenNeuro download or raw EEG is used. |
