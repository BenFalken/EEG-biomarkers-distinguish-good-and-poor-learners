"""Write results/MANUSCRIPT_UPDATE.md: every statistic and placeholder in main.tex, its current text,
the value this pipeline produced, and the results.json key it came from."""
from .report import MEASURE_LABELS, fmt_p, fmt_r

PENDING = '_pending: run the pipeline_'


def _get(res, path):
    cur = res
    for k in path.split('.'):
        if isinstance(cur, dict) and k in cur:
            cur = cur[k]
        else:
            return None
    return cur


def _num(x, nd):
    return f'{x:.{nd}f}' if x is not None else PENDING


def _model(res, block, m):
    s = _get(res, f'stats.{block}.{m}')
    if not s:
        return PENDING
    return (f'β = {s["beta"]:.4f}, SE = {s["se"]:.4f}, 95% CI [{s["ci95_low"]:.4f}, {s["ci95_high"]:.4f}], '
            f'F(1, {s["df_den"]:.1f}) = {s["F"]:.2f}, {fmt_p(s["p"])}; FDR {fmt_p(s["p_fdr"])}')


def _corr(res, m):
    s = _get(res, f'stats.A5.{m}')
    if not s:
        return PENDING
    return (f'r({s["df"]:.0f}) = {fmt_r(s["r"])}, 95% CI [{fmt_r(s["ci95_low"])}, {fmt_r(s["ci95_high"])}], '
            f'{fmt_p(s["p"])}; FDR {fmt_p(s["p_fdr"])}')


def _lrt(res):
    lrt = _get(res, 'stats.A2_session_LRT')
    if not lrt:
        return PENDING
    return '; '.join(f'{v["measure"]} {v["added_term"]}: χ²({v["df"]:.0f}) = {v["chisq"]:.2f}, {fmt_p(v["p"])}'
                     for v in lrt.values())


def entries(res):
    acc = res.get('event_accounting', {})
    ev = _get(res, 'descriptives.analyzed_events') or {}
    ses = ev.get('sessions_per_participant', {})
    a1 = _get(res, 'stats.A1') or {}
    rec = _get(res, 'descriptives.recall_probability_across_participants') or {}
    bands = res.get('band_frequency_counts', {})
    E = []
    add = lambda loc, old, new, key: E.append((loc, old, new, key))  # noqa: E731

    add('Author note', r'Analysis code is available at \authorinput{link}',
        'Masked: anonymous.4open.science link to this repository (authors create it); final: repository URL + DOI', '-')
    n_ret = acc.get('n_events_retained')
    add('Abstract; Introduction', 'over 1.3 million encoding events',
        (f'{n_ret:,} encoding events analysed ({acc["n_rows_in_file"]:,} rows in the power table, '
         f'{acc["n_rows_all_power_nan_dropped"]:,} without EEG power). Suggested wording: '
         + ('"over 1.3 million"' if n_ret > 1.3e6 else '"more than 1.2 million"' if n_ret > 1.2e6 else f'"{n_ret:,}"'))
        if n_ret else PENDING, 'event_accounting.n_events_retained')
    add('Abstract; Participants', '98 young adults (ages 18--30; 52 female, 46 male); $M = 21.45$, $SD = 3.06$; right-handed',
        f'{acc.get("n_participants_retained")} participants in the power table. Age, sex and handedness are not in the '
        'analysed data; keep only if the authors can source them (see DISCREPANCIES.md D-10)', 'event_accounting')
    add('Abstract; Participants; Experimental Task', 'each completed 24 sessions / Each participant completed 24 sessions',
        (f'{ses.get("n_with_24")} of {acc.get("n_participants_retained")} have EEG for all 24 sessions; '
         f'sessions with EEG per participant M = {_num(ses.get("M"), 2)} (range {ses.get("min")}-{ses.get("max")}); '
         f'{acc.get("n_sessions_with_retained_events")} sessions in total') if ses else PENDING,
        'descriptives.analyzed_events.sessions_per_participant')
    add('Transparency and Openness', 'includes all 98 participants who completed PEERS Experiment 4',
        'State the inclusion rule: participants with >= 16 ltpFR2 sessions (98 of 127 in ds004395)', '-')
    add('Transparency and Openness', r'\authorinput{Data exclusions ...}',
        (f'{acc["n_rows_all_power_nan_dropped"]:,} encoding events had no valid EEG power and were excluded '
         f'({acc["n_sessions_entirely_nan"]} entire sessions); {n_ret:,} events from {acc["n_sessions_with_retained_events"]:,} '
         f'sessions were analysed. Sessions without usable EEG recordings are absent from the power table '
         f'({acc["n_sessions_in_file"]:,} sessions present).') if n_ret else PENDING, 'event_accounting')
    add('Transparency and Openness', r'Python \authorinput{version} with SciPy \authorinput{version} and R \authorinput{version} with lme4 \authorinput{version} and lmerTest \authorinput{version}',
        'see results/versions.txt', 'results/versions.txt')
    add('Transparency and Openness', 'All raw and preprocessed data are publicly available on OpenNeuro',
        'OpenNeuro holds the raw data only. Deposit the analysed trial-level power table (input.sha256 in results.json) '
        'with the code, or the results cannot be reproduced', 'input.sha256')
    add('EEG Preprocessing', 'frequency range of 3--128 Hz ... every 1 Hz in the range of 3--12 Hz ... 33 frequencies',
        f'{len(res.get("frequencies_hz", []))} log-spaced frequencies from 2 to 128 Hz (theta band: {bands.get("theta")} '
        f'frequencies, alpha: {bands.get("alpha")}, gamma: {bands.get("gamma")})', 'frequencies_hz, band_frequencies')
    add('Computing the SME', '33 principal frequencies (3--128 Hz)', '48 log-spaced frequencies (2-128 Hz)', 'frequencies_hz')
    add('EEG Preprocessing', 'Morlet wavelet transform (wave number = 6), implemented in Python using the SciPy package',
        'The committed code that matches this frequency grid uses PyWavelets complex Morlet cmor1.5-1.0; authors to confirm '
        '(DISCREPANCIES.md D-02)', '-')
    add('Computing the SME (hemispheric symmetry)', r'All twenty-four ROI-frequency pairs ... ($p \geq .494$)',
        (f'12 tests (4 pairs x 3 bands); min p = {a1["min_p"]:.3f} uncorrected, {a1["min_p_fdr"]:.3f} FDR; '
         f'largest |mean L-R difference| = {a1["max_abs_mean_diff"]:.2e} z units (see DISCREPANCIES.md D-13)')
        if a1 else PENDING, 'stats.A1')
    add('Statistical Modeling', 'All $p$ values reported below were FDR corrected',
        'State families: BH-FDR within (a) 3 group SMEs, (b) 3 SME x recall-rate interactions, (c) 12 symmetry tests, '
        '(d) 3 variability correlations; report uncorrected and corrected p. Add "lmerTest, Satterthwaite df".', '-')
    add('Statistical Modeling', 'session- or participant-level recall averages',
        'No session-level model is reported; delete "session- or" or report that model', '-')
    add('Participant-Level Analyses (LRT)', r'all $\chi^{2}(1) = 0$, $p = 1.000$', _lrt(res), 'stats.A2_session_LRT')
    for m, old in [('anterior_theta', r'$\beta = 0.0310 \pm 0.0010$, $F(1, 8975) = 1022.81$, $p < .001$ (abstract 0.031)'),
                   ('posterior_alpha', r'$\beta = -0.0665 \pm 0.0013$, $F(1, 55692) = 2455.49$, $p < .001$ (abstract -0.067)'),
                   ('posterior_gamma', r'$\beta = -0.0002 \pm 0.0012$, $F(1, 1259886) = 0.03$, $p = .85$')]:
        add(f'Results: Group-level SME, {MEASURE_LABELS[m]}', old, _model(res, 'A2', m), f'stats.A2.{m}')
    for m, old in [('anterior_theta', r'$\beta = -0.1235 \pm 0.0283$, $F(1, 97.1) = 19.12$, $p < .001$ (abstract -0.124)'),
                   ('posterior_alpha', r'$\beta = 0.0857 \pm 0.0342$, $F(1, 96.5) = 6.26$, $p = .014$ (abstract 0.086)'),
                   ('posterior_gamma', r'$\beta = -0.0499 \pm 0.0231$, $F(1, 94.5) = 4.67$, $p = .033$ (abstract -0.050)')]:
        add(f'Results: SME x recall rate, {MEASURE_LABELS[m]}', old, _model(res, 'A3', m), f'stats.A3.{m}')
    for m, old in [('anterior_theta', '$r = -.112$, $p = .27$'), ('posterior_alpha', '$r = -.148$, $p = .15$'),
                   ('posterior_gamma', '$r = -.223$, $p = .027$ ("Following FDR correction")')]:
        add(f'Results: variability, {MEASURE_LABELS[m]}', old, _corr(res, m), f'stats.A5.{m}')
    g = _get(res, 'stats.A5.posterior_gamma')
    add('Results + Discussion', 'the correlation was significant within the gamma band / only the gamma-band correlation was statistically significant after correction',
        (('still significant' if g['p_fdr'] < .05 else 'NOT significant') + f' after BH-FDR ({fmt_p(g["p_fdr"])}); revise wording')
        if g else PENDING, 'stats.A5.posterior_gamma.p_fdr')
    add('Results', 'Mean recall probability (not currently reported)',
        f'M = {_num(rec.get("M"), 3)}, SD = {_num(rec.get("SD"), 3)}, range {_num(rec.get("min"), 3)}-{_num(rec.get("max"), 3)}',
        'descriptives.recall_probability_across_participants')
    add('Figure 2 note', 'Bottom: Group-level SME ... resulting t statistics are displayed',
        'Use results/figure_notes.md (Figure 2). Panel labels A/B replace Top/Bottom; colour bar is t; 48 log-spaced frequencies.',
        'results/figure_notes.md')
    add('Figure 3 note', 'one-sample $t$ test ... against zero ... dotted line ...',
        'Per participant: Welch two-sample t test of adjusted power, recalled vs not recalled; bars = quartile mean t; '
        'error bars = 95% CI; dotted line = OLS fit to quartile means. Values: results/figure_notes.md', 'stats.A4')
    add('Figure 3 caption title', 'Participant-Level SME by Recall Performance Quartile', 'unchanged (image no longer says "Subject-Level")', '-')
    add('Figure 4 note', 'error bars denote SEM. Asterisks denote significance following FDR correction.',
        'error bars denote 95% CIs (Fisher z); asterisks denote BH-FDR-corrected p < .05', 'stats.A5')
    return E


def write(res, path):
    rows = entries(res)
    out = ['# Manuscript update table', '',
           'Generated by `run_all.py` from `results/results.json`. Old = text in main.tex (2026-10-28). '
           'p values are uncorrected unless marked FDR. Rounding for the paper is the authors\' call.', '',
           '| # | Location | Old (main.tex) | New | Source key |', '|---|---|---|---|---|']
    for i, (loc, old, new, key) in enumerate(rows, 1):
        cell = lambda s: str(s).replace('|', '\\|').replace('\n', ' ')  # noqa: E731
        out.append(f'| {i} | {cell(loc)} | {cell(old)} | {cell(new)} | `{key}` |')
    with open(path, 'w') as f:
        f.write('\n'.join(out) + '\n')
