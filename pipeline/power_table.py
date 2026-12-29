"""Read the trial-level power CSV (read-only) and build the table the R models use.

The input file is never written to. Its SHA-256 is recorded so every run can show it was untouched.
Derived values (ROI x band means, primary measures) go to <derived_dir>/trial_primary.csv at full
precision; Figure 2 reads the original file directly.
"""
import hashlib
import json
import os

import numpy as np
import pandas as pd

from .constants import BANDS, EXPECTED_BAND_COUNTS, FREQS, PRIMARY_MEASURES, ROI_ORDER, band_mask

META = ['Subject', 'Subject_Recall', 'Session', 'Serial_Position', 'List_Number', 'Recalled', 'Session_Recall_Rate']


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 24), b''):
            h.update(chunk)
    return h.hexdigest()


def power_columns(header):
    """{roi: [column names ordered by frequency]}, after checking the grid is the expected 48 frequencies."""
    cols = {roi: sorted((c for c in header if c.split('_', 1)[0] == roi), key=lambda c: float(c.split('_', 1)[1]))
            for roi in ROI_ORDER}
    for roi, cs in cols.items():
        freqs = np.array([float(c.split('_', 1)[1]) for c in cs])
        if freqs.shape != FREQS.shape or not np.allclose(freqs, FREQS, rtol=0, atol=1e-9):
            raise ValueError(f'{roi}: found {freqs.size} frequencies; expected the 48 log-spaced 2-128 Hz grid')
    counts = {b: int(band_mask(b).sum()) for b in BANDS}
    if counts != EXPECTED_BAND_COUNTS:
        raise ValueError(f'Band masks select {counts}, expected {EXPECTED_BAND_COUNTS}')
    return cols


def build(path, recall_rate_source='Subject_Recall'):
    header = pd.read_csv(path, nrows=0).columns
    cols = power_columns(header)
    all_power = [c for roi in ROI_ORDER for c in cols[roi]]
    df = pd.read_csv(path, usecols=META + all_power, dtype={c: 'float64' for c in all_power})

    df['Participant'] = df['Subject'].str.replace('_ltpFR2', '', regex=False)
    df['Recalled'] = df['Recalled'].astype(str).str.lower().map({'true': 1, 'false': 0}).astype(int)
    df['ListNumber'] = df['List_Number'].astype(int) + 1
    df['SerialPosition'] = df['Serial_Position'].astype(int) + 1
    df['Session'] = df['Session'].astype(int)

    na = df[all_power].isna()
    all_nan = na.all(axis=1).to_numpy()
    partial_nan = (na.any(axis=1).to_numpy()) & ~all_nan

    out = df[['Participant', 'Session', 'ListNumber', 'SerialPosition', 'Recalled', 'Subject_Recall']].copy()
    for roi in ROI_ORDER:
        for band in BANDS:
            sel = [c for c, m in zip(cols[roi], band_mask(band)) if m]
            out[f'{roi}_{band}'] = df[sel].mean(axis=1, skipna=True)
    for name, (rois, band) in PRIMARY_MEASURES.items():
        sel = [c for roi in rois for c, m in zip(cols[roi], band_mask(band)) if m]
        out[name] = df[sel].mean(axis=1, skipna=True)

    kept = out[~all_nan].copy()
    rate_rows = kept.groupby('Participant')['Recalled'].mean()
    if recall_rate_source == 'Subject_Recall':
        kept['MeanParticipantRecallRate'] = kept['Subject_Recall']
    elif recall_rate_source == 'analyzed_events':
        kept['MeanParticipantRecallRate'] = kept['Participant'].map(rate_rows)
    else:
        raise ValueError(recall_rate_source)
    sr = kept.groupby('Participant')['Subject_Recall'].first()

    per_session = df.assign(all_nan=all_nan).groupby(['Participant', 'Session']).agg(
        n_rows=('Recalled', 'size'), n_all_nan=('all_nan', 'sum')).reset_index()
    per_session['n_retained'] = per_session['n_rows'] - per_session['n_all_nan']

    acct = {
        'n_rows_in_file': int(len(df)),
        'n_participants_in_file': int(df['Participant'].nunique()),
        'n_sessions_in_file': int(per_session.shape[0]),
        'sessions_per_participant': per_session.groupby('Participant').size().describe().to_dict(),
        'n_sessions_not_576_rows': int((per_session['n_rows'] != 576).sum()),
        'n_rows_all_power_nan_dropped': int(all_nan.sum()),
        'n_rows_all_power_nan_labelled_recalled': int(df.loc[all_nan, 'Recalled'].sum()),
        'n_sessions_entirely_nan': int((per_session['n_retained'] == 0).sum()),
        'n_rows_partial_nan_retained': int(partial_nan.sum()),
        'n_events_retained': int((~all_nan).sum()),
        'n_sessions_with_retained_events': int((per_session['n_retained'] > 0).sum()),
        'n_participants_retained': int(kept['Participant'].nunique()),
        'n_missing_by_measure': {m: int(kept[m].isna().sum()) for m in PRIMARY_MEASURES},
        'recall_rate_source': recall_rate_source,
        'recall_rate_Subject_Recall_vs_analyzed_events': {
            'r': float(np.corrcoef(sr, rate_rows.loc[sr.index])[0, 1]),
            'max_abs_diff': float((sr - rate_rows.loc[sr.index]).abs().max())},
        'frequencies_hz': FREQS.tolist(),
        'band_frequencies_hz': {b: FREQS[band_mask(b)].tolist() for b in BANDS},
    }
    assert acct['n_rows_in_file'] == acct['n_events_retained'] + acct['n_rows_all_power_nan_dropped']
    primary = kept.drop(columns=['Subject_Recall'])
    return primary, acct, per_session


def write(primary, acct, per_session, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    primary.to_csv(os.path.join(out_dir, 'trial_primary.csv'), index=False, float_format='%.17g')
    per_session.to_csv(os.path.join(out_dir, 'session_accounting.csv'), index=False)
    with open(os.path.join(out_dir, 'event_accounting.json'), 'w') as f:
        json.dump(acct, f, indent=2)
