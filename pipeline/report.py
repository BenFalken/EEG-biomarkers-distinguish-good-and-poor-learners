"""Assemble results/results.json."""
import json
import math

import numpy as np
import pandas as pd

from .constants import BANDS, FREQS, band_mask


def descriptives(primary_csv):
    d = pd.read_csv(primary_csv, usecols=['Participant', 'Session', 'Recalled', 'MeanParticipantRecallRate'])
    rate = d.groupby('Participant')['MeanParticipantRecallRate'].first()
    per = d.groupby('Participant').size()
    ses = d.groupby('Participant')['Session'].nunique()
    return {
        'recall_probability_across_participants': {
            'M': rate.mean(), 'SD': rate.std(ddof=1), 'min': rate.min(), 'max': rate.max(), 'n': int(rate.size)},
        'analyzed_events': {
            'n_events': int(len(d)), 'n_recalled': int(d['Recalled'].sum()), 'n_not_recalled': int((d['Recalled'] == 0).sum()),
            'events_per_participant': {'M': per.mean(), 'SD': per.std(ddof=1), 'min': int(per.min()), 'max': int(per.max())},
            'sessions_per_participant': {'M': ses.mean(), 'SD': ses.std(ddof=1), 'min': int(ses.min()), 'max': int(ses.max()),
                                         'n_with_24': int((ses == 24).sum())}},
    }


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return None if math.isnan(o) else float(o)
    return o


def write_results(path, accounting, desc, stats_r):
    res = {
        'input': {'file': accounting['input_file'], 'sha256': accounting['input_sha256'],
                  'source': 'trial-level power table (PEERS Experiment 4 / ltpFR2, OpenNeuro ds004395)'},
        'frequencies_hz': FREQS.tolist(),
        'band_frequency_counts': {b: int(band_mask(b).sum()) for b in BANDS},
        'band_frequencies': {b: FREQS[band_mask(b)].tolist() for b in BANDS},
        'event_accounting': accounting,
        'descriptives': desc,
        'stats': stats_r,
    }
    with open(path, 'w') as f:
        json.dump(_clean(res), f, indent=2, sort_keys=False, allow_nan=False)
    return res


