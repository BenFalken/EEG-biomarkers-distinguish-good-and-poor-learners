"""Analysis constants.

The only input is the trial-level power table written by the legacy pipeline
(powers_ltpFR2_FULL_FINAL.csv). Its frequency grid is fixed by that file: 48 log-spaced frequencies,
2-128 Hz (np.logspace(1, 7, 48, base=2)). Band and ROI definitions are those stated in the manuscript.
"""
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
MONTAGE_DIR = REPO_ROOT / 'montage'

FREQS = np.logspace(1.0, 7.0, num=48, base=2)

BANDS = {
    'theta': (3.0, 5.0),
    'alpha': (10.0, 12.0),
    'gamma': (40.0, 128.0),
}
EXPECTED_BAND_COUNTS = {'theta': 6, 'alpha': 2, 'gamma': 14}


def band_mask(band, freqs=FREQS):
    lo, hi = BANDS[band]
    return (freqs >= lo) & (freqs <= hi)


# HydroCel ROIs (7 electrodes each)
ROIS = {
    'LAI': ['E23', 'E26', 'E27', 'E33', 'E34', 'E39', 'E40'],
    'RAI': ['E2', 'E3', 'E109', 'E115', 'E116', 'E122', 'E123'],
    'LAS': ['E12', 'E13', 'E19', 'E20', 'E24', 'E28', 'E29'],
    'RAS': ['E4', 'E5', 'E111', 'E112', 'E117', 'E118', 'E124'],
    'LPS': ['E37', 'E42', 'E52', 'E53', 'E54', 'E60', 'E61'],
    'RPS': ['E78', 'E79', 'E85', 'E86', 'E87', 'E92', 'E93'],
    'LPI': ['E51', 'E58', 'E59', 'E64', 'E65', 'E66', 'E69'],
    'RPI': ['E84', 'E89', 'E90', 'E91', 'E95', 'E96', 'E97'],
}
ROI_ORDER = list(ROIS)
HOMOLOGOUS_PAIRS = [('LAI', 'RAI'), ('LAS', 'RAS'), ('LPS', 'RPS'), ('LPI', 'RPI')]

# Primary measures: (ROIs averaged, band)
PRIMARY_MEASURES = {
    'anterior_theta': (['LAI', 'RAI'], 'theta'),
    'posterior_alpha': (['LPS', 'RPS'], 'alpha'),
    'posterior_gamma': (['LPS', 'RPS'], 'gamma'),
}
