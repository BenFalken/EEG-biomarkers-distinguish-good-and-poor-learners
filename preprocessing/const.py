from imports import *
from utils import *

# Preprocessing constants (run on the lab server). The analysis itself uses pipeline/constants.py.
# FREQS below (48 log-spaced frequencies, 2-128 Hz) is the grid the analysis pipeline expects.

EXPERIMENT = 'ltpFR2' # PEERS Experiment 4 only

VALID_SESSIONS = np.arange(24)
SESSIONS_PER_SUBJECT = fetch_sessions_per_subject(EXPERIMENT, VALID_SESSIONS)
SUBJECTS = fetch_subjects(EXPERIMENT, SESSIONS_PER_SUBJECT, thresh=16)

SUBJECT_ACCURACIES = fetch_accuracies(EXPERIMENT, SUBJECTS, SESSIONS_PER_SUBJECT)

NUM_SUBJECTS = SUBJECTS.size
NUM_VALID_SESSIONS = VALID_SESSIONS.size

# For use in data collection: 1600 ms event, 400 ms buffer on either side
SIGNAL_DURATION = 1600
SIGNAL_BUFFER = 400
    
# Characteristics of our signals that we shall analyze

SAMPLE_RATE = 500 
SAMPLES_PER_MS = SAMPLE_RATE / 1000

UNBUFFERED_SIGNAL_DURATION = int(SAMPLES_PER_MS*SIGNAL_DURATION)
BUFFERED_SIGNAL_DURATION = int(SAMPLES_PER_MS*(SIGNAL_DURATION + 2*SIGNAL_BUFFER))
    
REL_START = -1 * SIGNAL_BUFFER
REL_STOP = SIGNAL_DURATION + SIGNAL_BUFFER

# Frequencies to be used in the final time-frequency decomposition
THETA_BAND = np.linspace(3, 5, 3)
ALPHA_BAND = np.linspace(10, 12, 3)
GAMMA_BAND = np.linspace(40, 128, 23)

FREQS = np.logspace(start=1.0, stop=7.0, num=48, base=2) #np.concatenate((THETA_BAND, ALPHA_BAND, GAMMA_BAND))
NUM_FREQS = FREQS.size
NUM_UNCONSOLIDATED_SME_FREQS = NUM_FREQS
UNCONSOLIDATED_SME_FREQS = FREQS

# Morlet wavelet parameters
w = 6.
WIDTHS = w*SAMPLE_RATE / (2*FREQS*np.pi)

# Event slicing parameters (where the morlet wavelet slice begins and ends)
BEGIN, END = int(SAMPLES_PER_MS*SIGNAL_BUFFER), int(-1*SAMPLES_PER_MS*SIGNAL_BUFFER)

# Hydrocel cap
HYDROCEL_BAD_CHANS = [8, 25, 126, 127]
HYDROCEL_CHANNEL_NAMES = np.array([f'E{ch_num}' for ch_num in range(1, 129) if ch_num not in HYDROCEL_BAD_CHANS])
HYDROCEL_EEG_CHANNELS = np.array([np.where(HYDROCEL_CHANNEL_NAMES == channel_name)[0] for channel_name in HYDROCEL_CHANNEL_NAMES])
NUM_HYDROCEL_CHANNELS = HYDROCEL_CHANNEL_NAMES.size

# Biosemi cap
BIOSEMI_BAD_CHANS = []
alphas = ['A', 'B', 'C', 'D']
BIOSEMI_CHANNEL_NAMES = np.array([f'{ch_alpha}{ch_num}' for ch_alpha in alphas for ch_num in range(1, 33) if f'{ch_alpha}{ch_num}' not in BIOSEMI_BAD_CHANS])
BIOSEMI_EEG_CHANNELS = np.array([np.where(BIOSEMI_CHANNEL_NAMES == channel_name)[0] for channel_name in BIOSEMI_CHANNEL_NAMES])
NUM_BIOSEMI_CHANNELS = BIOSEMI_CHANNEL_NAMES.size

# Maps for bipolar montage and Biosmi => Hydrocel montage
HYDROCEL_BIPOLAR_PAIRS = CMLTools.JSLoad('HYDROCEL_BIPOLAR_PAIRS')
BIOSEMI_TO_HYDROCEL_MAP = CMLTools.JSLoad('BIOSEMI_TO_HYDROCEL_MAP')

# Eight principle ROIS (regions of interest)

ROI_NAMES = ['Ant.', 'Post.'] # We only observe ROIs at anterior/posterior granularity

LAI = ['E23', 'E26', 'E27', 'E33', 'E34', 'E39', 'E40']
LAS = ['E12', 'E13', 'E19', 'E20', 'E24', 'E28', 'E29']

RAI = ['E2', 'E3', 'E109', 'E115', 'E116', 'E122', 'E123']
RAS = ['E4', 'E5', 'E111', 'E112', 'E117', 'E118', 'E124']

LPI = ['E51', 'E58', 'E59', 'E64', 'E65', 'E66', 'E69']
LPS = ['E37', 'E42', 'E52', 'E53', 'E54', 'E60', 'E61']

RPI = ['E84', 'E89', 'E90', 'E91', 'E95', 'E96', 'E97']
RPS = ['E78', 'E79', 'E85', 'E86', 'E87', 'E92', 'E93']

# We plot SMEs with regions of interest; topoplots necessitate keeping channels separate, while heatmaps allow us to consolidate the channels in the specified ROIs
ROIS = [LAI, RAI, LAS, RAS, LPS, RPS, LPI, RPI]
NUM_ROIS = 8
ROI_CHANNELS = [[np.where(HYDROCEL_CHANNEL_NAMES == channel)[0][0] for channel in region] for region in ROIS]
UNCONSOLIDATED_ROI_CHANNELS = ROI_CHANNELS
NUM_UNCONSOLIDATED_ROIS = NUM_ROIS
UNCONSOLIDATED_ROI_NAMES = ['LAI', 'RAI', 'LAS', 'RAS', 'LPS', 'RPS', 'LPI', 'RPI']


ROI_FREQ_PAIR_NAMES = ['Ant.\nTheta', 'Post.\nTheta', 'Ant.\nAlpha', 'Post.\nAlpha', 'Ant.\nGamma', 'Post.\nGamma']
SEPARATED_ROI_FREQ_PAIR_NAMES = [['Ant.\nTheta', 'Post.\nTheta'], ['Ant.\nAlpha', 'Post.\nAlpha'], ['Ant.\nGamma', 'Post.\nGamma']]