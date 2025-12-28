from imports import *
from utils import *

# The three parameters below are customizable. Users manually set which experiment they wish to process, the way they wish to view the data, and the way the SME is created.

EXPERIMENT = 'ltpFR' # ['ltpFR', 'ltpFR2']
ALL_EXPERIMENTS = ['ltpFR', 'ltpFR2']
NUM_ALL_EXPERIMENTS = len(ALL_EXPERIMENTS)

## IMPORTANT - Bipolar stuff idk
IS_BIPOLAR = False

## IMPORTANT - This parameter decides whether the sme generated is item-based (normal) or tile based (as done in the paper)
SME_SETTING = 'TILE'

## IMPORTANT - Keep this as heatmap. There is another option for TOPOPLOT but I have not tested that in a minute
SME_PRESENTATION = 'HEATMAP'

# Modify settings based on experiment.
# SESSIONS_PER_SUBJECT stores the sessions each subject has completed. This will, of course, vary subject by subject.
if EXPERIMENT == 'ltpFR2':
    VALID_SESSIONS = np.arange(24)
    SESSIONS_PER_SUBJECT = fetch_sessions_per_subject(EXPERIMENT, VALID_SESSIONS)
    SUBJECTS = fetch_subjects(EXPERIMENT, SESSIONS_PER_SUBJECT, thresh=16)
    
if EXPERIMENT == 'ltpFR':
    VALID_SESSIONS = np.array([0, 1, 2, 3, 4, 5, 6, 14, 15, 16, 17, 18, 19])
    SESSIONS_PER_SUBJECT = fetch_sessions_per_subject(EXPERIMENT, VALID_SESSIONS)
    #SUBJECTS = fetch_subjects(EXPERIMENT, SESSIONS_PER_SUBJECT, thresh=7)
    
    SUBJECTS = np.array(['LTP100', 'LTP101', 'LTP102', 'LTP103', 'LTP104',
       'LTP106', 'LTP107', 'LTP108', 'LTP109', 'LTP110', 'LTP111',
       'LTP112', 'LTP113', 'LTP114', 'LTP115', 'LTP116', 'LTP117',
       'LTP118', 'LTP119', 'LTP120', 'LTP121', 'LTP122', 'LTP123',
       'LTP124', 'LTP125', 'LTP127', 'LTP128', 'LTP129', 'LTP130',
       'LTP131', 'LTP132', 'LTP133', 'LTP134', 'LTP135', 'LTP136',
       'LTP137', 'LTP138', 'LTP139', 'LTP140', 'LTP141', 'LTP142',
       'LTP143', 'LTP144', 'LTP145', 'LTP146', 'LTP147', 'LTP148',
       'LTP149', 'LTP150', 'LTP151', 'LTP153', 'LTP155', 'LTP159',
       'LTP161', 'LTP166', 'LTP168', 'LTP174', 'LTP184', 'LTP185',
       'LTP186', 'LTP187', 'LTP188', 'LTP189', 'LTP190', 'LTP191',
       'LTP192', 'LTP193', 'LTP194', 'LTP195', 'LTP196', 'LTP197',
       'LTP198', 'LTP199', 'LTP200', 'LTP201', 'LTP202', 'LTP207',
       'LTP209', 'LTP210', 'LTP212', 'LTP214', 'LTP215', 'LTP227', 
       'LTP228', 'LTP229', 'LTP230', 'LTP231', 'LTP232', 'LTP233',
       'LTP234', 'LTP235', 'LTP236', 'LTP237', 'LTP238',
       'LTP239', 'LTP240', 'LTP241', 'LTP242', 'LTP243', 'LTP244',
       'LTP245', 'LTP246', 'LTP247', 'LTP248', 'LTP249', 'LTP250',
       'LTP251', 'LTP252', 'LTP253', 'LTP254', 'LTP256', 'LTP258',
       'LTP259', 'LTP260', 'LTP263', 'LTP264', 'LTP265', 'LTP267',
       'LTP268', 'LTP269', 'LTP270', 'LTP271', 'LTP272', 'LTP273',
       'LTP274', 'LTP275', 'LTP276', 'LTP277', 'LTP278', 'LTP279',
       'LTP280', 'LTP281', 'LTP282', 'LTP283', 'LTP284', 'LTP285',
       'LTP286', 'LTP287', 'LTP288', 'LTP289', 'LTP290', 'LTP291',
       'LTP292', 'LTP294', 'LTP332', 'LTP333', 'LTP334', 'LTP335',
       'LTP336', 'LTP337', 'LTP338'])
    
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

THETA_BAND = np.linspace(2, 7, 6)
ALPHA_BAND = np.linspace(8, 12, 5)
GAMMA_BAND = np.linspace(40, 128, 23)

FREQS = np.concatenate((THETA_BAND, ALPHA_BAND, GAMMA_BAND))
NUM_FREQS = FREQS.size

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

LAI = ['E23', 'E26', 'E27', 'E33', 'E34', 'E39', 'E40']
LAS = ['E12', 'E13', 'E19', 'E20', 'E24', 'E28', 'E29']

RAI = ['E2', 'E3', 'E109', 'E115', 'E116', 'E122', 'E123']
RAS = ['E4', 'E5', 'E111', 'E112', 'E117', 'E118', 'E124']

LPI = ['E51', 'E58', 'E59', 'E64', 'E65', 'E66', 'E69']
LPS = ['E37', 'E42', 'E52', 'E53', 'E54', 'E60', 'E61']

RPI = ['E84', 'E89', 'E90', 'E91', 'E95', 'E96', 'E97']
RPS = ['E78', 'E79', 'E85', 'E86', 'E87', 'E92', 'E93']

## IMPORTANT - Decided to customize frequency consolidation by toggling this parameter.
## Make sure to change it here, as desired.

CONSOLIDATED_SME_FREQS = np.array([0, 1, 2])
NUM_CONSOLIDATED_SME_FREQS = CONSOLIDATED_SME_FREQS.size

UNCONSOLIDATED_SME_FREQS = np.concatenate((THETA_BAND, ALPHA_BAND, GAMMA_BAND))
NUM_UNCONSOLIDATED_SME_FREQS = UNCONSOLIDATED_SME_FREQS.size

CONSOLIDATED_ROI_NAMES = ['Ant.', 'Post.'] # We only observe ROIs at anterior/posterior granularity

# We plot SMEs with regions of interest; topoplots necessitate keeping channels separate, while heatmaps allow us to consolidate the channels in the specified ROIs
CONSOLIDATED_ROIS = [np.concatenate((LAI, RAI)), np.concatenate((LPS, RPS))]
NUM_CONSOLIDATED_ROIS = 2
CONSOLIDATED_ROI_CHANNELS = [[np.where(HYDROCEL_CHANNEL_NAMES == channel)[0][0] for channel in region] for region in CONSOLIDATED_ROIS]
    
CONSOLIDATED_ROI_FREQ_PAIR_NAMES = np.array(['Ant.\nTheta', 'Post.\nTheta', 'Ant.\nAlpha', 'Post.\nAlpha', 'Ant.\nGamma', 'Post.\nGamma'])
SEPARATED_CONSOLIDATED_ROI_FREQ_PAIR_NAMES = [['Ant.\nTheta', 'Post.\nTheta'], ['Ant.\nAlpha', 'Post.\nAlpha'], ['Ant.\nGamma', 'Post.\nGamma']]


UNCONSOLIDATED_ROI_NAMES = ['LAI', 'RAI', 'LAS', 'RAS', 'LPS', 'RPS', 'LPI', 'RPI'] 

# We plot SMEs with regions of interest; topoplots necessitate keeping channels separate, while heatmaps allow us to consolidate the channels in the specified ROIs
UNCONSOLIDATED_ROIS = [LAI, RAI, LAS, RAS, LPS, RPS, LPI, RPI]
NUM_UNCONSOLIDATED_ROIS = 8
UNCONSOLIDATED_ROI_CHANNELS = [[np.where(HYDROCEL_CHANNEL_NAMES == channel)[0][0] for channel in region] for region in UNCONSOLIDATED_ROIS]