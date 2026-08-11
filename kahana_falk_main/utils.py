from imports import *

# We load in the info objects for Hydrocel/Biosemi caps here, as they are needed in subsequent methods here
'''
if not os.path.exists('HYDROCEL_MONTAGE'):
    HYDROCEL_DATA = mne.io.read_raw_fif('/protocols/ltp/subjects/LTP093/experiments/ltpFR2/sessions/0/ephys/current_processed/LTP093 20140902 0959.2_clean_raw.fif', preload=True, verbose=False)
    HYDROCEL_INFO = HYDROCEL_DATA.info
    pkl.dump(HYDROCEL_DATA.get_montage(), open('HYDROCEL_MONTAGE', 'wb'))
    pkl.dump(HYDROCEL_INFO, open('HYDROCEL_INFO', 'wb'))
else:
    HYDROCEL_MONTAGE = pkl.load(open('HYDROCEL_MONTAGE', 'rb'))
    HYDROCEL_INFO = pkl.load(open('HYDROCEL_INFO', 'rb'))
'''

if not os.path.exists('HYDROCEL_MONTAGE'):
    HYDROCEL_DATA = pkl.load(open('../data/hydrocel_cap_metadata', 'rb'))
    HYDROCEL_INFO = HYDROCEL_DATA['info']
    HYDROCEL_MONTAGE = HYDROCEL_DATA['montage']
    pkl.dump(HYDROCEL_DATA, open('HYDROCEL_MONTAGE', 'wb'))
    pkl.dump(HYDROCEL_INFO, open('HYDROCEL_INFO', 'wb'))
else:
    HYDROCEL_MONTAGE = pkl.load(open('HYDROCEL_MONTAGE', 'rb'))
    HYDROCEL_INFO = pkl.load(open('HYDROCEL_INFO', 'rb'))

'''
if not os.path.exists('BIOSEMI_INFO'):
    BIOSEMI_DATA = mne.io.read_raw_fif('/protocols/ltp/subjects/LTP393/experiments/ltpFR2/sessions/0/ephys/current_processed/LTP393_session_0_clean_raw.fif', preload=True, verbose=False)
    BIOSEMI_INFO = BIOSEMI_DATA.info
    pkl.dump(BIOSEMI_INFO, open('BIOSEMI_INFO', 'wb'))
else:
    BIOSEMI_INFO = pkl.load(open('BIOSEMI_INFO', 'rb'))
'''

if not os.path.exists('BIOSEMI_INFO'):
    BIOSEMI_DATA = pkl.load(open('../data/biosemi_cap_metadata', 'rb'))
    BIOSEMI_INFO = BIOSEMI_DATA['info']
    pkl.dump(BIOSEMI_INFO, open('BIOSEMI_INFO', 'wb'))
else:
    BIOSEMI_INFO = pkl.load(open('BIOSEMI_INFO', 'rb'))

def fetch_sessions_per_subject(EXPERIMENT, VALID_SESSIONS):
    '''Fetch all subjects whose data was collected in the experiment'''
    
    print(f'Fetching Sessions per Subject for Experiment {EXPERIMENT}...')
    
    sessions_per_subject = {}
    
    df = cml.get_data_index()
    all_subjects = df[(df['experiment'] == EXPERIMENT)]['subject'].unique()

    for subject in all_subjects:
        subject_sessions = np.unique(df[(df['subject'] == subject) & (df['experiment'] == EXPERIMENT)]['session'])
        sessions_per_subject[subject] = np.intersect1d(subject_sessions, VALID_SESSIONS)
            
    CMLTools.JSSave(f'../data/{EXPERIMENT}_sessions_per_subject', sessions_per_subject)
    return sessions_per_subject

def fetch_subjects(EXPERIMENT, SESSIONS_PER_SUBJECT, thresh=1):
    '''Fetch all subjects whose data was collected in the experiment'''
    
    print(f'Fetching Subjects for Experiment {EXPERIMENT}...')
    
    filtered_subjects = np.array([])
    
    df = cml.get_data_index()
    all_subjects = df[(df['experiment'] == EXPERIMENT)]['subject'].unique()

    # Only accept subjects who completed "thresh" number of sessions
    for subject in all_subjects:
        subject_sessions = SESSIONS_PER_SUBJECT[subject]
        num_sessions = subject_sessions.size
        if num_sessions >= thresh:
            filtered_subjects = np.concatenate((filtered_subjects, [subject]))
            
    CMLTools.JSSave(f'../data/{EXPERIMENT}_subjects', filtered_subjects)
    return filtered_subjects

def gather_num_lists_and_num_items(word_evs, EXPERIMENT):
    '''Determine the number of lists and serial positions taken by a subject during a session'''
    num_lists = np.unique(word_evs['trial'].to_numpy()).size
    num_items = np.unique(word_evs['serialpos'].to_numpy()).size
    return num_lists, num_items

def fetch_events_data(subject, EXPERIMENT, session):
    '''Fetch all word events and the recall success of each events'''
    
    reader = cml.CMLReader(subject, EXPERIMENT, session)
    evs = reader.load('events')
    word_evs = evs[evs['type'] == 'WORD']
    recalled = word_evs['recalled'].to_numpy()
            
    if EXPERIMENT == 'ltpFR':
        word_evs = word_evs[word_evs['task'] == -1]
        recalled = word_evs['recalled'].to_numpy()
    
    return reader, word_evs, recalled

def fetch_accuracies(EXPERIMENT, SUBJECTS, SESSIONS_PER_SUBJECT):
    '''Fetch total accuracy rates for all subjects'''
    
    print(f'Fetching Subject Accuracies for Experiment {EXPERIMENT}...')
    
    accuracies = np.full((SUBJECTS.size), np.nan)
    for subject_idx in range(SUBJECTS.size):
        subject = SUBJECTS[subject_idx]
        
        subject_sessions = SESSIONS_PER_SUBJECT[subject]
        num_sessions = subject_sessions.size
        
        session_accuracies = np.full((subject_sessions.size), np.nan)
        
        for session_idx in range(subject_sessions.size):
            session = subject_sessions[session_idx]
            try:
                reader, word_evs, recalled = fetch_events_data(subject, EXPERIMENT, session)
            except Exception as e:
                continue
            session_accuracies[session_idx] = np.mean(recalled)
        accuracies[subject_idx] = np.nanmean(session_accuracies)
    
    CMLTools.JSSave(f'../data/{EXPERIMENT}_accuracies', accuracies)
    return accuracies

def filter_mne(eeg_mne):
    # Notch filter gamma
    filt_data = mne.filter.notch_filter(eeg_mne.get_data(), Fs=eeg_mne.info['sfreq'], freqs=[60, 120], method='spectrum_fit')

    eeg_filt = eeg_mne.copy()
    eeg_filt.data = filt_data

    # Set common average reference
    eeg_filt.set_eeg_reference('average')
    eeg_filt.filter(1,201, fir_design = 'firwin')
    
    return eeg_filt

def map_biosemi_to_hydrocel(data, mapped_data, biosemi_to_hydrocel_map=None):
    '''If eeg data comes from biosemi cap, apply hashmap to reposition channels onto hydrocel montage'''
    
    if biosemi_to_hydrocel_map is None:
        biosemi_to_hydrocel_map = CMLTools.JSLoad('BIOSEMI_TO_HYDROCEL_MAP')
    
    for biosemi_channel_idx in range(data.shape[0]):
        try:
            biosemi_channel = BIOSEMI_INFO.ch_names[biosemi_channel_idx]
            mapped_channel = biosemi_to_hydrocel_map[biosemi_channel]
            mapped_channel_idx = np.where(np.array(HYDROCEL_INFO.ch_names) == mapped_channel)
            mapped_data[mapped_channel_idx] = data[biosemi_channel_idx]
        except Exception as e:
            continue
    return mapped_data