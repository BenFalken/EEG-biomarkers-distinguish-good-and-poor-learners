from imports import *

# We load in the info objects for Hydrocel/Biosemi caps here, as they are needed in subsequent methods here
if not os.path.exists('HYDROCEL_MONTAGE'):
    HYDROCEL_DATA = mne.io.read_raw_fif('/protocols/ltp/subjects/LTP093/experiments/ltpFR2/sessions/0/ephys/current_processed/LTP093 20140902 0959.2_clean_raw.fif', preload=True, verbose=False)
    HYDROCEL_INFO = HYDROCEL_DATA.info
    pkl.dump(HYDROCEL_DATA.get_montage(), open('HYDROCEL_MONTAGE', 'wb'))
    pkl.dump(HYDROCEL_INFO, open('HYDROCEL_INFO', 'wb'))
else:
    HYDROCEL_MONTAGE = pkl.load(open('HYDROCEL_MONTAGE', 'rb'))
    HYDROCEL_INFO = pkl.load(open('HYDROCEL_INFO', 'rb'))
    
if not os.path.exists('BIOSEMI_INFO'):
    BIOSEMI_DATA = mne.io.read_raw_fif('/protocols/ltp/subjects/LTP393/experiments/ltpFR2/sessions/0/ephys/current_processed/LTP393_session_0_clean_raw.fif', preload=True, verbose=False)
    BIOSEMI_INFO = BIOSEMI_DATA.info
    pkl.dump(BIOSEMI_INFO, open('BIOSEMI_INFO', 'wb'))
else:
    BIOSEMI_INFO = pkl.load(open('BIOSEMI_INFO', 'rb'))

def fetch_sessions_per_subject(EXPERIMENT, VALID_SESSIONS):
    '''Fetch all subjects whose data was collected in the experiment'''
    
    print(f'Fetching Sessions per Subject for Experiment {EXPERIMENT}...')
    
    if os.path.exists(f'../data/{EXPERIMENT}_sessions_per_subject'):
        return CMLTools.JSLoad(f'../data/{EXPERIMENT}_sessions_per_subject')
    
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
    '''
    if os.path.exists(f'../data/{EXPERIMENT}_subjects'):
        return CMLTools.JSLoad(f'../data/{EXPERIMENT}_subjects')
    '''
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
    
    if os.path.exists(f'../data/{EXPERIMENT}_accuracies'):
        return CMLTools.JSLoad(f'../data/{EXPERIMENT}_accuracies')
    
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

def container_to_mne(eeg_container):
        """
        Convert data to MNE's RawArray or EpochsArray format. If loading
        continuous data, a RawArray will be returned. If loading epoched data,
        an EpochsArray will be returned. Events are accessible made accessible
        through the 'events' field of the RawArray/EpochsArray's info.

        If the data was originally loaded into the EEGContainer using MNE, the
        returned MNE object will retain the original info structure created by
        mne.io.read_raw_*. Otherwise, a default info object will be attached to
        the RawArray/EpochsArray.

        :return: A RawArray or EpochsArray constructed from the EEGContainer's
                data.
        """
        import mne

        # Create a default info object if one has not been provided
        if "mne_info" not in eeg_container.attrs:
            info = mne.create_info(
                [str(c) for c in eeg_container.channels], eeg_container.samplerate, ch_types="eeg"
            )
        # Otherwise, use the info from the session's first recording
        else:
            info = eeg_container.attrs["mne_info"][0]

        # Return RawArray if loading continuous data (must be from from a
        # single recording)
        if len(eeg_container.epochs) == 1 and np.all(eeg_container.epochs[0] == np.array([0, None])):
            eeg = mne.io.RawArray(eeg_container.data[0], info, first_samp=0)
        # Return EpochsArray if loading epoched data
        else:
            eeg = mne.EpochsArray(eeg_container.data, info, tmin=eeg_container.time[0] / 1000.0)

        # Attach events to MNE object as record array
        if eeg_container.events is not None:
            events = eeg_container.events  # .to_records()
        else:
            columns = ["eegoffset", "epoch_end"]
            if len(eeg_container.epochs[0]) > 2:
                columns = [
                    columns[i] if i < 2 else "column_{}".format(i)
                    for i in range(len(eeg_container.epochs[0]))
                ]
            events = pd.DataFrame(
                eeg_container.epochs, columns=columns
            )  # .to_records(index=False)
        eeg.metadata = events             # return events in 'metadata' field

        return eeg
    
def ptsa_to_mne(eeg):
    import mne
    import numpy as np

    # Step 1: Convert to numpy and transpose from (channels, events, time) to (events, channels, time)
    data = np.swapaxes(eeg, axis1=0, axis2=1)  # now using NumPy transpose
    n_epochs, n_channels, n_times = data.shape

    # Step 2: Sampling frequency
    sfreq = float(eeg.samplerate)
    
    all_channels = eeg.coords['channels']

    # Step 3: Channel names
    try:
        ch_names = [str(ch.to_numpy()) for ch in all_channels]
    except Exception:
        ch_names = [f"EEG {i}" for i in range(n_channels)]
        
    print(f"CHANNEL NAMES: {ch_names}")

    if len(ch_names) != n_channels:
        print(f"Mismatch: {len(ch_names)} channel names vs {n_channels} channels in data. Using default names.")
        ch_names = [f"EEG {i}" for i in range(n_channels)]

    # Step 4: Channel types
    ch_types = ['eeg'] * n_channels

    # Step 5: Create MNE Info object
    info = mne.create_info(ch_names=ch_names, sfreq=sfreq, ch_types=ch_types)

    # Step 6: Dummy events (replace if you want to use eeg.events)
    events = np.column_stack((
        np.arange(n_epochs),
        np.zeros(n_epochs, dtype=int),
        np.ones(n_epochs, dtype=int)
    ))
    event_id = {'stim': 1}

    # Step 7: Create MNE EpochsArray
    epochs = mne.EpochsArray(data, info, events=events, event_id=event_id)

    return epochs
