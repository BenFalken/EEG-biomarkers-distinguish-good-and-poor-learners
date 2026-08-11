from typing import Any, Dict, List, Optional, Tuple, Union

import numpy as np
import pandas as pd
import scipy
import mne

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
