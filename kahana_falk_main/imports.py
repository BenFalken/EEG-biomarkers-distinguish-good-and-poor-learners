# Formatting data
import re, random
import pandas as pd
import numpy as np
import statsmodels.api as sm
from Locator import Locator

# Signal processing
import scipy
from scipy import signal
from scipy.stats import ttest_ind, ttest_rel, ttest_1samp, sem, zscore
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment
import pywt
from sklearn.metrics import r2_score

# Loading data
import cmlreaders as cml
from ptsa.data.readers import EEGReader
import CMLTools

# Storing Data
import pickle as pkl

# Parallelism
import cmldask.CMLDask as da
import cmldask
from dask.distributed import wait, as_completed, progress

# Graphing
import matplotlib
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1 import make_axes_locatable

# Other packages
import os, mne, slurm
from random import randint
from os.path import exists
import pingouin as pg
import ptsa_mne_convert

# Prevent Warning Messages
import traceback
import warnings
warnings.filterwarnings("ignore")
np.set_printoptions(suppress=True)