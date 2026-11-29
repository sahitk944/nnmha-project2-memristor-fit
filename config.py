""" config.py : This module contains configuration settings for the project """

import os

DATA_DIR = os.path.join(os.path.dirname(__file__), 'data')
FILES = dict(
    iv50_data = os.path.join(DATA_DIR, 'IV_data_50um.csv'),
    iv20_data = os.path.join(DATA_DIR, 'IV_data_20um.csv'),
    reset_switching = os.path.join(DATA_DIR, 'Reset_switching_dynamics.txt'),
    set_switching = os.path.join(DATA_DIR, 'Set_switching_dynamics_-1.75.txt')
)

RESET_V = 3.0
SET_V = -1.75

RESET_X0 = 0.1
SET_X0 = 0.284
PULSE_MODE = 'independent'
CURRENT_SCALE = 1.0
FIG_DIR = 'figs'
os.makedirs(FIG_DIR, exist_ok = True)

def path(key):
    return FILES[key]


