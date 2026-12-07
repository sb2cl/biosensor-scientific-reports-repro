"""Read the 11D physical posterior from the archived v7.3 MATLAB result."""
from pathlib import Path
import h5py
import numpy as np
PARAMETERS=['etaTF','kG_R3','KNar','beta','nNar','KI_TF','gammaTF','rho0','B1','B2','cK2']
LABELS=[r'$\eta_{TF}$',r'$k_{G,3}$',r'$K_{Nar}$ (µM)',r'$\beta\ \times10^4$',
        r'$n_{Nar}$',r'$K_{I,TF}$',r'$\gamma_{TF}$',r'$\rho_0\ \times10^4$',
        r'$B_1$ (MEFL/Part)',r'$B_2$ (MEFL/Part)',r'$c_{K,2}$']
SCALES=[1,1,1,1e4,1,1,1,1e4,1,1,1]

def read_posterior(path):
    path=Path(path)
    with h5py.File(path,'r') as f:
        if 'Xs' not in f:raise KeyError('Expected physical Xs in frozen posterior')
        raw=np.asarray(f['Xs'],dtype=float)
        if raw.shape[0]==11:samples=raw.T
        elif raw.shape[1]==11:samples=raw
        else:raise ValueError('Frozen posterior must have 11 parameters')
    return samples.copy()
