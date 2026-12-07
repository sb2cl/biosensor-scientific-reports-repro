"""Private numerical checks require MATs in private_data; public CI skips them."""
import sys
import os
from pathlib import Path
import numpy as np
import pytest
ROOT=Path(__file__).resolve().parents[1]
PRIVATE=Path(os.environ.get('BIOSENSOR_PRIVATE_DATA',str(ROOT/'private_data')))
sys.path.insert(0,str(ROOT/'python'))
from biosensor_repro.observations import windowed_wells
from biosensor_repro.posterior import read_posterior
from biosensor_repro.fder_model import read_frozen_context,curve_from_draw


def _must_exist(p):
    if not p.is_file():pytest.skip('Private frozen MAT file not present (intentional in public CI)')
    return p


def test_original_eight_plate_well_counts():
    a=_must_exist(PRIVATE/'Data_pFdeR_Step1.mat')
    b=_must_exist(PRIVATE/'Data_struct_pLux.mat')
    x=windowed_wells(a,b)
    mask=x.series!='control'
    assert x[(x.system=='FdeR')&mask].series.nunique()>=4
    assert x[(x.system=='pLux')&mask].series.nunique()==10
    assert x[(x.system=='pLux')&(x.series=='B0034_High')&(x.dose==500)].shape[0]==2
    e1=x[(x.system=='FdeR')&(x.experiment==1)&(x.series=='R4R3')]
    g=e1.groupby('dose').signal.median()
    assert np.ptp(g.to_numpy())==pytest.approx(215700,rel=.025)


def test_frozen_original_11d_draws():
    a=_must_exist(PRIVATE/'Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat')
    x=read_posterior(a)
    assert x.shape==(20000,11)
    assert np.median(x[:,0])==pytest.approx(.0674,rel=.01)


def test_frozen_matlab_python_first_draw_parity():
    import h5py
    a=_must_exist(PRIVATE/'Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat')
    b=_must_exist(PRIVATE/'Data_pFdeR_final_batchaware_PPC_core_20260921_225249.mat')
    context=read_frozen_context(a)
    with h5py.File(b) as f:
        x=np.asarray(f['XppcValid'])[:,0]
        ref=np.asarray(f['P41'])[:,0]
    _,curve=curve_from_draw(x,context,1,'R4R3')
    assert curve[0]==pytest.approx(ref[0],rel=1e-4)
    assert np.ptp(curve)==pytest.approx(ref[1],rel=1e-4)


def test_frozen_time_states_match_original_observation_operator():
    """For one dose, reconstruct the original MATLAB [72:108] mean exactly."""
    from biosensor_repro.fder_dynamics import simulate_fder_states
    p=_must_exist(PRIVATE/'Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat')
    x=np.median(read_posterior(p),axis=0)
    c=read_frozen_context(p)
    seq=simulate_fder_states(x,c,experiment=1,design='R4R3',doses=[250.0])
    seq=seq[0]
    y=np.r_[seq.pre_states[:-1,2],seq.states[:,2]]
    observed=float(y[c.exp[1].obs_start:c.exp[1].obs_end].mean()+x[8])
    doses,ref=curve_from_draw(x,c,experiment=1,design='R4R3')
    assert observed==pytest.approx(float(ref[np.where(doses==250)[0][0]]),rel=1e-10)
