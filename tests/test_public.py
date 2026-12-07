"""Public tests must succeed without unpublished experimental files or MATLAB."""
import sys
from hashlib import sha256
from pathlib import Path
import numpy as np
import pandas as pd
import pytest
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'python'))
from biosensor_repro.observations import _replicate_summary,FDER_CONSTRUCTS,PLUX_RBS,windowed_wells
from biosensor_repro.posterior import PARAMETERS,LABELS,SCALES
from scipy.io import savemat


def test_original_source_hashes():
    n=0
    for line in (ROOT/'docs/ARCHIVED_MATLAB_SHA256.txt').read_text(encoding='utf-8').splitlines():
        if line.startswith('#') or not line.strip():continue
        digest, rel=line.split(maxsplit=1)
        assert sha256((ROOT/rel).read_bytes()).hexdigest()==digest
        n+=1
    assert n>=25


def test_scientific_figure_scripts_exist():
    for rel in ['matlab/new_figures/plot_all_experimental_curves.m',
                'matlab/new_figures/plot_fder_posterior_corner.m',
                'matlab/new_figures/plot_fder_posterior_ensemble.m',
                'matlab/new_figures/simulate_fder_final_window_curve.m',
                'python/scripts/plot_posterior_ensemble.py',
                'python/scripts/plot_posterior_corner.py',
                'python/scripts/plot_experimental_curves.py',
                'scripts/generate_si_figures.sh',
                'matlab/new_figures/generate_all_matlab_figures.m']:
        assert (ROOT/rel).is_file()


def test_matlab_window_index_inclusive():
    arr=np.arange(130,dtype=float)[:,None]+np.zeros((130,3))
    mask=np.zeros(130,dtype=bool);mask[71:108]=True
    assert mask.sum()==37
    rows=_replicate_summary(arr,mask)
    assert len(rows)==3
    assert rows[0][1]==pytest.approx(np.mean(np.arange(71,108)))


def test_missing_well_is_excluded_not_zeroed():
    a=np.ones((121,3))
    a[72:98,2]=np.nan
    mask=np.zeros(121,dtype=bool);mask[72:98]=True
    rows=_replicate_summary(a,mask)
    assert len(rows)==2
    assert all(v==1. for _,v in rows)


def test_expected_scientific_inventories():
    assert len(PARAMETERS)==11 and len(LABELS)==11 and len(SCALES)==11
    assert len(PLUX_RBS)==5
    assert len(FDER_CONSTRUCTS)==4


def test_processed_reader_rejects_wrong_mat(tmp_path):
    path=tmp_path/'wrong.mat';savemat(path,{'junk':np.ones((2,2))})
    with pytest.raises(KeyError):windowed_wells(fder_mat=path)


def test_no_private_mat_or_workbook_in_public_repository():
    assert not list(ROOT.rglob('*.mat'))
    assert not list(ROOT.rglob('*.xlsx'))
    assert not list(ROOT.rglob('*.xls'))
    assert not list(ROOT.rglob('*.h5'))
    assert not list(ROOT.rglob('*.hdf5'))


def test_matlab_original_final_engine_present():
    s=(ROOT/'matlab/original/core/logPosterior_primary_batchaware_meanwindow.m').read_text(encoding='utf-8')
    assert 'function dxdt = local_model' in s
    assert 'TFcapacity' in s and 'obsWindow' in s
    assert 'logJac' in s
    assert 'p.kdfO_gauge' in s
    assert 'g.Texp2' in s
    s2=(ROOT/'matlab/new_figures/simulate_fder_final_window_curve.m').read_text(encoding='utf-8')
    body=s[s.index('function dxdt = local_model'):]
    assert body in s2


def test_plot_experimental_synthetic_smoke(tmp_path):
    from importlib.util import spec_from_file_location,module_from_spec
    script=ROOT/'python/scripts/plot_experimental_curves.py'
    spec=spec_from_file_location('plot_experimental_curves',script)
    module=module_from_spec(spec);spec.loader.exec_module(module)
    rows=[]
    for group in ['R3R3','R4R3']:
        for dose in [0,30,75]:
            for i in range(3):
                rows.append(dict(system='FdeR',experiment=1,series=group,dose=dose,
                                 signal=200+2*dose+i,replicate=f'well_{i+1}'))
    csv=tmp_path/'synthetic.csv';pd.DataFrame(rows).to_csv(csv,index=False)
    out=tmp_path/'figures';figs=module.plot_all(csv,out,formats=('png',))
    assert (out/'FdeR_all_experiments.png').is_file()
    assert (out/'FdeR_all_experiments_log_y.png').is_file()
    assert len(figs)==2


def test_not_mistaken_for_studio_repository():
    readme=(ROOT/'README.md').read_text(encoding='utf8')
    assert 'separate Python numerical-pipeline' in readme
    assert 'BioSensor Feature Studio' in readme
    assert 'no VBMC refit' in readme.lower() or 'No VBMC refit' in readme
