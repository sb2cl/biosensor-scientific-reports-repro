"""Final Scientific Reports SI code — public and optional private checks."""
from pathlib import Path
import os, subprocess, sys
import numpy as np
import pytest
ROOT=Path(__file__).resolve().parents[1]
SRC=ROOT/'python/scripts/plot_frozen_FdeR_feature_clouds.py'

def test_final_figure_command_is_available_and_uses_frozen_blocks():
    p=ROOT/'scripts/generate_final_supplementary_figures.sh'
    s=p.read_text(encoding='utf8')
    assert p.is_file()
    assert 'Data_pFdeR_final_experimental_blocks_20260921_233451.mat' in s
    assert 'Data_pFdeR_final_batchaware_PPC_core_20260921_225249.mat' in s
    assert 'plot_frozen_FdeR_feature_clouds.py' in s
    assert 'plot_posterior_HDR.py' in s
    assert 'run_final_batchaware_vbmc' not in s

def test_private_data_not_committed_and_captions_exist():
    assert not list(ROOT.rglob('*.mat'))
    assert not list(ROOT.rglob('*.h5'))
    assert not list(ROOT.rglob('*.xlsx'))
    assert 'private_data/' in (ROOT/'.gitignore').read_text(encoding='utf8')
    s=(ROOT/'docs/SI_FINAL_SELECTION_AND_CAPTIONS.md').read_text(encoding='utf8')
    assert '300 valid' in s or '300 valid' in (ROOT/'README.md').read_text(encoding='utf8')
    assert '50%' in s and '95%' in s
    assert 'R4R4' in s

def test_script_cli_is_functional_without_archives():
    p=subprocess.run([sys.executable,str(SRC),'--help'],capture_output=True,text=True)
    assert p.returncode==0,p.stderr
    assert '--experimental-mat' in p.stdout and '--ppc-mat' in p.stdout

def test_private_frozen_feature_values_if_supplied():
    private=Path(os.environ.get('BIOSENSOR_PRIVATE_DATA',str(ROOT/'private_data')))
    exp=private/'Data_pFdeR_final_experimental_blocks_20260921_233451.mat'
    ppc=private/'Data_pFdeR_final_batchaware_PPC_core_20260921_225249.mat'
    if not exp.is_file() or not ppc.is_file():
        pytest.skip('Original frozen MAT inputs are private and intentionally absent from public CI')
    import importlib.util
    sp=importlib.util.spec_from_file_location('frozen_feature_figures',SRC)
    module=importlib.util.module_from_spec(sp);sp.loader.exec_module(module)
    E,P=module.load_data(exp,ppc,'R4R4_Exp2')
    assert E.shape==(1000,5) and P.shape==(300,5)
    assert np.median(E[:,1])==pytest.approx(6615.5105185,abs=.01)
    assert np.median(P[:,1])==pytest.approx(7547.4420796,abs=.01)
    E2,P2=module.load_data(exp,ppc,'R4R3_Exp1')
    assert E2.shape==(1000,5) and P2.shape==(300,5)
    assert np.isfinite(E2[:,3]).sum()==862
