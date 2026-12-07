"""Synthetic-only tests for dose log-y and 50% / 95% HDR graphics."""
import importlib.util
import sys
from pathlib import Path
import numpy as np
import pytest
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'python'))


def load_module(rel, name):
    p=ROOT/rel
    spec=importlib.util.spec_from_file_location(name,p)
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_hdr_50_95_covers_synthetic_joint_mass():
    script=load_module('python/scripts/plot_posterior_HDR.py','hdr1')
    rng=np.random.default_rng(42)
    x=rng.normal(size=3500)
    y=.8*x +.4*rng.normal(size=3500)
    cx,cy,h,l50,l95,m50,m95=script.pair_density(x,y,bins=70)
    assert h.shape==(70,70)
    assert h.sum()==pytest.approx(1.0,abs=1e-10)
    assert l50>l95
    assert .50<=m50<.54
    assert .95<=m95<.98


def test_hdr_all_does_not_subsample(tmp_path):
    script=load_module('python/scripts/plot_posterior_HDR.py','hdr2')
    from scipy.stats import norm
    x=np.random.default_rng(123).normal(size=(2500,3))
    audit=script.plot_corner_hdr(x,[r'$x$',r'$y$',r'$z$'],['x','y','z'],tmp_path/'hdr',bins=50)
    assert len(audit)==3
    assert set(audit['n'])=={2500}
    assert (tmp_path/'hdr.png').is_file()
    assert (tmp_path/'hdr.svg').is_file()


def test_diagnostic_variables_include_five_states_and_control_laws():
    from biosensor_repro.fder_dynamics import diagnostic_variables
    c=dict(molec_to_nM=.83,molec_to_uM=.00083,nA=6.02214076e23,
           CN=35,omega_J23106=.0614,dmR=.23,kdfO_gauge=10000.,dmg=.23)
    t=np.array([60.,120.]); z=np.array([[100.,0.,500.,3e7,0.],
                                        [200.,10000.,700.,3.2e7,120442815200000.]])
    pars=np.array([.067,13.,1200.,.0004,1.6,22.,.85,.0001,428.,894.,.6])
    d=diagnostic_variables(t,z,t,[.0001,.0002],pars,c,.034,1,.0002)
    assert len(d)==13
    assert d['Nar_out_uM'][0]==0
    assert d['Nar_out_uM'][1]==pytest.approx(1.,rel=.0001)
    assert np.all((d['PfdeO_activity']>0)&(d['PfdeO_activity']<1))
    assert np.all((d['TFcapacity']>0)&(d['TFcapacity']<=1))
    assert np.all((d['induced_fraction']>=0)&(d['induced_fraction']<=1))
