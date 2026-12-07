"""Read-only Python port of FdeR 11-parameter 5-state frozen MATLAB simulator.

The equations and stage sequencing follow `logPosterior_primary_batchaware_meanwindow.m`.
This port is NOT the original inference engine; no parameters are fitted here.
"""
from dataclasses import dataclass
from pathlib import Path
import h5py
import numpy as np
from scipy.integrate import solve_ivp
from .posterior import read_posterior

@dataclass
class Experiment:
    Texp0: np.ndarray
    Gexp0: np.ndarray
    Texp1: np.ndarray
    Gexp1: np.ndarray
    Texp2: np.ndarray
    Gexp2: np.ndarray
    doses: np.ndarray
    initial: np.ndarray
    parti_initial: float
    gfp_initial: float
    parti_induction: float
    gfp_induction: float
    obs_start: int
    obs_end: int

@dataclass
class FrozenContext:
    params: dict
    exp: dict
    qR4: float
    source: str


def _getval(group, name):
    arr=np.asarray(group[name],dtype=float).ravel(order='F')
    return float(arr[0]) if arr.size==1 else arr


def read_frozen_context(mat):
    p=Path(mat)
    with h5py.File(p,'r') as f:
        c=f['cfg']
        phys={k:_getval(c['p0'],k) for k in c['p0'].keys() if isinstance(c['p0'][k],h5py.Dataset) and c['p0'][k].attrs.get('MATLAB_class')==b'double' and np.asarray(c['p0'][k]).size==1}
        win=np.asarray(c['obsWindow'],dtype=int).ravel()
        exp={}
        for i in [1,2]:
            gg=c[f'g{i}']
            fields={key:_getval(gg,key) for key in ['Texp0','Gexp0','Texp1','Gexp1','Texp2','Gexp2','induction','Initial','parti_initial','gfp_initial','parti_induction','gfp_induction']}
            # Observations are 1-based inclusive MATLAB indices.
            exp[i]=Experiment(fields['Texp0'],fields['Gexp0'],fields['Texp1'],fields['Gexp1'],fields['Texp2'],fields['Gexp2'],fields['induction'],fields['Initial'],fields['parti_initial'],fields['gfp_initial'],fields['parti_induction'],fields['gfp_induction'],int(win[0])-1,int(win[1]))
        q=float(_getval(c,'qR4_nominal'))
    return FrozenContext(phys,exp,q,p.name)


def _ode(t,z,growth_t,growth_v,pars,settings,volume,tf_factor,out_factor):
    # Exactly one cell population, 5 states: FdeR, intracellular Nar, GFP, cells, extracellular Nar.
    mu=float(np.interp(t,growth_t,growth_v))
    F,A,G,C,E=z
    Fc,Ac,Gc,Ec=(max(F,0.),max(A,0.),max(G,0.),max(E,0.))
    eta,kG,kdNar,beta,nNar,KI,gamma,rho0,B1,B2,cK2=pars
    c=settings
    mr=c['CN']*c['omega_J23106']/(c['dmR']+mu)
    fprod=eta*c['kdfO_gauge']*tf_factor*mr
    Fin_nM=Fc*c['molec_to_nM']
    Nar_uM=Ac*c['molec_to_uM']
    induction=Nar_uM**nNar/(kdNar**nNar+Nar_uM**nNar+np.finfo(float).eps)
    active=Fin_nM*(rho0+(1-rho0)*induction)
    hact=active/(c['kdfO_gauge']+active+np.finfo(float).eps)
    capacity=1/(1+(Fin_nM/c['kdfO_gauge']/KI))  # n_fdeO = mI_TF = 1.
    promoter=beta+(1-beta)*hact*capacity
    gprod=kG*out_factor*c['CN']/(c['dmg']+mu)*promoter
    dx=np.asarray([
        fprod-(c['dR']+mu)*Fc,
        c['D']*c['Vcell']/volume*E-c['D']*Ac-(c['dA']+mu)*Ac,
        gprod-(c['dg']+mu)*Gc,
        mu*C,
        -c['D']*C*c['Vcell']/volume*Ec+c['D']*C*A-c['dAe']*Ec,
    ],dtype=float)
    return dx


def _solve(growth_t,growth_v,start,end,y0,pars,settings,volume,tf_factor,out_factor,t_eval):
    result=solve_ivp(lambda t,y:_ode(t,y,growth_t,growth_v,pars,settings,volume,tf_factor,out_factor),
                     (float(start),float(end)),np.asarray(y0,dtype=float),method='BDF',
                     rtol=1e-6,atol=1e-7,t_eval=np.asarray(t_eval,dtype=float))
    if not result.success:raise RuntimeError(result.message)
    return result.y.T


def curve_from_draw(x,context,experiment=1,design='R4R3',return_timecourses=False,add_background=True):
    """Simulate 11 dose responses, keeping the 37-point observation window and one Be."""
    x=np.asarray(x,float).ravel()
    if x.size!=11:raise ValueError('Expected 11 physical parameters')
    if design not in ['R4R3','R3R3','R4R4','R3R4']:raise ValueError('Unknown construct')
    e=context.exp[experiment]
    q=context.qR4
    tf_factor=q if design[1]=='4' else q**(1-x[6])
    out_factor=q if design[3]=='4' else 1.
    phys=x.copy()
    if experiment==2:phys[2]*=x[10]  # cK2 applies to the intracellular ligand activation scale.
    p=context.params
    stage0=e.initial.copy()
    stage0[3]=1.0
    z0=_solve(e.Texp0,e.Gexp0,e.Texp0[0],e.Texp0[-1],stage0,phys,p,p['Vext_0'],tf_factor,out_factor,[e.Texp0[-1]])[-1].copy()
    z0[3]=e.parti_initial
    z0[2]=e.gfp_initial
    x1=_solve(e.Texp1,e.Gexp1,e.Texp1[0],e.Texp1[-1],z0,phys,p,p['Vext_plate'],tf_factor,out_factor,e.Texp1)
    z1=x1[-1].copy()
    z1[3]=e.parti_induction
    z1[2]=e.gfp_induction
    traces=[]
    for dose in e.doses:
        z2=z1.copy()
        z2[4]=float(dose)*p['nar_to_molec']
        x2=_solve(e.Texp2,e.Gexp2,e.Texp2[0],e.Texp2[-1],z2,phys,p,p['Vext_plate'],tf_factor,out_factor,e.Texp2)
        yy=np.concatenate((x1[:-1,2],x2[:,2]))
        if e.obs_end>yy.size:raise ValueError('Observation window extends beyond simulated curve')
        traces.append(yy)
    traces=np.asarray(traces)
    background=x[8] if experiment==1 else x[9]
    dose_mean=traces[:,e.obs_start:e.obs_end].mean(axis=1)
    if add_background:dose_mean+=background
    if return_timecourses:
        return e.doses.copy(),dose_mean.copy(),np.concatenate((e.Texp1[:-1],e.Texp2)),traces
    return e.doses.copy(),dose_mean.copy()
