"""Full-state time-domain diagnostics for the frozen 11-parameter FdeR ODE.

This is a read-only Python port of the MATLAB local_model in
logPosterior_primary_batchaware_meanwindow.m.  No parameters are estimated.
Stage 0 (960-minute numerical initialization) and the two instrument-based
state resets at stages 1 and 2 are preserved.  The experimental background
is not injected into any state or derived production rate.
"""
from dataclasses import dataclass
import numpy as np
from .fder_model import _solve, read_frozen_context, curve_from_draw


@dataclass
class StateTrajectory:
    experiment: int
    design: str
    dose_uM: float
    time_min: np.ndarray
    states: np.ndarray  # F, A, G, C, E
    values: dict
    induction_time_min: float
    window_min: tuple
    pre_time_min: np.ndarray
    pre_states: np.ndarray
    pre_values: dict


def diagnostic_variables(t, z, growth_t, growth_v, parameters, constants, tf_factor, out_factor, volume):
    """Compute *algebraic* signals, not additional states, at simulated time points."""
    t=np.asarray(t,dtype=float)
    z=np.asarray(z,dtype=float)
    if z.shape != (len(t),5):
        raise ValueError('States must have columns [FdeR, Nar_in, GFP, particles, Nar_out]')
    eta,kG,kdNar,beta,nNar,KI,gamma,rho0,B1,B2,cK2=np.asarray(parameters,float)
    F,A,G,C,E=z.T
    Fpos=np.maximum(F,0)
    Apos=np.maximum(A,0)
    Epos=np.maximum(E,0)
    mupm=np.interp(t,np.asarray(growth_t,float),np.asarray(growth_v,float))
    F_nM=Fpos*constants['molec_to_nM']
    A_uM=Apos*constants['molec_to_uM']
    E_uM=Epos*(1e6/(constants['nA']*volume))
    eps=np.finfo(float).eps
    activation=A_uM**nNar/(kdNar**nNar+A_uM**nNar+eps)
    f_active=rho0+(1-rho0)*activation
    F_active=F_nM*f_active
    hprom=F_active/(constants['kdfO_gauge']+F_active+eps)
    capacity=1/(1+(F_nM/constants['kdfO_gauge']/KI))
    pfdeo=beta+(1-beta)*hprom*capacity
    mr=constants['CN']*constants['omega_J23106']/(constants['dmR']+mupm)
    fproduction=eta*constants['kdfO_gauge']*tf_factor*mr
    gproduction=kG*out_factor*constants['CN']/(constants['dmg']+mupm)*pfdeo
    return {
        'FdeR_molecules_per_cell':F,
        'FdeR_nM':F_nM,
        'FdeR_active_nM':F_active,
        'Nar_in_uM':A_uM,
        'Nar_out_uM':E_uM,
        'GFP_MEFL_per_part':G,
        'cell_particles':C,
        'induced_fraction':activation,
        'PfdeO_activity':pfdeo,
        'TFcapacity':capacity,
        'FdeR_production_per_min':fproduction,
        'GFP_production_MEFL_per_part_per_min':gproduction,
        'growth_rate_per_h':60*mupm,
    }


def simulate_fder_states(parameters, context, experiment=1, design='R4R3', doses=(0,100,250,1400)):
    """Return full stage-1 and stage-2 trajectories, one per inducer dose.

    MATLAB-style experiment/dose-specific growth input and stage reset are
    conserved. All doses of one design share pre-induction states.
    """
    parameters=np.asarray(parameters,dtype=float).ravel()
    if parameters.size!=11:raise ValueError('Expected 11 physical parameters')
    if design not in ('R4R3','R3R3','R4R4','R3R4'):raise ValueError('Unknown construct')
    e=context.exp[int(experiment)]
    constants=context.params
    q=context.qR4
    tf_factor=q if design[1]=='4' else q**(1-parameters[6])
    out_factor=q if design[3]=='4' else 1
    p=parameters.copy()
    if int(experiment)==2:p[2]*=parameters[10]
    y_init=e.initial.copy()
    y_init[3]=1
    y0=_solve(e.Texp0,e.Gexp0,e.Texp0[0],e.Texp0[-1],y_init,p,constants,
              constants['Vext_0'],tf_factor,out_factor,[e.Texp0[-1]])[-1].copy()
    y0[3]=e.parti_initial
    y0[2]=e.gfp_initial
    xpre=_solve(e.Texp1,e.Gexp1,e.Texp1[0],e.Texp1[-1],y0,p,constants,
                constants['Vext_plate'],tf_factor,out_factor,e.Texp1)
    yind=xpre[-1].copy()
    yind[3]=e.parti_induction
    yind[2]=e.gfp_induction
    pre=diagnostic_variables(e.Texp1,xpre,e.Texp1,e.Gexp1,p,constants,tf_factor,
                             out_factor,constants['Vext_plate'])
    output=[]
    for dose in doses:
        dose=float(dose)
        if dose<0:raise ValueError('Negative inducer dose')
        init=yind.copy()
        init[4]=dose*constants['nar_to_molec']
        xpost=_solve(e.Texp2,e.Gexp2,e.Texp2[0],e.Texp2[-1],init,p,constants,
                     constants['Vext_plate'],tf_factor,out_factor,e.Texp2)
        derived=diagnostic_variables(e.Texp2,xpost,e.Texp2,e.Gexp2,p,constants,
                                     tf_factor,out_factor,constants['Vext_plate'])
        tcomb=np.concatenate((e.Texp1[:-1],e.Texp2))
        # Actual frozen observation times are the concatenated stage-1/stage-2
        # grid, with 1-based inclusive indices [72,108].
        start=float(tcomb[e.obs_start])
        end=float(tcomb[e.obs_end-1])
        output.append(StateTrajectory(int(experiment),design,dose,e.Texp2.copy(),xpost,
                     derived,float(e.Texp2[0]),(start,end),e.Texp1.copy(),xpre.copy(),pre))
    return output
