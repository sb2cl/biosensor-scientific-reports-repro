"""Plots the five-state frozen FdeR ODE and its algebraic regulation signals.

Works on the ORIGINAL v7.3 11D posterior MAT (read only). Example:
python python/scripts/plot_fder_full_dynamics.py --posterior private_data/Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat --experiment 1 --design R4R3 --out outputs/private/dynamics
"""
import argparse
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from biosensor_repro.posterior import read_posterior
from biosensor_repro.fder_model import read_frozen_context
from biosensor_repro.fder_dynamics import simulate_fder_states

PLOTS=[
    ('FdeR_molecules_per_cell','FdeR state (gauge-dependent)','Molecules/cell'),
    ('FdeR_active_nM','Active FdeR (effective)','nM'),
    ('Nar_in_uM','Intracellular naringenin','µM'),
    ('Nar_out_uM','Extracellular naringenin','µM'),
    ('GFP_MEFL_per_part','GFP reporter state','MEFL/Part'),
    ('cell_particles','Equivalent-particle population','Particles/well'),
    ('induced_fraction','Ligand-dependent TF activation','Fraction'),
    ('PfdeO_activity','PfdeO activity','Relative activity'),
    ('TFcapacity','TF capacity factor','Fraction'),
    ('FdeR_production_per_min','Regulator production','Molecules/cell/min'),
    ('GFP_production_MEFL_per_part_per_min','GFP production','MEFL/Part/min'),
    ('growth_rate_per_h','Measured growth input','h$^{-1}$'),
]


def plot_full(trajectories,out,plot_hours=12,log_y=False):
    if not trajectories:raise ValueError('Missing model trajectories')
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    exp=trajectories[0].experiment
    design=trajectories[0].design
    # Times are minutes since stage-1 start. Stage-2 starts at 60 min.
    origin=trajectories[0].induction_time_min
    window=np.asarray(trajectories[0].window_min)-origin
    fig,axes=plt.subplots(3,4,figsize=(17,11),constrained_layout=True)
    colors=plt.get_cmap('viridis')(np.linspace(.1,.9,len(trajectories)))
    for a,(key,title,unit) in zip(axes.flat,PLOTS):
        if key in ['FdeR_molecules_per_cell','cell_particles','TFcapacity','FdeR_production_per_min','growth_rate_per_h']:
            # These signals are dose-independent in this model; show just one.
            samples=trajectories[:1]
            my_colors=['#374151']
        else:
            samples=trajectories
            my_colors=colors
        for curve,col in zip(samples,my_colors):
            t=(curve.time_min-origin)/60.
            sel=(t>=0)&(t<=plot_hours)
            if not np.any(sel):continue
            v=np.asarray(curve.values[key],dtype=float)[sel]
            a.plot(t[sel],v,linewidth=1.65 if len(samples)>1 else 2,color=col,
                   label=f'{curve.dose_uM:g} µM')
        a.set_title(title,fontsize=11,pad=8)
        a.set_ylabel(unit,fontsize=9)
        a.set_xlabel('Time after induction (h)',fontsize=9)
        a.set_xlim(0,plot_hours)
        a.grid(alpha=.2)
        a.axvspan(window[0]/60,window[1]/60,color='#cbd5e1',alpha=.2,zorder=0)
        a.axvline(0,color='#6b7280',lw=.8,ls='--')
        a.tick_params(labelsize=8)
        if log_y and key!='growth_rate_per_h':
            values=np.concatenate([np.asarray(curve.values[key],float) for curve in samples])
            positive=values[values>0]
            if len(positive):
                if np.all(values>0):
                    # Genuine logarithmic y for strictly positive model variables.
                    a.set_yscale('log')
                else:
                    # Zero-dose ligand has an EXACT 0; keep this 0 by using
                    # symlog, not an invented additive offset or epsilon.
                    linthresh=max(np.quantile(positive,.05)*.35,np.max(positive)*1e-8,1e-12)
                    a.set_yscale('symlog',linthresh=linthresh,linscale=.65)
                    if np.all(values>=0):a.set_ylim(bottom=0)
        elif log_y and key=='growth_rate_per_h':
            # Measured growth may cross zero: a log transform is inappropriate.
            a.text(.03,.97,'linear (growth may be negative)',fontsize=7,
                   va='top',transform=a.transAxes)
    handles=[plt.Line2D([0],[0],color=c,lw=2,label=f'{tr.dose_uM:g} µM') for tr,c in zip(trajectories,colors)]
    fig.legend(handles=handles,loc='outside upper center',ncol=len(handles),frameon=False,
               bbox_to_anchor=(.5,1.035),fontsize=10)
    mode='LOG Y (symlog for zero-valued species)' if log_y else 'LINEAR Y'
    fig.suptitle(f'FdeR five-state digital twin · Exp{exp} {design} · {mode}\n'
                 'Posterior marginal-median parameters; grey: observation window; no refit',
                 fontsize=15)
    suffix='symlog_y' if log_y else 'linear_y'
    stem=out/f'FdeR_model_Exp{exp}_{design}_full_dynamics_{suffix}'
    fig.savefig(stem.with_suffix('.png'),dpi=200,bbox_inches='tight')
    fig.savefig(stem.with_suffix('.svg'),bbox_inches='tight')
    plt.close(fig)
    return [stem.with_suffix('.png'),stem.with_suffix('.svg')]


def run(mat,out,experiment=1,design='R4R3',doses=(0,100,250,1400),hours=12):
    samples=read_posterior(mat)
    context=read_frozen_context(mat)
    theta=np.median(samples,axis=0)
    traj=simulate_fder_states(theta,context,experiment=experiment,design=design,doses=doses)
    paths=plot_full(traj,out,plot_hours=hours,log_y=False)
    paths+=plot_full(traj,out,plot_hours=hours,log_y=True)
    return paths

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--posterior',type=Path,required=True)
    p.add_argument('--out',type=Path,default=Path('outputs/private/dynamics'))
    p.add_argument('--experiment',type=int,choices=[1,2],default=1)
    p.add_argument('--design',choices=['R4R3','R3R3','R4R4','R3R4'],default='R4R3')
    p.add_argument('--doses',type=float,nargs='+',default=[0,100,250,1400])
    p.add_argument('--hours',type=float,default=12)
    args=p.parse_args()
    for file in run(args.posterior,args.out,args.experiment,args.design,args.doses,args.hours):print('Saved',file)
