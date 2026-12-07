"""Re-simulate genuine complete posterior curves with the final FdeR 5-state ODE.

Example:
  python python/scripts/plot_posterior_ensemble.py --posterior private_data/Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat --draws 30 --out outputs/private/ensemble

Posterior spread is parameter uncertainty conditional on frozen model, *not* predictive
observation noise. The `--draws` limit is intentional for reasonable Codespaces cost.
"""
import argparse
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from biosensor_repro.posterior import read_posterior
from biosensor_repro.fder_model import read_frozen_context,curve_from_draw


def generate(mat,out,draws=3,seed=20260921,ppc_mat=None):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    samples=read_posterior(mat)
    c=read_frozen_context(mat)
    if ppc_mat is not None:
        # These 300 parameter draws already passed the original MATLAB PPC pipeline.
        with h5py.File(ppc_mat,'r') as f:
            if 'XppcValid' not in f:raise KeyError('Expected XppcValid in archived PPC MAT')
            available=np.asarray(f['XppcValid'],dtype=float).T
        # First PPC draws follow the fixed original MATLAB random permutation.
        selected=available[:min(draws,len(available))]
        identifiers=np.arange(len(selected))
        source='frozen MATLAB PPC subset'
    else:
        ids=np.random.default_rng(seed).choice(len(samples),size=min(draws,len(samples)),replace=False)
        selected=samples[ids]
        identifiers=ids
        source='reselected full posterior (may be slow for extreme parameter draws)'
    panels=[(1,'R4R3'),(1,'R3R3'),(2,'R4R3'),(2,'R4R4')]
    fig,axes=plt.subplots(2,2,figsize=(12,8),constrained_layout=True)
    rows=[]
    for ax,(exp,design) in zip(axes.flat,panels):
        ys=[]; x=None
        for j,(i,xdraw) in enumerate(zip(identifiers,selected)):
            dose,y=curve_from_draw(xdraw,c,experiment=exp,design=design)
            print(f"Computed {source}: Exp{exp} {design} curve {j+1}/{len(selected)}",flush=True)
            if x is None:x=dose
            ys.append(y)
            for d,signal in zip(dose,y):
                rows.append(dict(experiment=exp,series=design,posterior_draw=int(i),dose_uM=float(d),MEFL_per_part=float(signal)))
        yy=np.asarray(ys)
        # Every drawn curve remains a complete dose response; use paired entries for all doses.
        for y in yy:ax.plot(x,y,linewidth=.9,alpha=.12,color=plt.get_cmap('tab10')(0))
        ax.plot(x,np.median(yy,axis=0),color=plt.get_cmap('tab10')(1),lw=2.7,label='Posterior median')
        if len(yy)>=20:
            ax.fill_between(x,np.quantile(yy,.025,axis=0),np.quantile(yy,.975,axis=0),alpha=.18,color=plt.get_cmap('tab10')(1),label='Pointwise 95% of selected subset')
        elif len(yy)>1:
            ax.fill_between(x,np.min(yy,axis=0),np.max(yy,axis=0),alpha=.14,color=plt.get_cmap('tab10')(1),label='Range of illustrated draws')
        ax.set_title(f'Experiment {exp} · {design}')
        ax.set_xlabel('Naringenin (µM)');ax.set_ylabel('GFP (MEFL/Part)')
        ax.grid(alpha=.2)
        ax.legend(loc='best',fontsize=8,frameon=False)
    fig.suptitle(f'FdeR frozen 11D posterior · {len(selected)} illustrative whole-draw ODE simulations\nThin lines: individual draws; thick: median of shown curves',fontsize=12)
    fig.savefig(out/'FdeR_frozen_posterior_ODE_spaghetti.png',dpi=220)
    fig.savefig(out/'FdeR_frozen_posterior_ODE_spaghetti.svg')
    if np.min([row['MEFL_per_part'] for row in rows])>0:
        for ax in axes.flat:
            ax.set_yscale('log')
            ax.set_ylabel('GFP (MEFL/Part, log y)')
        fig.savefig(out/'FdeR_frozen_posterior_ODE_spaghetti_log_y.png',dpi=220)
        fig.savefig(out/'FdeR_frozen_posterior_ODE_spaghetti_log_y.svg')
    plt.close(fig)
    pd.DataFrame(rows).to_csv(out/'FdeR_frozen_posterior_ODE_draws.csv',index=False)
    print('Saved',out,'curves',len(selected)*4,'simulated dose points',len(rows))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--posterior',type=Path,required=True)
    p.add_argument('--draws',type=int,default=3)
    p.add_argument('--ppc',type=Path,help='Optional MATLAB-validated 300-draw PPC file (recommended)')
    p.add_argument('--seed',type=int,default=20260921)
    p.add_argument('--out',type=Path,default=Path('outputs/private/ensemble'))
    args=p.parse_args()
    generate(args.posterior,args.out,args.draws,args.seed,args.ppc)
