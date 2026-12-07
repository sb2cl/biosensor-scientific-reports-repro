"""Replot saved complete posterior FdeR dose curves on linear and log y axes.

Example:
  python python/scripts/plot_saved_posterior_dose_curves.py --csv outputs/private/ensemble/FdeR_frozen_posterior_ODE_draws.csv --out outputs/private/ensemble

Reuses the full draw ID, does not recompute the ODE or synthesize new draws.
Only 3 curves => show their range, NOT a 95% credible interval.
With >=20 curves => optionally show empirical 50% and 95% quantile bands,
explicitly labelled as pointwise bands of the *shown* draw subset.
"""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def run(csv,out):
    d=pd.read_csv(csv)
    needed={'experiment','series','posterior_draw','dose_uM','MEFL_per_part'}
    if not needed.issubset(d.columns):
        raise ValueError(f'Expected columns {sorted(needed)}')
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    fig,axes=plt.subplots(2,2,figsize=(11.5,8),constrained_layout=True)
    panels=[(1,'R4R3'),(1,'R3R3'),(2,'R4R3'),(2,'R4R4')]
    for ax,(experiment,design) in zip(axes.flat,panels):
        one=d[(d.experiment==experiment)&(d.series==design)]
        mat=one.pivot(index='posterior_draw',columns='dose_uM',values='MEFL_per_part')
        if mat.isna().any().any():raise ValueError('Incomplete posterior dose curve; no mixing allowed')
        x=mat.columns.to_numpy(float)
        ys=mat.to_numpy(float)
        for y in ys:ax.plot(x,y,color='C0',alpha=.16,lw=.9)
        ax.plot(x,np.median(ys,axis=0),color='C1',lw=2.3,label='Median of shown curves')
        if len(ys)>=20:
            ax.fill_between(x,np.quantile(ys,.025,axis=0),np.quantile(ys,.975,axis=0),
                            color='C1',alpha=.11,label='95% band of shown subset')
            ax.fill_between(x,np.quantile(ys,.25,axis=0),np.quantile(ys,.75,axis=0),
                            color='C1',alpha=.23,label='50% band of shown subset')
        elif len(ys)>1:
            ax.fill_between(x,np.min(ys,axis=0),np.max(ys,axis=0),
                            color='C1',alpha=.13,label='Range of shown curves')
        ax.set_title(f'Exp{experiment} · {design}')
        ax.set_xlabel('Naringenin (µM)');ax.set_ylabel('GFP (MEFL/Part)')
        ax.grid(alpha=.2)
        ax.legend(loc='best',fontsize=8,frameon=False)
    n=len(d[(d.experiment==1)&(d.series=='R4R3')].posterior_draw.unique())
    fig.suptitle(f'FdeR ODE posterior dose curves · {n} complete draws · LINEAR Y\n'
                 'Individual curves light; median of shown curves dark',fontsize=12)
    files=[]
    for suffix in ('png','svg'):
        f=out/f'FdeR_posterior_dose_curves_linear_y.{suffix}'
        fig.savefig(f,dpi=220);files.append(f)
    vals=d.MEFL_per_part.to_numpy(float)
    if np.any(~np.isfinite(vals)) or np.any(vals<=0):
        raise ValueError('Log y requires strictly positive modeled fluorescence')
    for a in axes.flat:
        a.set_yscale('log')
        a.set_ylabel('GFP (MEFL/Part, log y)')
    fig.suptitle(f'FdeR ODE posterior dose curves · {n} complete draws · LOG Y\n'
                 'Individual curves light; median of shown curves dark',fontsize=12)
    for suffix in ('png','svg'):
        f=out/f'FdeR_posterior_dose_curves_log_y.{suffix}'
        fig.savefig(f,dpi=220);files.append(f)
    plt.close(fig)
    return files

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--csv',type=Path,required=True)
    p.add_argument('--out',type=Path,default=Path('outputs/private/ensemble'))
    args=p.parse_args()
    for f in run(args.csv,args.out):print('Saved',f)
