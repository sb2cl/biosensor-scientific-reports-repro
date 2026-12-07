"""Corner plots of ALL 11 physical FdeR parameters, preserving posterior pairs."""
import argparse
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from biosensor_repro.posterior import read_posterior, PARAMETERS, LABELS, SCALES


def plot_corner(samples,names,labels,output,seed=20260921,max_scatter=1600):
    rng=np.random.default_rng(seed)
    x=np.asarray(samples,dtype=float)
    if x.ndim!=2:raise ValueError('Expected posterior sample matrix')
    good=np.isfinite(x).all(axis=1)
    x=x[good]
    k=x.shape[1]
    idx=rng.choice(len(x),size=min(max_scatter,len(x)),replace=False)
    fig,ax=plt.subplots(k,k,figsize=(2.25*k,2.25*k),squeeze=False)
    correlations=np.corrcoef(x,rowvar=False)
    for i in range(k):
        for j in range(k):
            a=ax[i,j]
            if i<j:
                a.axis('off')
                a.text(.5,.53,f'r={correlations[i,j]:+.2f}',ha='center',va='center',transform=a.transAxes,fontsize=9)
            elif i==j:
                a.hist(x[:,i],bins=35,density=True,color=plt.get_cmap('tab10')(0),alpha=.55)
                a.axvline(np.median(x[:,i]),color='k',linestyle='--',linewidth=1)
            else:
                a.scatter(x[idx,j],x[idx,i],s=2.8,alpha=.08,color=plt.get_cmap('tab10')(0),rasterized=True)
                a.plot(np.median(x[:,j]),np.median(x[:,i]),marker='+',ms=7,color='k',mew=1)
            if i<k-1:a.tick_params(labelbottom=False)
            else:a.set_xlabel(labels[j],fontsize=10)
            if j>0:a.tick_params(labelleft=False)
            elif i>0:a.set_ylabel(labels[i],fontsize=10)
            a.tick_params(labelsize=7)
    fig.suptitle(f'FdeR physical-parameter posterior · {len(x):,} draws',fontsize=16,y=0.995)
    fig.subplots_adjust(left=.085,right=.985,bottom=.07,top=.978,wspace=.07,hspace=.07)
    output=Path(output)
    output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(output,dpi=165)
    plt.close(fig)
    return correlations


def run(mat,out,seed=20260921):
    x=read_posterior(mat)
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    for j,s in enumerate(SCALES):x[:,j]*=s
    results={}
    groups={'all_11':list(range(11)), 'kinetic_regulation':list(range(8)), 'observation_and_context':[3,7,8,9,10]}
    for title,inds in groups.items():
        corr=plot_corner(x[:,inds],[PARAMETERS[j] for j in inds],[LABELS[j] for j in inds],out/f'FdeR_posterior_corner_{title}.png',seed)
        results[title]=corr
    pd.DataFrame(x,columns=PARAMETERS).describe(percentiles=[.025,.5,.975]).to_csv(out/'FdeR_posterior_summary_display_units.csv')
    # Correlation must be calculated using *same complete draws*, not independent marginals.
    pd.DataFrame(np.corrcoef(x,rowvar=False),index=PARAMETERS,columns=PARAMETERS).to_csv(out/'FdeR_posterior_correlations.csv')
    print('Posterior draws',len(x),'output dir',out)
    return results

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--posterior',type=Path,required=True)
    p.add_argument('--out',type=Path,default=Path('outputs/private/posterior_corner'))
    args=p.parse_args()
    run(args.posterior,args.out)
