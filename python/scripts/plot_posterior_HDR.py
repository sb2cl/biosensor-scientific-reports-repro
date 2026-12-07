"""FdeR 11D posterior corner as 50% / 95% joint highest-density regions.

Every pairwise HDR uses ALL 20,000 paired original posterior draws, not a
subsample or unpaired marginal sampling.  A smoothed 2D histogram estimates
joint density and a descending-density integral selects the regions covering
approximately 50% and 95% of the probability mass of that pair's estimate.
It is not a 11-dimensional 50%/95% joint credible volume.
"""
import argparse
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from biosensor_repro.posterior import read_posterior, PARAMETERS, LABELS, SCALES


def highest_density_threshold(density, target):
    """The highest threshold whose above-threshold cells cover >=target mass."""
    v=np.asarray(density,float)
    if np.any(~np.isfinite(v)) or np.any(v<0) or not np.any(v>0):
        raise ValueError('Density must be finite nonnegative and have positive mass')
    if not (0<target<1):raise ValueError('target must be in (0,1)')
    s=np.sort(v.ravel())[::-1]
    cumulative=np.cumsum(s)/s.sum()
    return float(s[min(np.searchsorted(cumulative,target),s.size-1)])


def pair_density(x,y,bins=70):
    """Gaussian-smoothed 2D histogram, with bin widths tied to original units."""
    x=np.asarray(x,float);y=np.asarray(y,float)
    good=np.isfinite(x)&np.isfinite(y)
    x=x[good];y=y[good]
    if len(x)<20:raise ValueError('At least 20 paired finite draws required')
    def bounds(z):
        lo,hi=np.min(z),np.max(z)
        spread=hi-lo
        if spread<=0:raise ValueError('Degenerate posterior marginal')
        return [lo-.045*spread,hi+.045*spread]
    H,ex,ey=np.histogram2d(x,y,bins=int(bins),range=[bounds(x),bounds(y)])
    bx=np.diff(ex)[0];by=np.diff(ey)[0]
    scott=len(x)**(-1/6)  # 2D Scott bandwidth rule, diagonal approximation
    sigx=np.clip(scott*np.std(x,ddof=1)/bx,1.1,7.5)
    sigy=np.clip(scott*np.std(y,ddof=1)/by,1.1,7.5)
    h=gaussian_filter(H,sigma=(sigx,sigy),mode='constant')
    h=h/h.sum()
    lev95=highest_density_threshold(h,.95)
    lev50=highest_density_threshold(h,.50)
    if lev50<=lev95:raise ValueError('Expected nested 50% and 95% HDR regions')
    mass50=float(h[h>=lev50].sum())
    mass95=float(h[h>=lev95].sum())
    cx=(ex[:-1]+ex[1:])/2
    cy=(ey[:-1]+ey[1:])/2
    return cx,cy,h,lev50,lev95,mass50,mass95


def plot_corner_hdr(samples,labels,names,out,bins=70,title='FdeR physical posterior'):
    x=np.asarray(samples,dtype=float)
    good=np.isfinite(x).all(axis=1)
    x=x[good]
    n,k=x.shape
    correlation=np.corrcoef(x,rowvar=False)
    fig,ax=plt.subplots(k,k,figsize=(2.0*k,2.0*k),squeeze=False)
    blue='#255f87'; pale='#dae6ef'; dark='#76a9cd'
    diagcolor='#5783a2'
    metadata=[]
    for i in range(k):
        for j in range(k):
            a=ax[i,j]
            if i<j:
                a.axis('off')
                a.text(.5,.52,f'r = {correlation[i,j]:+.2f}',ha='center',va='center',
                       transform=a.transAxes,fontsize=9,color='#334155')
            elif i==j:
                hist,edges=np.histogram(x[:,i],bins=bins,density=True)
                a.stairs(hist,edges,fill=True,color=diagcolor,alpha=.67,linewidth=.7)
                a.axvline(np.median(x[:,i]),color='#2a3f51',ls='--',linewidth=1)
                q=np.quantile(x[:,i],[.025,.975])
                a.axvline(q[0],color=blue,ls=':',linewidth=.9)
                a.axvline(q[1],color=blue,ls=':',linewidth=.9)
            else:
                cx,cy,h,l50,l95,m50,m95=pair_density(x[:,j],x[:,i],bins=bins)
                # Correct orientation: histogram2d first index is x, second y.
                a.contourf(cx,cy,h.T,levels=[l95,l50,max(h.ravel())*1.001],
                           colors=[pale,dark],alpha=.85,extend='neither')
                a.contour(cx,cy,h.T,levels=[l95,l50],colors=[blue,'#173750'],
                          linewidths=[.9,1.2])
                a.plot(np.median(x[:,j]),np.median(x[:,i]),'+',color='#0f172a',
                       ms=6,mew=1.1)
                metadata.append(dict(x=names[j],y=names[i],n=n,
                                     estimated_HDR50_mass=m50,
                                     estimated_HDR95_mass=m95,
                                     pearson_r=float(correlation[i,j]),
                                     density_method='2D smoothed histogram, Scott diagonal bandwidth'))
            if i<k-1:a.tick_params(labelbottom=False)
            else:a.set_xlabel(labels[j],fontsize=9,labelpad=7)
            if j>0:a.tick_params(labelleft=False)
            elif i>0:a.set_ylabel(labels[i],fontsize=9,labelpad=7)
            a.tick_params(axis='both',labelsize=7,length=2)
            if i>=j:a.grid(alpha=.08)
    fig.suptitle(f'{title} · {n:,} full paired draws',y=.997,fontsize=16)
    legend=[Patch(facecolor=pale,edgecolor=blue,label='95% pairwise HDR'),
            Patch(facecolor=dark,edgecolor='#173750',label='50% pairwise HDR'),
            Line2D([],[],marker='+',ms=7,lw=0,color='#0f172a',label='Pair of marginal medians')]
    fig.legend(handles=legend,loc='upper center',bbox_to_anchor=(.5,.987),ncol=3,frameon=False,fontsize=9)
    fig.subplots_adjust(left=.085,right=.985,bottom=.07,top=.964,wspace=.10,hspace=.10)
    out=Path(out);out.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(out.with_suffix('.png'),dpi=165)
    fig.savefig(out.with_suffix('.svg'))
    plt.close(fig)
    return pd.DataFrame(metadata)


def run(mat,out,bins=70):
    raw=read_posterior(mat)
    x=np.asarray(raw,float)*np.asarray(SCALES,float)
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    names={'all_11':list(range(11)),
           'kinetic_regulation':list(range(8)),
           'observation_and_context':[3,7,8,9,10]}
    audit=[]
    for group,idx in names.items():
        p=out/f'FdeR_posterior_HDR_50_95_{group}'
        tab=plot_corner_hdr(x[:,idx],[LABELS[j] for j in idx],
                            [PARAMETERS[j] for j in idx],p,bins,
                            f'FdeR posterior · {group.replace("_"," ")}')
        tab['panel']=group
        audit.append(tab)
        print('Saved',p.with_suffix('.png'),p.with_suffix('.svg'),flush=True)
    pd.concat(audit,ignore_index=True).to_csv(out/'FdeR_posterior_HDR_pairwise_mass_audit.csv',index=False)
    return out

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--posterior',type=Path,required=True)
    p.add_argument('--out',type=Path,default=Path('outputs/private/HDR'))
    p.add_argument('--bins',type=int,default=70)
    args=p.parse_args()
    run(args.posterior,args.out,args.bins)
