#!/usr/bin/env python3
"""Frozen 2026-09-21 FdeR experimental bootstrap vs posterior PPC feature clouds.

Reads two ORIGINAL MATLAB v7.3 MAT results. It does NOT re-run VBMC,
re-extract features, refit Hill curves, or simulate any ODEs.

This produces compact 5-feature corner figures with 50% and 95% empirical
2D KDE highest-density regions (HDR) and diagonal marginal KDEs.

Controls:
 - experimental draws are 1,000 per construct (joint within-construct rows)
 - model PPC samples are 300 per construct (paired within each posterior draw)
 - kNN or Gaussian assumptions do not define the 50/95 contours; KDE does
 - observed and predictive features must refer to the SAME construct and batch
 - files contain private research results and must not go into a public repo
"""
from __future__ import annotations
import argparse
import csv
from pathlib import Path
import numpy as np
import h5py
from scipy.stats import gaussian_kde
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, FuncFormatter

FEATURES=['Leakiness','DynamicRange','EC50','Sensitivity_max','Hill_coefficient']
LABELS=[r'$\log_{10}\,L$',r'$\log_{10}\,\Delta G$',r'$\log_{10}\,EC_{50}$',r'$\log_{10}\,S_{\max}$',r'$n_H$']
BLOCKS={'R4R3_Exp1':'P41','R3R3_Exp1':'P31','R4R3_Exp2':'P42','R4R4_Exp2':'P44'}
COL_EXP='#bb4553';COL_MOD='#2878a4'


def load_data(experimental_mat, ppc_mat, block):
    with h5py.File(experimental_mat) as mat:
        g=mat['blocks'][block]['stats']['Bootstrap']
        E=np.column_stack([np.asarray(g[k]).ravel() for k in FEATURES])
    with h5py.File(ppc_mat) as mat:
        P=np.asarray(mat[BLOCKS[block]]).T
    if E.shape[1]!=5 or P.shape[1]!=5:
        raise ValueError(f'Feature matrix shape unexpected: {E.shape}, {P.shape}')
    if len(E)<100 or len(P)<100: raise ValueError(f'Too few source draws in {block}')
    # DO NOT condition primary-feature marginals on valid secondary Smax.
    # In R4R3 Exp1, 138/1000 Smax draws are invalid (n_H<1 derivative near 0).
    # All 1000 must still contribute to basal, dynamic range, and EC50.
    return E,P


def transformed(F):
    out=np.asarray(F).copy()
    with np.errstate(divide='ignore',invalid='ignore'):
        out[:,:4]=np.log10(np.where(out[:,:4]>0,out[:,:4],np.nan))
    out[~np.isfinite(out)]=np.nan
    return out


def density1d(x,grid):
    try: return gaussian_kde(x)(grid)
    except (ValueError,np.linalg.LinAlgError): return np.zeros_like(grid)


def hdr_levels(kde,xx,yy):
    pts=np.vstack([xx.ravel(),yy.ravel()]);zz=kde(pts).reshape(xx.shape)
    # Integrate the smoothed density over the plotted plane using cell area.
    area=(xx[0,1]-xx[0,0])*(yy[1,0]-yy[0,0])
    values=np.sort(zz.ravel())[::-1]
    cum=np.cumsum(values*area)
    if cum[-1]<0.9505:
        raise ValueError('Grid does not cover 95% of the KDE mass')
    l50=values[min(len(values)-1,np.searchsorted(cum,.5))]
    l95=values[min(len(values)-1,np.searchsorted(cum,.95))]
    return zz,float(l50),float(l95)


def role(block,feat):
    if feat in ['Sensitivity_max','Hill_coefficient']: return 'HELD-OUT diagnostic'
    if block in ['R4R3_Exp1','R3R3_Exp1']:
        return 'USED in likelihood (absolute or within-plate contrast)'
    if block=='R4R3_Exp2' and feat in ['Leakiness','EC50']:
        return 'USED in likelihood'
    if block=='R4R4_Exp2' and feat=='Leakiness':
        return 'USED in likelihood (within-plate contrast)'
    return 'HELD-OUT predictive check'


def safe_corr(x,y):
    valid=np.isfinite(x)&np.isfinite(y)
    x,y=x[valid],y[valid]
    if len(x)<10 or np.std(x)<1e-12 or np.std(y)<1e-12:return np.nan
    return float(np.corrcoef(x,y)[0,1])


def make_figure(E,P,block,outstem):
    XE,XP=transformed(E),transformed(P)
    fig,ax=plt.subplots(5,5,figsize=(14.5,13.2),layout='constrained')
    fig.suptitle(f'FdeR {block} | frozen Sept 2026 bootstrap vs posterior PPC', fontsize=16)
    limits=[]
    for k in range(5):
        u=np.concatenate([XE[:,k],XP[:,k]])
        u=u[np.isfinite(u)]
        a,b=np.quantile(u,[.001,.999]);pad=max((b-a)*0.20,0.008)
        limits.append((a-pad,b+pad))
    for i in range(5):
        for j in range(5):
            a=ax[i,j]
            a.tick_params(labelsize=7)
            if i==j:
                x=np.linspace(*limits[j],350)
                de=density1d(XE[np.isfinite(XE[:,j]),j],x)
                dp=density1d(XP[np.isfinite(XP[:,j]),j],x)
                a.plot(x,de,color=COL_EXP,lw=1.5)
                a.plot(x,dp,color=COL_MOD,lw=1.5)
                a.axvline(np.nanmedian(XE[:,j]),color=COL_EXP,lw=.8,ls='--')
                a.axvline(np.nanmedian(XP[:,j]),color=COL_MOD,lw=.8,ls='--')
                if i==0: a.set_title(FEATURES[j].replace('_',' '),fontsize=11)
                a.set_xlim(*limits[j]);a.yaxis.set_major_locator(MaxNLocator(3))
            elif i>j:
                xg=np.linspace(*limits[j],100); yg=np.linspace(*limits[i],100)
                xx,yy=np.meshgrid(xg,yg)
                for F,c,ls in [(XE,COL_EXP,'solid'),(XP,COL_MOD,'dashed')]:
                    valid=np.all(np.isfinite(F[:,[j,i]]),axis=1)
                    xy=F[valid][:,[j,i]].T
                    try:
                        kd=gaussian_kde(xy)
                        zz,l50,l95=hdr_levels(kd,xx,yy)
                        if l95 < l50:
                            a.contour(xx,yy,zz,levels=[l95,l50],colors=[c],linestyles=ls,linewidths=[1.0,1.9])
                    except (ValueError,np.linalg.LinAlgError) as err:
                        print('WARN: KDE could not be calculated',block,FEATURES[j],FEATURES[i],err)
                a.scatter(np.nanmedian(XE[:,j]),np.nanmedian(XE[:,i]),c=COL_EXP,s=12,marker='o',zorder=4)
                a.scatter(np.nanmedian(XP[:,j]),np.nanmedian(XP[:,i]),c=COL_MOD,s=16,marker='D',zorder=4)
                a.set_xlim(*limits[j]);a.set_ylim(*limits[i])
            else:
                a.set_facecolor('#f6f7f8')
                re=safe_corr(XE[:,j],XE[:,i]);rp=safe_corr(XP[:,j],XP[:,i])
                a.text(.5,.62,f'exp  r={re:+.2f}',color=COL_EXP,ha='center',va='center',transform=a.transAxes,fontsize=9)
                a.text(.5,.39,f'PPC r={rp:+.2f}',color=COL_MOD,ha='center',va='center',transform=a.transAxes,fontsize=9)
                a.set_xticks([]);a.set_yticks([])
            if i==4:a.set_xlabel(LABELS[j],fontsize=9)
            if j==0 and i>0:a.set_ylabel(LABELS[i],fontsize=9)
            if i<4 and i>=j:a.tick_params(labelbottom=False)
            if j>0 and i>j:a.tick_params(labelleft=False)
    handles=[Line2D([0],[0],color=COL_EXP,lw=2,label=f'Experimental bootstrap (n<= {len(E)})'),
             Line2D([0],[0],color=COL_MOD,lw=2,ls='--',label=f'Posterior PPC (n<= {len(P)})')]
    fig.legend(handles=handles,loc='outside lower center',ncol=2,fontsize=10)
    fig.savefig(f'{outstem}.png',dpi=180,bbox_inches='tight')
    fig.savefig(f'{outstem}.svg',bbox_inches='tight')
    plt.close(fig)


def make_summary_panels(datasets,filename):
    """Four-context author-facing comparison: robust 95% intervals with honest scaling.

    Physical-unit horizontal axes have *individual scales in every facet*.
    Extended padding avoids clipped or exaggerated differences. The role of each
    displayed *feature* is tagged, including withheld checks.
    """
    columns=[('Leakiness','Basal\n(MEFL/Part)'),('DynamicRange','Dynamic range\n(10³ MEFL/Part)'),
             ('EC50','EC50\n(µM)'),('Sensitivity_max','Max slope\n(MEFL/Part/µM)'),
             ('Hill_coefficient','Hill coefficient\n(dimensionless)')]
    fig,axes=plt.subplots(4,5,figsize=(17.2,10.7))
    fig.subplots_adjust(left=.095,right=.987,top=.905,bottom=.135,hspace=.30,wspace=.20)
    for row,(block,E,P) in enumerate(datasets):
        for col,(feature,label) in enumerate(columns):
            ax=axes[row,col]
            ex=E[np.isfinite(E[:,col]) & (E[:,col]>0),col]
            po=P[np.isfinite(P[:,col]) & (P[:,col]>0),col]
            e=np.quantile(ex,[.025,.5,.975]);p=np.quantile(po,[.025,.5,.975])
            lo=min(e[0],p[0],e[1],p[1]);hi=max(e[2],p[2],e[1],p[1]);
            extent=max(hi-lo, max(abs(float(e[1])),abs(float(p[1])))*0.004, 1.e-6)
            pad=.34*extent
            ax.plot([e[0],e[2]],[1,1],color=COL_EXP,lw=3.1,solid_capstyle='round')
            ax.plot([p[0],p[2]],[0,0],color=COL_MOD,lw=3.1,solid_capstyle='round')
            ax.scatter([e[1],p[1]],[1,0],c=[COL_EXP,COL_MOD],s=35,zorder=3)
            ax.set_xlim(lo-pad,hi+pad)
            ax.set_ylim(-.48,1.48)
            ax.set_yticks([0,1] if col==0 else [])
            if col==0:ax.set_yticklabels(['Model PPC','Exp. bootstrap'],fontsize=9)
            ax.grid(axis='x',alpha=.14)
            ax.tick_params(axis='x',labelsize=9)
            if col==1:ax.xaxis.set_major_formatter(FuncFormatter(lambda v,pos: f'{v/1000:.0f}'))
            if row==0:ax.set_title(label,fontsize=11)
            if col==0:ax.set_ylabel(block,fontsize=10)
            is_held=role(block,feature).startswith('HELD')
            if is_held:
                ax.set_facecolor('#fcf7f2')
                ax.text(.98,.95,'WITHHELD' if 'predictive' in role(block,feature) else 'DIAGNOSTIC',
                        transform=ax.transAxes,ha='right',va='top',fontsize=6.9,color='#976d4a')
            else:ax.set_facecolor('#fafbfc')
            if feature=='DynamicRange' and block=='R4R4_Exp2':
                relative=(p[1]/e[1]-1)*100
                ax.text(.02,.05,f'{e[1]:,.0f} exp.  |  {p[1]:,.0f} PPC  (+{relative:.1f}%)',
                        transform=ax.transAxes,fontsize=7.6,va='bottom',ha='left',color='#613e3e',
                        bbox=dict(boxstyle='round,pad=.2',fc='white',ec='none',alpha=.86))
    fig.suptitle('Experimental bootstrap vs frozen-model posterior predictive features',fontsize=15,y=.975)
    fig.text(.5,.055,'Each panel uses its own x-range. Points: medians; lines: central 95% marginal intervals.\n'
             'Tan panels show features not directly used in the likelihood. R4R4 DR: 6,616 vs 7,547 MEFL/Part; nominal PPC excludes independent qOUT uncertainty.',
             ha='center',va='bottom',fontsize=9,color='#45515b')
    fig.savefig(f'{filename}.png',dpi=240,bbox_inches='tight',pad_inches=.14)
    fig.savefig(f'{filename}.svg',bbox_inches='tight',pad_inches=.14)
    plt.close(fig)


def main():
    pa=argparse.ArgumentParser(description=__doc__)
    pa.add_argument('--experimental-mat',required=True,type=Path)
    pa.add_argument('--ppc-mat',required=True,type=Path)
    pa.add_argument('--out',required=True,type=Path)
    args=pa.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    records=[];datasets=[]
    for block in BLOCKS:
        E,P=load_data(args.experimental_mat,args.ppc_mat,block)
        datasets.append((block,E,P))
        make_figure(E,P,block,args.out/f'{block}_final_feature_corner_HDR')
        for col,fname in enumerate(FEATURES):
            ex=E[np.isfinite(E[:,col]) & (E[:,col]>0),col]
            po=P[np.isfinite(P[:,col]) & (P[:,col]>0),col]
            e=np.quantile(ex,[.025,.5,.975]);p=np.quantile(po,[.025,.5,.975]);
            records.append(dict(Block=block,Feature=fname,Role=role(block,fname),nExperimental=len(ex),nPPC=len(po),
              ExpMedian=e[1],ExpCI2p5=e[0],ExpCI97p5=e[2],PPCMedian=p[1],PPCCI2p5=p[0],PPCCI97p5=p[2],
              ExpMedianInsidePPC95=bool(p[0]<=e[1]<=p[2]),PPCMedianInsideExp95=bool(e[0]<=p[1]<=e[2])))
    make_summary_panels(datasets,args.out/'ALL_four_matched_contexts_95pct_intervals')
    with (args.out/'final_frozen_feature_ppc_comparisons.csv').open('w',newline='',encoding='utf8') as f:
        writer=csv.DictWriter(f,fieldnames=list(records[0]));writer.writeheader();writer.writerows(records)
    print('Saved four 5D corner plots, 1 summary and CSV:',args.out)
    for r in records:
        if r['Role'].startswith('HELD') and not r['ExpMedianInsidePPC95']:
            print('HELD-OUT MISMATCH:',r['Block'],r['Feature'],'exp',r['ExpMedian'],'ppc',r['PPCMedian'])
if __name__=='__main__':main()
