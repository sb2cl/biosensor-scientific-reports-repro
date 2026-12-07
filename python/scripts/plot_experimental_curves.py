"""Draw *all* FdeR and LuxR-pLux experimental dose curves from calibrated wells.

Examples:
  python python/scripts/plot_experimental_curves.py --csv outputs/private/well_window_means.csv --out outputs/private/figures
"""
import argparse
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))


def summarize(group):
    g=group.groupby('dose',sort=True).signal
    return pd.DataFrame({'median':g.median(),'low':g.quantile(.025),'high':g.quantile(.975),'n':g.count()}).reset_index()


def draw_curve(ax, data, color=None, label=None, show_wells=True):
    s=summarize(data)
    x=s.dose.to_numpy(float)
    y=s['median'].to_numpy(float)
    if show_wells:
        rng=np.random.default_rng(20261207)
        jitter=(max(x)-min(x))*0.0025
        for i,(_,group) in enumerate(data.groupby('dose',sort=True)):
            vals=group.signal.to_numpy(float)
            ax.scatter(np.full(len(vals),x[i])+rng.normal(0,jitter,len(vals)),vals,
                       color=color,marker='o',s=14,alpha=.3,zorder=2,linewidths=0)
    ax.fill_between(x,s.low.to_numpy(float),s.high.to_numpy(float),alpha=.16,color=color,zorder=1)
    ax.plot(x,y,'-o',color=color,markersize=3.5,linewidth=1.65,label=label,zorder=3)
    return s


def plot_all(input_csv,output_dir,formats=('png','svg')):
    x=pd.read_csv(input_csv)
    output_dir=Path(output_dir);output_dir.mkdir(parents=True,exist_ok=True)
    figures=[]
    data=x[(x.system=='FdeR') & (x.series!='control')]
    if len(data):
        fig,axes=plt.subplots(1,3,figsize=(16,4.7),sharey=False,constrained_layout=True)
        for i,ax in enumerate(axes,1):
            di=data[data.experiment==i]
            for k,(series,d) in enumerate(di.groupby('series',sort=False)):
                draw_curve(ax,d,label=series,color=plt.get_cmap('tab10')(k))
            ax.set_title(f'FdeR - experiment {i}')
            ax.set_xlabel('Naringenin (µM)');ax.set_ylabel('GFP (MEFL/Part)')
            ax.set_xlim(left=0);ax.grid(alpha=.18)
            if ax.get_legend_handles_labels()[0]:ax.legend(frameon=False)
        for suffix in formats:
            path=output_dir/f'FdeR_all_experiments.{suffix}';fig.savefig(path,dpi=240);figures.append(path)
        # A true logarithmic GFP axis is valid for these calibrated FdeR
        # series because all recorded well means are strictly positive.
        if np.any(~np.isfinite(data.signal)) or np.any(data.signal<=0):
            raise ValueError('FdeR log-y figure requires positive finite MEFL/Part values')
        for ax in axes:
            ax.set_yscale('log')
            ax.set_ylabel('GFP (MEFL/Part, logarithmic y)')
        for suffix in formats:
            path=output_dir/f'FdeR_all_experiments_log_y.{suffix}'
            fig.savefig(path,dpi=240);figures.append(path)
        plt.close(fig)
    data=x[(x.system=='pLux') & (x.series!='control')]
    if len(data):
        rbs=['B0030','B0032','B0034','J61100','J61101']
        fig,axes=plt.subplots(1,5,figsize=(20,4.3),sharey=False,constrained_layout=True)
        for i,(rbsname,ax) in enumerate(zip(rbs,axes),1):
            di=data[data.experiment==i]
            for k,cls in enumerate(['Low','High']):
                d=di[di.series==f'{rbsname}_{cls}']
                if len(d):draw_curve(ax,d,label=cls,color=plt.get_cmap('tab10')(k))
            ax.set_title(f'LuxR–pLux · {rbsname}')
            ax.set_xlabel('AHL (nM)');ax.set_ylabel('GFP (MEFL/Part)')
            ax.set_xlim(left=0);ax.grid(alpha=.18)
            if ax.get_legend_handles_labels()[0]:ax.legend(frameon=False)
            if rbsname=='B0030':ax.text(.05,.94,'High-copy: nonresponsive',transform=ax.transAxes,va='top',fontsize=8)
        for suffix in formats:
            path=output_dir/f'pLux_all_RBS_pairs.{suffix}';fig.savefig(path,dpi=240);figures.append(path)
        plt.close(fig)
    return figures

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--csv',required=True,type=Path)
    parser.add_argument('--out',type=Path,default=Path('outputs/private/experimental_figures'))
    args=parser.parse_args()
    for p in plot_all(args.csv,args.out):print('Saved',p)
