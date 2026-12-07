"""One figure per sensor/experiment: ALL recorded inducer timecourses.

This works directly on calibrated MATLAB-v5 source data and does not infer a
Hill model or refit parameters.  Dose colors share a scale within a figure.
"""
import argparse
import re
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from biosensor_repro.observations import _mat_datasets,FDER_CONSTRUCTS,PLUX_RBS


def clean(x):return re.sub('[^0-9A-Za-z_-]+','_',str(x))


def plot(mat_fder,mat_plux,out,formats=('png','svg')):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    results=[]
    for sys,src,key in [('FdeR',mat_fder,'datos_Exp_select'),('pLux',mat_plux,'Data')]:
        if src is None:continue
        exps=_mat_datasets(src,key)
        for expid,exp in enumerate(exps,1):
            clock=np.asarray(exp.time_F,float).ravel()-60.0
            for i,st in enumerate(np.asarray(exp.medios.strains).ravel()[:2]):
                if sys=='FdeR':construct=FDER_CONSTRUCTS.get(str(st.Id),str(st.Id))
                else:construct=f'{PLUX_RBS[expid-1]}_{"High" if i==0 else "Low"}'
                fig,ax=plt.subplots(figsize=(8,5),constrained_layout=True)
                doses=np.array([float(str(d.Inducc)) for d in np.asarray(st.data).ravel()])
                norm=Normalize(vmin=0,vmax=float(max(doses)))
                palette=plt.get_cmap('viridis')
                allvals=[]
                for dose,d in zip(doses,np.asarray(st.data).ravel()):
                    arr=np.asarray(d.MEFLcell,float)
                    if arr.ndim==1:arr=arr[:,None]
                    if len(clock)!=len(arr):raise ValueError('Time grid length mismatch')
                    good=np.all(np.isfinite(arr),axis=0)
                    if not np.any(good):continue
                    arr=arr[:,good]
                    col=palette(norm(dose))
                    for j in range(arr.shape[1]):ax.plot(clock,arr[:,j],color=col,linewidth=.4,alpha=.12)
                    med=np.median(arr,axis=1)
                    ax.plot(clock,med,color=col,linewidth=1.3,alpha=.85)
                    allvals.append(med)
                if sys=='FdeR':
                    # MATLAB 72..108 inclusive. Clock for FdeR is fluorescence-based.
                    c=clock[71:108];ax.axvspan(c[0],c[-1],color='grey',alpha=.09,label='Mean window')
                else:ax.axvspan(360-60,480-60,color='grey',alpha=.09,label='Mean window (OD clock)')
                ax.axvline(0,color='k',linestyle='--',linewidth=.75)
                ax.set_xlabel('Approximate time after induction (min); fluorescence clock')
                ax.set_ylabel('GFP (MEFL/Part)')
                ax.set_title(f'{sys} Exp{expid} {construct} · all {len(doses)} doses')
                ax.grid(alpha=.15)
                cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=palette),ax=ax,pad=.01)
                cb.set_label('Naringenin (µM)' if sys=='FdeR' else 'AHL (nM)')
                for suffix in formats:
                    p=out/f'{sys}_Exp{expid}_{clean(construct)}_timecourses.{suffix}'
                    fig.savefig(p,dpi=180);results.append(p)
                plt.close(fig)
    return results

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--fder',type=Path)
    p.add_argument('--plux',type=Path)
    p.add_argument('--out',type=Path,default=Path('outputs/private/timecourses'))
    a=p.parse_args()
    if not(a.fder or a.plux):p.error('Need --fder and/or --plux')
    for result in plot(a.fder,a.plux,a.out):print('Saved',result)
