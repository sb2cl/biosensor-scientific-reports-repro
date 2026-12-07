"""Read the original calibrated MATLAB-v5 well arrays; no re-calibration performed.

Each `MEFLcell` field is MEFL per equivalent particle (MEFL/Part), despite its
legacy MATLAB name. The reader preserves one well as one statistical replicate.
"""
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
from scipy.io import loadmat

FDER_CONSTRUCTS = {
    'pNBCRho1R4R3gfp.3.07':'R4R3',
    'pNBCRho1R3R3gfp.2':'R3R3',
    'pNBCRho1R4R4gfp.16':'R4R4',
    'pNBCRho1R3R4gfp.5':'R3R4',
}
PLUX_RBS = ['B0030','B0032','B0034','J61100','J61101']


def _mat_datasets(path, key):
    obj=loadmat(Path(path),struct_as_record=False,squeeze_me=True,variable_names=[key])
    if key not in obj:
        raise KeyError(f"{path} lacks {key}; expected the original processed MATLAB data")
    return list(np.asarray(obj[key]).ravel())


def _replicate_summary(v, mask):
    # Invalid or missing replicate wells are excluded without creating dummy 0 values.
    arr=np.asarray(v, dtype=float)
    if arr.ndim == 1:arr=arr[:,None]
    if arr.shape[0] != mask.size:
        raise ValueError(f'Window/time length mismatch: {arr.shape[0]} vs {mask.size}')
    out=[]
    for i in range(arr.shape[1]):
        x=arr[mask,i]
        if np.all(np.isfinite(x)) and x.size>0:
            out.append((i+1, float(np.mean(x))))
    return out


def windowed_wells(fder_mat=None, plux_mat=None):
    """Window-average each individual calibrated well with the SI conventions.

    FdeR [72:108] are MATLAB 1-based inclusive indices, therefore Python [71:108].
    LuxR [360,480] is an inclusive range on `time_OD` in minutes.
    """
    records=[]
    for system,path,key in [('FdeR',fder_mat,'datos_Exp_select'),('pLux',plux_mat,'Data')]:
        if path is None:continue
        exps=_mat_datasets(path,key)
        if system=='FdeR' and len(exps)!=3:raise AssertionError('Expected 3 selected FdeR experiments')
        if system=='pLux' and len(exps)!=5:raise AssertionError('Expected 5 pLux RBS plates')
        for expid,exp in enumerate(exps,1):
            t=np.asarray(exp.time_OD,dtype=float).ravel()
            if system=='FdeR':
                mask=np.zeros(t.size, dtype=bool)
                if mask.size<108:raise ValueError('FdeR record too short for indices 72:108')
                mask[71:108]=True
                window='index_72_108'; dose_unit='uM'
            else:
                mask=(t>=360)&(t<=480)
                if not mask.any():raise ValueError('pLux 360-480 min window absent')
                window='timeOD_360_480_min';dose_unit='nM'
            for k,st in enumerate(np.asarray(exp.medios.strains).ravel()):
                sid=str(st.Id)
                if system=='FdeR':construct=FDER_CONSTRUCTS.get(sid,'control' if 'pAGCE21' in sid else 'unknown')
                else:
                    rbs=PLUX_RBS[expid-1]
                    construct=f'{rbs}_High' if k==0 else f'{rbs}_Low' if k==1 else 'control'
                # Preserve controls as separate curves, not subtracting them from biosensor signals.
                for dose_obj in np.asarray(st.data).ravel():
                    dose=float(str(dose_obj.Inducc))
                    for i,value in _replicate_summary(dose_obj.MEFLcell,mask):
                        records.append(dict(system=system, experiment=expid,series=construct,
                                            strain_id=sid,dose=dose,dose_unit=dose_unit,
                                            replicate=f'well_{i}',signal=value,
                                            signal_unit='MEFL/Part',window=window,source='experiment',
                                            original_plate=str(exp.file)))
    if not records:raise ValueError('No valid calibrated well responses found')
    df=pd.DataFrame.from_records(records)
    df=df.sort_values(['system','experiment','series','dose','replicate']).reset_index(drop=True)
    return df


def original_timecourses(fder_mat=None,plux_mat=None):
    """Return time-resolved calibrated traces; potentially large, do not commit without approval."""
    rec=[]
    for system,path,key in [('FdeR',fder_mat,'datos_Exp_select'),('pLux',plux_mat,'Data')]:
        if path is None:continue
        for ei,exp in enumerate(_mat_datasets(path,key),1):
            time=np.asarray(exp.time_F, float).ravel()
            for k,st in enumerate(np.asarray(exp.medios.strains).ravel()):
                sid=str(st.Id)
                if system=='FdeR':construct=FDER_CONSTRUCTS.get(sid,'control' if 'pAGCE21' in sid else 'unknown')
                else:
                    construct=f'{PLUX_RBS[ei-1]}_{"High" if k==0 else "Low"}' if k<2 else 'control'
                for dose_obj in np.asarray(st.data).ravel():
                    dose=float(str(dose_obj.Inducc))
                    arr=np.asarray(dose_obj.MEFLcell, dtype=float)
                    if arr.ndim==1:arr=arr[:,None]
                    if len(time)!=arr.shape[0]:raise ValueError('F time grid mismatch')
                    for j in range(arr.shape[1]):
                        if not np.all(np.isfinite(arr[:,j])):continue
                        for ti,signal in zip(time,arr[:,j]):
                            rec.append(dict(system=system,experiment=ei,series=construct,
                                           dose=dose,replicate=f'well_{j+1}',time_min=float(ti),
                                           signal=float(signal),signal_unit='MEFL/Part'))
    return pd.DataFrame.from_records(rec)
