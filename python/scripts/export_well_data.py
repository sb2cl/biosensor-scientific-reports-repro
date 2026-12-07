"""Usage: python python/scripts/export_well_data.py --fder path --plux path --out outputs/private/wells.csv"""
import argparse
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from biosensor_repro.observations import windowed_wells,original_timecourses


def main():
    ap=argparse.ArgumentParser(description='Export calibrated processed MATLAB well measurements; not raw Excel calibration')
    ap.add_argument('--fder',type=Path)
    ap.add_argument('--plux',type=Path)
    ap.add_argument('--out',type=Path,default=Path('outputs/private/well_window_means.csv'))
    ap.add_argument('--timecourses',type=Path,help='Optional huge time-resolved CSV, keep private')
    a=ap.parse_args()
    if not(a.fder or a.plux):ap.error('Supply --fder and/or --plux')
    a.out.parent.mkdir(parents=True,exist_ok=True)
    df=windowed_wells(a.fder,a.plux)
    df.to_csv(a.out,index=False)
    print('Saved',a.out,'rows',len(df),'\n',df.groupby(['system','experiment','series']).size().to_string())
    if a.timecourses:
        a.timecourses.parent.mkdir(parents=True,exist_ok=True)
        tc=original_timecourses(a.fder,a.plux)
        tc.to_csv(a.timecourses,index=False)
        print('Saved',a.timecourses,'rows',len(tc))

if __name__=='__main__':main()
