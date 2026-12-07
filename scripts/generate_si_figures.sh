#!/bin/sh
# Generates real scientific figures from previously calibrated local MATLAB inputs.
# Usage: bash scripts/generate_si_figures.sh [private_data] [outputs/private]
# No VBMC run or recalibration. Real data must NOT be committed to public Git.
set -eu
DATA_DIR="${1:-private_data}"
OUT_DIR="${2:-outputs/private}"
FDER="$DATA_DIR/Data_pFdeR_Step1.mat"
PLUX="$DATA_DIR/Data_struct_pLux.mat"
POST="$DATA_DIR/Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat"
PPC="$DATA_DIR/Data_pFdeR_final_batchaware_PPC_core_20260921_225249.mat"
for f in "$FDER" "$PLUX" "$POST" "$PPC"; do
    if [ ! -f "$f" ]; then
        printf 'Missing required private input: %s\n' "$f" >&2
        exit 1
    fi
done
mkdir -p "$OUT_DIR"
python python/scripts/export_well_data.py --fder "$FDER" --plux "$PLUX" --out "$OUT_DIR/well_window_means.csv"
python python/scripts/plot_experimental_curves.py --csv "$OUT_DIR/well_window_means.csv" --out "$OUT_DIR/dose_responses"
python python/scripts/plot_all_timecourses.py --fder "$FDER" --plux "$PLUX" --out "$OUT_DIR/timecourses"
python python/scripts/plot_posterior_corner.py --posterior "$POST" --out "$OUT_DIR/corner"
python python/scripts/plot_posterior_HDR.py --posterior "$POST" --out "$OUT_DIR/HDR"
python python/scripts/plot_posterior_ensemble.py --posterior "$POST" --ppc "$PPC" --draws "${N_EXAMPLE_DRAWS:-3}" --out "$OUT_DIR/ensemble"
python python/scripts/plot_fder_full_dynamics.py --posterior "$POST" --experiment 1 --design R4R3 --out "$OUT_DIR/model_dynamics"
printf 'All requested experimental and posterior figures saved under %s\n' "$OUT_DIR"
