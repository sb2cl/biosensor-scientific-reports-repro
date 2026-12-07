#!/bin/sh
# New FdeR model-time and posterior HDR figures, without MATLAB and without refit.
# Usage: bash scripts/generate_new_fder_figures.sh [private_data] [outputs/private/new_fder]
set -eu
DATA_DIR="${1:-private_data}"
OUT_DIR="${2:-outputs/private/new_fder}"
POST="$DATA_DIR/Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat"
FDER="$DATA_DIR/Data_pFdeR_Step1.mat"
for f in "$POST" "$FDER"; do
  if [ ! -f "$f" ]; then echo "Missing private input: $f" >&2; exit 1; fi
done
mkdir -p "$OUT_DIR"
python python/scripts/export_well_data.py --fder "$FDER" --out "$OUT_DIR/well_window_means_fder.csv"
python python/scripts/plot_experimental_curves.py --csv "$OUT_DIR/well_window_means_fder.csv" --out "$OUT_DIR/dose_curves"
python python/scripts/plot_posterior_HDR.py --posterior "$POST" --out "$OUT_DIR/HDR"
python python/scripts/plot_fder_full_dynamics.py --posterior "$POST" --experiment 1 --design R4R3 --out "$OUT_DIR/dynamics"
python python/scripts/plot_fder_full_dynamics.py --posterior "$POST" --experiment 1 --design R3R3 --out "$OUT_DIR/dynamics"
# If saved full-draw model curves already exist, log-y replot is fast and needs no ODE.
ENSEMBLE="$DATA_DIR/FdeR_frozen_posterior_ODE_draws.csv"
if [ -f "$ENSEMBLE" ]; then
  python python/scripts/plot_saved_posterior_dose_curves.py --csv "$ENSEMBLE" --out "$OUT_DIR/ensemble"
fi
echo "New FdeR figures available under $OUT_DIR. No model parameters were refitted."
