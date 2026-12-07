#!/bin/sh
# One-command Scientific Reports final SI figure reproduction from FROZEN inputs.
# Usage: bash scripts/generate_final_supplementary_figures.sh [private_data] [outputs/private/final_si]
# Entire workflow uses original calibrated MAT data + original 11D posterior and
# archived 300-draw PPC; no inference, refit, or synthetic interpolation.
set -eu
DATA_DIR="${1:-private_data}"
OUT_DIR="${2:-outputs/private/final_si}"
FDER="$DATA_DIR/Data_pFdeR_Step1.mat"
PLUX="$DATA_DIR/Data_struct_pLux.mat"
POST="$DATA_DIR/Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat"
PPC="$DATA_DIR/Data_pFdeR_final_batchaware_PPC_core_20260921_225249.mat"
EXPERIMENTAL="$DATA_DIR/Data_pFdeR_final_experimental_blocks_20260921_233451.mat"
for f in "$FDER" "$PLUX" "$POST" "$PPC" "$EXPERIMENTAL"; do
  if [ ! -f "$f" ]; then
    printf 'Missing frozen private input: %s\n' "$f" >&2
    exit 1
  fi
done
mkdir -p "$OUT_DIR"
# Figure S3: four matched contexts, using the exact frozen 1000x bootstrap
# and 300x PPC feature matrices, plus four optional 5D corner plots.
python python/scripts/plot_frozen_FdeR_feature_clouds.py \
  --experimental-mat "$EXPERIMENTAL" --ppc-mat "$PPC" \
  --out "$OUT_DIR/feature_comparison"
# Figure S4: six original FdeR experimental dose-response curves + original
# S1 pLux data; both linear and log-y FdeR outputs are available.
python python/scripts/export_well_data.py \
  --fder "$FDER" --plux "$PLUX" --out "$OUT_DIR/well_window_means.csv"
python python/scripts/plot_experimental_curves.py \
  --csv "$OUT_DIR/well_window_means.csv" --out "$OUT_DIR/dose_curves"
# Figure S5: pairwise 50/95% density regions of the 11 physical parameters.
python python/scripts/plot_posterior_HDR.py --posterior "$POST" --out "$OUT_DIR/parameter_HDR"
# Figure S6: full five-state ODE dynamics require numerical integration and
# can be slow for some experimental conditions. Opt in explicitly:
#   INCLUDE_MODEL_DYNAMICS=1 bash scripts/generate_final_supplementary_figures.sh
if [ "${INCLUDE_MODEL_DYNAMICS:-0}" = "1" ]; then
  python python/scripts/plot_fder_full_dynamics.py \
    --posterior "$POST" --experiment 1 --design R4R3 --out "$OUT_DIR/model_dynamics"
  python python/scripts/plot_fder_full_dynamics.py \
    --posterior "$POST" --experiment 1 --design R3R3 --out "$OUT_DIR/model_dynamics"
fi
# Ancillary: empirical timecourse atlas (16 constructs / contexts).
if [ "${INCLUDE_TIMECOURSE_ATLAS:-0}" = "1" ]; then
  python python/scripts/plot_all_timecourses.py --fder "$FDER" --plux "$PLUX" \
    --out "$OUT_DIR/timecourses"
fi
# Ancillary: only 3 already-validated full ODE draws by default. Not a 95% CI.
if [ "${INCLUDE_ILLUSTRATIVE_ODE:-0}" = "1" ]; then
  python python/scripts/plot_posterior_ensemble.py --posterior "$POST" \
    --ppc "$PPC" --draws "${N_EXAMPLE_DRAWS:-3}" --out "$OUT_DIR/illustrative_ODE"
fi
printf 'Final SI figures saved at %s\n' "$OUT_DIR"
printf 'No parameter inference or model refit was performed.\n'
