# Biosensor reproducibility — Scientific Reports research code

**Model-guided tuning of transcriptional biosensor responses reveals trade-offs and limits of part transferability**

Authors of the article: Andrés Arboleda-García, Yadira Boada, Jesús Picó and Alejandro Vignoni.  
Affiliation: Synthetic Biology and Biosystems Control Lab (SB2CL), Institute ai2, Universitat Politècnica de València.

This repository is the **public, curated research-code package for scientific figure reproduction** at https://github.com/sb2cl/biosensor-scientific-reports-repro. Its planned first citation release is **v1.0.0**; the version-specific **Zenodo DOI is not yet assigned**. It is not the separately released and DOI-archived [BioSensor Feature Studio v1.0.0](https://doi.org/10.5281/zenodo.23461067). The Studio has its own repository at https://github.com/sb2cl/biosensor-feature-studio/. The separate Python numerical-pipeline development repository is at https://github.com/sb2cl/biosensor-python-pipeline/.

The code package deliberately separates (i) frozen *original* MATLAB sources (untouched, hash recorded), (ii) newly authored MATLAB plotting wrappers and (iii) Python scripts to make Supplemental Information (SI) illustrations from the **original archived** parameter distribution and previously calibrated well data. **No VBMC refit is performed when generating plots.**


## Final Scientific Reports SI figure set and editor handoff

**Primary author-facing bundle (supplied separately from this public code repo):**
S3 four-context experimental-bootstrap versus frozen PPC feature comparison,
S4 all six FdeR response curves (linear/log-Y alternatives),
S5 focused 50/95% HDR parameter corners and S6 complete five-state time evolution.
**S1 pLux and S2 BioSensor Feature Studio already exist in the current SI.**
The full figures are *not* bundled into this public code archive because they
are derived from currently private research data. The matching scripts and
publication-bound English captions are in
[SI captions](docs/SI_FINAL_SELECTION_AND_CAPTIONS.md).

The four-context comparison uses the exact frozen sources:
`Data_pFdeR_final_experimental_blocks_20260921_233451.mat` (1000
experimental bootstrap draws per construct) and
`Data_pFdeR_final_batchaware_PPC_core_20260921_225249.mat` (300
valid posterior PPC draws). Within each facet, central 95% marginal
intervals and medians are shown with expanded horizontal axes, highlighting
which features were withheld. For R4R4 Exp2, the predicted 7,547 MEFL/Part
DR versus observed 6,616 MEFL/Part is intentionally retained: a 14.1%
overprediction relative to R4R4, equal to 0.43% of the R4R3 Exp2 reference DR.
The independent `qOUT` variation is **not** included in this nominal PPC.

One-command reproduction, once authorized input MAT files have been placed
under `private_data/` (gitignored):

```bash
bash scripts/generate_final_supplementary_figures.sh private_data outputs/private/final_si
```

To generate the computationally heavier full-state S6 time evolutions use
`INCLUDE_MODEL_DYNAMICS=1`. The default command regenerates the core
feature comparison, calibrated response curves and posterior HDR figures.
To add all 16 well timecourses use `INCLUDE_TIMECOURSE_ATLAS=1`. For the
three-curve illustrative ODE example use `INCLUDE_ILLUSTRATIVE_ODE=1`; its
shaded min–max range is **not** a 95% credible interval.

For the writing team, see
[repository description and DOI placeholders](docs/WRITER_REPOSITORY_DESCRIPTION_WITH_DOI_PLACEHOLDERS.md).
**Do not substitute the existing Feature Studio DOI as this code repository's DOI.**

## Citation and forthcoming Zenodo archive

The repository includes [`CITATION.cff`](CITATION.cff) for **release v1.0.0**, with creators in this approved order: **Andrés Arboleda-García; Yadira Boada; Jesús Picó; Alejandro Vignoni**. The MATLAB/Python code is MIT-licensed, © 2026 Universitat Politècnica de València. The GitHub source URL is confirmed; a **version-specific Zenodo DOI must be added after Zenodo archives the tagged release**. No DOI is preassigned in this file. The paper authors and code authors have been confirmed to coincide in this repository; BioSensor Feature Studio is a separate software release with its own authors and DOI.


## Reproduction objectives

1. Extract and plot **six FdeR** measured sensor dose-response series (R4R3/R3R3 in Exp1, R4R3/R4R4 in Exp2, R3R3/R3R4 in Exp3); retain same-plate pairing.
2. Extract and plot **ten LuxR-pLux** series (five reporter RBS pairs, high/low plasmid copy) with their experiment-specific time window. B0030 high copy is not considered inducible.
3. Draw a **physical 11-parameter posterior corner** based on **20,000 matched posterior rows** from the original frozen MATLAB VBMC output; do not construct independent marginals.
4. Simulate genuine five-state ODE dose-response trajectories under selected 11D posterior draws, showing individual thin lines and a highlighted median. Posterior uncertainty bands are always described as *conditional on the mechanistic model*.
5. Retain the original MATLAB feature, VBMC, frozen PPC, design-landscape, pLux empirical scaling and external batch replication scripts separately from new plotting code.

## Data availability and privacy

**The public ZIP/repository contains code only, not the experimental data files.** The original input MATs and any optional generated well-level CSVs are handled in a *separate private package*. This is intentional: the manuscript promises selected data in Supplementary Data 1, but approval and checksum review of the exact public dataset should be a separate step. The `.gitignore` excludes MATs, spreadsheets and `outputs/private`.

The **original Excel exports from Cytation, fluorescein/silica calibration records, and original OT-2/Flex scripts are not in the currently recovered `scripts_final.zip`**. Therefore this release reproduces the downstream pipeline beginning at the archived calibrated MATLAB data; it does not claim to reconstruct the upstream raw-Excel calibration or the robotic data-acquisition scripts. `matlab/original/core` contains the archived analysis, simulation and posterior code, not an invented re-implementation of upstream measurement processing.

Input files expected in `private_data/` (see `docs/INPUT_DATA_DEPENDENCIES.md`):

- `Data_pFdeR_Step1.mat` — calibrated FdeR Exp1–3 well traces (MATLAB v5).
- `Data_struct_pLux.mat` — calibrated five pLux plates (MATLAB v5).
- `Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat` — frozen 11D parameter posterior (MATLAB v7.3).
- `Data_pFdeR_final_batchaware_PPC_core_20260921_225249.mat` — 300 original valid PPC draws and model feature summaries (MATLAB v7.3).
- Other archived `.mat` dependencies for the original MATLAB VBMC builder and design-map pipeline.

The legacy channel `MEFLcell` represents **MEFL per equivalent particle (MEFL/Part)** in this manuscript, not molecular GFP count.

## Synthetic no-data demonstration

```bash
python python/scripts/plot_experimental_curves.py --csv examples/SYNTHETIC_WINDOW_MEANS.csv --out outputs/demo
```

The synthetic file is never used for paper figures.

## Python figure reproduction (works without MATLAB)

```bash
python -m pip install -r requirements.txt
python python/scripts/export_well_data.py \
  --fder private_data/Data_pFdeR_Step1.mat \
  --plux private_data/Data_struct_pLux.mat \
  --out outputs/private/well_window_means.csv

python python/scripts/plot_experimental_curves.py \
  --csv outputs/private/well_window_means.csv \
  --out outputs/private/figures

python python/scripts/plot_posterior_corner.py \
  --posterior private_data/Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat \
  --out outputs/private/posterior_corner

python python/scripts/plot_posterior_ensemble.py \
  --posterior private_data/Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat \
  --ppc private_data/Data_pFdeR_final_batchaware_PPC_core_20260921_225249.mat \
  --draws 3 \
  --out outputs/private/posterior_ensemble
```

Increase `--draws` to 20–50 in Codespaces for a fuller illustration. **Some posterior samples can integrate very slowly in SciPy BDF**; begin with three original PPC-valid draws. If fewer than 20 draws are displayed, shaded ribbons mean only the range of those displayed curves, *not* a 95% credible interval. Posterior inference itself is **not** rerun. The dense 300-draw PPC feature results already archived under `run_final_batchaware_ppc_core.m` remain the quantitative reference for the main paper.

## Original MATLAB analysis and new MATLAB figures

Original source scripts copied without edits: `matlab/original/core/`. The preserved engine's **final five-state ODE is inside** `logPosterior_primary_batchaware_meanwindow.m` as `local_model`; `matlab/original/legacy_not_frozen_final` contains predecessor functions **not used** to obtain the 11D VBMC posterior.

Use MATLAB with the required toolboxes, and add original sources and new plotting functions to the path. Archive inputs should be in the current folder (the **original `build_final_batchaware_config` uses filename globs**):

```matlab
addpath('matlab/original/core','matlab/new_figures');
plot_all_experimental_curves('private_data/Data_pFdeR_Step1.mat', ...
                             'private_data/Data_struct_pLux.mat','outputs/private/matlab_exp');
plot_fder_posterior_corner('private_data/Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat', ...
                           'outputs/private/matlab_corner');
plot_fder_posterior_ensemble('private_data/Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat', ...
                             'outputs/private/matlab_ensemble',12);
```

The new MATLAB scripts have been **code-inspected but not executed** because a MATLAB license is unavailable. Their original input science is not modified. The original MATLAB VBMC code requires the external [VBMC package](https://github.com/acerbilab/vbmc), Optimization Toolbox (`lsqcurvefit`) and, for the archived `parfor` scripts, Parallel Computing Toolbox. The old `build_final_batchaware_config` also depends on preliminary frozen MAT inputs included in the private package. See `docs/INPUT_DATA_DEPENDENCIES.md`.

## Scientific conventions locked to manuscript/SI

- FdeR: doses `0,30,75,100,125,145,175,250,400,700,1400 µM`; **37 samples, MATLAB indices [72:108], inclusive**; basal at zero, `DR = max(y) - min(y)`, Hill *finite-range* half-response.
- pLux: 11 AHL doses over 0–500 nM; window `360–480 min` inclusive on the **OD** time vector; positive DR `max(y) - y(0)`, operational EC50 via monotone envelope. `pAFSO21` is a negative-control QC check, not a reporter background to subtract.
- FdeR posterior: **11 physical parameters**, 20,000 archived VBMC draws; original 300-draw matched PPC; 150-draw 31×31 reference-context design map; Exp3 external test is held out and does not pass strict midpoint and excursion transfer.
- For the nonresponsive R3R4 FdeR combination, do **not** assign a biological EC50. B0030 high pLux likewise has no interpretable positive response.
- `B1`, `B2` are experiment-specific additive observation backgrounds, once per predicted curve; they do not belong in the experimental calibrated data itself.

## Tests

```bash
python -m pytest -q
```

The basic smoke tests work without private data and therefore can run on GitHub Actions. Additional numerical-parity and data-reproduction tests run only if a researcher supplies the private MAT files locally.

## Provenance

- Sources: `scripts_final.zip` as uploaded by project authors, original frozen dates 21–26 September 2026.
- Manuscript: `Scientific_Reports_Biosensor_Manuscript_v1.pdf` and `Scientific_Reports_Biosensor_Supplement_v1.pdf` (not redistributed in code repository).
- Current software archive in preparation: no new DOI. This repo is different from the existing Studio v1.0 DOI.
- Rights: MIT-licensed research code, copyright © 2026 Universitat Politècnica de València, subject to confirmation of any third-party robot or original calibration components before adding them later. Third-party dependencies retain their own licenses.

## All experimental timecourses, not only endpoints

The optional timecourse renderer creates **six FdeR and ten LuxR-pLux per-construct plots**, each showing all eleven inducer doses with faint replicate traces, a stronger median response and the observation window:

```bash
python python/scripts/plot_all_timecourses.py \
  --fder private_data/Data_pFdeR_Step1.mat \
  --plux private_data/Data_struct_pLux.mat \
  --out outputs/private/timecourses
```

The full FdeR experiment 1 record extends considerably beyond the short 5–8 h analysis window; the timecourse plot displays it for context but **does not change** which samples were used to calculate the response features.

## One-command reproduction in Codespaces

After placing the four required `.mat` inputs inside your **untracked** `private_data/` directory, run:

```bash
bash scripts/generate_si_figures.sh
```

This produces experiment dose-response panels, all 16 well timecourse panels, 11D posterior corner plots and an illustrative ODE ensemble under `outputs/private/`. For a larger model-trajectory illustration set `N_EXAMPLE_DRAWS=20` (can take substantial runtime; not a new inference).


## Supplementary Figure additions (December 2026)

A complete model-time diagnostic (all five states plus seven algebraic/input signals),
log-y FdeR dose curves, and **50%/95% pairwise HDR** corner plots are available
through the new scripts. These are figures of the frozen eleven-parameter model
and existing well data, not a new inference. See
[Figure guide](docs/FDER_ADDITIONAL_FIGURES.md).

```bash
bash scripts/generate_new_fder_figures.sh private_data outputs/private/new_fder
```

All archived MATLAB original files remain untouched. Posterior HDR uses all 20,000
original paired parameter draws for density estimation (not 20,000 faint dots).
A 50%/95% contour is a **pairwise highest-density region**, not a joint
11D credibility statement.
