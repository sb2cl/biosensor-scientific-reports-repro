# Local verification report for the research-code release candidate

## Scientific data sources and isolation

**Frozen sources**: original calibrated FdeR `Data_pFdeR_Step1.mat`, LuxR `Data_struct_pLux.mat`, eleven-parameter frozen posterior `Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat`, and PPC `Data_pFdeR_final_batchaware_PPC_core_20260921_225249.mat` from uploaded `scripts_final.zip`. All remain outside the **code-only** GitHub package.

## Tests executed on 7 December 2026

- Public repository: **10 tests passed, 3 private tests skipped**, Python files compile.
- With original private MAT inputs in `BIOSENSOR_PRIVATE_DATA`: **13 tests passed**.
- Original 27 MATLAB source scripts copied **byte-for-byte** from original ZIP. File SHA-256 values listed in `ARCHIVED_MATLAB_SHA256.txt`.
- CSV extraction: 3 FdeR experimental batches, six biosensor curves, 5 LuxR-pLux batches, ten biosensor curves. All 16 expected sensor series recovered; control curves retained separately.
- Observed FdeR R4R3 Exp1 dose-median range: approximately **215,723 MEFL/Part**, matching manuscript Table 1 at the precision relevant here. FdeR R4R4 Exp2 dose-median range approximately **6,612 MEFL/Part**, matching manuscript Table 1.
- pLux B0034 final dose (500 nM): **two** valid well replicates per copy class, as explicitly reported in Supplementary Information.
- Frozen VBMC `Xs` is **20,000 by 11** in Python row-major orientation. All 11 parameter pairs and correlations use complete archived rows; no refit.
- MATLAB PPC first validated parameter draw: for the four matched FdeR architectures, new Python ODE basal and output-excursion estimates differ from archived MATLAB PPC reference by **less than 0.001% relative** in the tests performed. Numerical identity of every draw has not been established.
- Three original PPC-valid posterior parameter draws integrated under all four matched FdeR architectures (12 complete dose-response curves, 132 concentration outputs). This is an **illustrative** figure. Shading is the range of these three examples, not a population-wide 95% credible interval.
- Figure previews: FdeR 3-batch panel, LuxR 5-RBS pair panel, all 11D posterior corner and focused corner panels, FdeR example posterior dose-response ensemble, and 16 complete timecourse panels.

## Caveats

- MATLAB original `.m` scripts and newly written MATLAB figure scripts were not executed here, because MATLAB is unavailable. The Python exports, posterios and figures were actually run using SciPy, NumPy, h5py and matplotlib.
- Some posterior parameter draws may require substantially more numerical effort under `solve_ivp(BDF)`. A selected subset is recommended for the SI illustrative trajectories; the original MATLAB PPC features remain the source of the reported 300-draw inference uncertainty.
- The current `scripts_final.zip` does not contain the raw plate-reader Excel workbooks, all original calibration code/standards or the robots' OT-2/Flex scripts. The repo begins from **already calibrated** MEFL/Part archived MAT files. Reproducing raw Excel→MEFL/Part needs those additional original inputs.
- The older `Data_pFdeR_final_VBMC_20260920_214007.mat` is an intermediate configuration dependency, **not** the final 11D fit.
- No model fitting, new VBMC or retrospective editing of observations was performed for any figure.

## Next scientific QA before attaching to a manuscript

1. Confirm with authors that the exact source/calibration/licensing materials can be released under the intended dataset license.
2. Select number and subset of posterior simulated trajectories sufficient for publication; do not use three draws to claim 95% posterior bands.
3. Integrate new Supplemental figures into SI lettering/numbering after authors approve captions (existing Figure S1 and S2 remain assigned).
4. Verify the raw Excel-to-MEFL/Part calibration chain against independent standard records if raw data release is intended.


## Frozen experiment-bootstrap vs PPC feature comparison (final code package)

An additional standalone Python program reads the experimental 1,000-draw
feature blocks and 300 valid PPC feature blocks, preserving construct/batch
identity and filtering nonfinite slope values **per feature or feature pair**.
Four 5D comparisons plus the 4-by-5 marginal 95% summary are emitted.
The display keeps all five features, not only fitted quantities, and highlights
withheld differences in R4R4 DR and Hill-shape diagnostics.

The output is checked against the original frozen values
R4R4 Exp2 experimental DR=6615.5105 and nominal model DR=7547.4421
MEFL/Part (the nominal PPC excludes separately propagated `qOUT` uncertainty).
The number of *actual biological wells* remains three per concentration; 1000
bootstrap draws must never be reported as 1000 biological replicates.
