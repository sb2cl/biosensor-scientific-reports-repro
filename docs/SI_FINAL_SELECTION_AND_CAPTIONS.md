# Final SI figure handoff | Scientific Reports

**Manuscript basis:** *Model-guided tuning of transcriptional biosensor responses reveals trade-offs and limits of part transferability* (current PDF). The current Supplementary Information already has **Figure S1 (LuxR/pLux absolute curves)** and **Figure S2 (BioSensor Feature Studio)**. The names S3–S6 proposed here are **editorial placeholders**; the writer must retain consistent final numbering, figure references, and layout. The figure bundle deliberately does not alter the manuscript or the existing SI.

## Prioritized recommended panels and captions (English, ready for editorial adaptation)

### Proposed Figure S3 | Four matched FdeR feature contexts (PRIORITY 1)

Files: `01_SI_priority/SI_S3_4context_feature_predictive_comparison.{svg,png}`

**Suggested caption:** *Experimental-bootstrap and posterior-predictive feature distributions in the four matched FdeR contexts.* For each response feature and construct/experiment combination, red points and horizontal bars represent the median and central 95% interval obtained from 1,000 resampled experimental dose–response curves, while blue points and bars represent the corresponding quantities from 300 valid posterior-predictive simulations of the frozen eleven-parameter model. Each panel has its own horizontal scale, shown in physical units. Lightly tinted panels identify quantities not used directly in the fitting likelihood, including shape diagnostics and prediction checks. Model calibration used correlated feature blocks from experiments 1 (six dimensions) and 2 (three dimensions); agreement in calibrated features is therefore not an external validation. For the reporter-weakening variant R4R4 in experiment 2, the nominal predicted dynamic range (7,547 MEFL/Part) exceeds the measured value (6,616 MEFL/Part) by approximately 14% of its measured range. That absolute difference (932 MEFL/Part) is equivalent to approximately 0.43% of the measured R4R3 experiment-2 reference excursion (~215,868 MEFL/Part). The independent uncertainty of the reporter RBS strength was propagated separately in the main analysis and is not included in the plotted nominal PPC. Disagreement in some withheld Hill coefficients is retained to show the model’s shape limitations.

**Interpretation guardrail:** The expanded axes improve legibility but do **not** make a 14% R4R4 discrepancy disappear. Because the horizontal scale differs between facets, compare the numeric values and intervals rather than visual distances between rows. These intervals are *marginal* 95% intervals, not a simultaneous five-dimensional region. Only 862 of the 1,000 R4R3 Exp1 experimental bootstrap draws have finite Smax; that feature is filtered individually without discarding other observations.

### Proposed Figure S4 | All six calibrated FdeR experimental dose–response curves

Preferred linear output: `01_SI_priority/SI_S4_all_FdeR_experimental_linear.{svg,png}`. Log-Y alternative: `02_extra_author_options/SI_S4_alternative_all_FdeR_experimental_log_y.{svg,png}`.

**Suggested caption:** *Experimental FdeR dose responses in all three matched assay batches.* Calibrated output (MEFL per equivalent particle, MEFL/Part) was averaged for each individual well over the 37 archived fluorescence readings with MATLAB indices 72–108. Experiment 1 compares R4R3 with R3R3, experiment 2 compares R4R3 with R4R4, and experiment 3 compares R3R3 with R3R4. Individual responses are displayed together with dose-wise summaries. Experiment 3 was withheld from the fit and provides a batch-transfer test; R3R4 does not show resolvable positive induction, so no biological half-response concentration is assigned. For the log-Y alternative, the fluorescence axis alone is logarithmic and the zero inducer dose remains present on the linear concentration axis.

**Editorial choice:** Use either linear or log-Y in the main SI, and leave the other as an online figure; do not duplicate them unless the writer considers the change of scale necessary for the low-output constructs.

### Proposed Figure S5 | Physical-parameter posterior, focused 50/95% pairwise HDR

Files: `01_SI_priority/SI_S5A_11D_parameter_posterior_regulation_HDR.{svg,png}` and `SI_S5B_11D_parameter_posterior_context_HDR.{svg,png}`. Full eleven-parameter corner in `02_extra_author_options/Full_11x11_parameter_posterior_HDR.{svg,png}`.

**Suggested caption:** *Joint uncertainty and dependence among parameters of the frozen FdeR mechanistic model.* The diagonal shows marginal distributions derived from the 20,000 paired parameter vectors archived from the final variational Bayesian Monte Carlo posterior. Off-diagonal panels show contours enclosing approximately 50% and 95% of the estimated **two-dimensional marginal density** for each parameter pair. The two panels partition parameters into regulatory/kinetic and observation/context groups for readability. These contours are pairwise highest-density regions (HDR) and must not be interpreted as simultaneous 50% or 95% credible volumes in all eleven dimensions. The posterior is frozen; no new fit has been performed.

### Proposed Figure S6 | Full FdeR model time evolution (optional in main SI)

Files: `01_SI_priority/SI_S6A_FdeR_model_dynamics_R4R3.{svg,png}` and `SI_S6B_FdeR_model_dynamics_R3R3.{svg,png}`. Symmetric-log variants are placed under `02_extra_author_options/`.

**Suggested caption:** *Time evolution of the final five-state FdeR biosensor model under matched growth conditions.* Using the component-wise median of the archived eleven-dimensional parameter posterior, the dynamics are shown for the R4R3 reference and R3R3 regulator-strengthening variant in experiment 1 at 0, 100, 250 and 1,400 µM applied naringenin. Panels show the five model states as well as derived regulator activation, promoter activity, regulatory capacity, production terms and measured growth-rate input. Shading indicates the observation interval used for the 37-point fluorescence mean. The GFP dynamic state excludes the additive experiment-specific observation background, which is added once when computing predicted dose-response features. The absolute FdeR state scale is model-dependent and was not independently measured. The computation does not re-estimate the posterior.

**Editorial choice:** Because these are dense twelve-panel diagnostic plots, use one selected panel or a reduced composite in the printed SI, while keeping both complete versions in the repository/source dataset. The log version uses symmetric logarithmic scaling for variables that include true zero; it does not add a pseudocount.

## Additional figures available for author review (not required in printed SI)

- Four `Feature_cloud_*.{svg,png}`: construct-specific five-feature corners using experimental 1,000-draw bootstrap vs 300 posterior-predictive parameter draws, with 50% and 95% **pairwise KDE HDR** contours. In-sample primary features may agree while held-out shape features need not.
- `Illustrative_three_posterior_dose_curves_{linear,log}.{svg,png}`: **three actual ODE-simulated complete posterior draws** for each fitted context. Shading is the **minimum-to-maximum of the three shown curves**, **not** a 95% credible band. The thick line is the median of those *three* curves, not the median of all 20,000 posterior parameters or 300 PPC features. For a formal predictive-uncertainty figure one would need a sufficiently large paired sample or stored predictive trajectories; do not relabel the three-curve demonstration as a posterior 95% interval.
- Full parameter 11×11 corner HDR and both temporal log variants for repository browsing.

## Data and statistical provenance

- Experimental features: `Data_pFdeR_final_experimental_blocks_20260921_233451.mat`; 1,000 bootstrap rows per construct, with **pairwise finite-value filtering for non-primary slope features**.
- Model predictive features: `Data_pFdeR_final_batchaware_PPC_core_20260921_225249.mat`; 300 valid PPC draws from the frozen 11-parameter VBMC posterior.
- Parameter HDR and model dynamics: `Data_pFdeR_final_batchaware_VBMC_20260921_214836.mat`, with 20,000 parameter vectors.
- Experimental time and dose curves: `Data_pFdeR_Step1.mat` (processed calibrated real data, original observation window).
- Existing pLux Figure S1: `Data_struct_pLux.mat` (re-analyzed matched LuxR/pLux pairs, not a mechanistic pLux model fit).
- No VBMC re-fit, posterior modification, alternate historical March dataset, inferred changes to feature definitions, or synthetic data were used for the publication-bound figures.

**Do not publish the archived private MAT files or any inferred derived well-level table in the public code repository until the authors decide how they will be deposited as Supplementary Data 1.** Figure files in this bundle are intended for the paper and author review.
