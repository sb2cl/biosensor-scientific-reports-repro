# Research-code repository handoff for Scientific Reports

**Status:** software and figure-reproduction package curated and tested; **repository name, GitHub URL, release tag and Zenodo DOI are NOT YET FINAL**. Do not invent a DOI in the manuscript or confuse this research-code package with the existing BioSensor Feature Studio v1.0.0 (DOI `10.5281/zenodo.23461067`).

## Editorial placeholders (leave unchanged until the deposit is complete)

- `[REPOSITORY_NAME]` — selected GitHub repository name, proposed: `biosensor-scientific-reports-repro` (not confirmed).
- `[GITHUB_REPOSITORY_URL]` — complete permanent URL to the public source repository.
- `[RELEASE_TAG]` — immutable tested release tag, proposed `v1.0.0` only after review.
- `[ZENODO_VERSION_DOI]` — *version-specific* archival DOI for that release, not the Zenodo concept DOI.
- `[ZENODO_RECORD_URL]` — `https://doi.org/[ZENODO_VERSION_DOI]` only after the actual DOI is issued.
- `[DATA_ARCHIVE_DOI_OR_SUPPLEMENTARY_DATA_1]` — where the authors ultimately publish the experimental and frozen numerical inputs, which are kept separate from this code-only GitHub repository for now.

## What the repository actually contains

The package is a curated implementation and figure-reproduction companion to *Model-guided tuning of transcriptional biosensor responses reveals trade-offs and limits of part transferability* (*Scientific Reports* manuscript). It combines:

1. **Unmodified, provenance-hashed original MATLAB source** used to process already calibrated FdeR and LuxR/pLux measurements, extract response features, implement the final five-state FdeR ODE and its eleven-parameter batch-aware VBMC likelihood, generate frozen posterior-predictive comparisons and design maps, and evaluate the separate experimental batch. The historical six-parameter/predecessor scripts are clearly segregated and were **not** the source of the September 2026 11D posterior.
2. **Python reimplementation and plotting scripts** for reading frozen calibrated MATLAB data; plotting the six FdeR response curves and five LuxR high-/low-copy pairs; displaying all 16 experimental time-course groups; showing the 11D parameter posterior (20,000 paired draws) with pairwise 50/95% density regions; simulating and visualizing the complete five-state time evolution; and producing whole-draw predicted dose-response illustrations without re-running VBMC.
3. **A model-vs-experiment feature comparison** for four matched FdeR construct/batch contexts using the 1,000-row frozen experimental bootstrap distributions and the **300 valid** frozen posterior-predictive simulations. The 4×5 physical-unit panel displays medians and marginal 95% intervals, marks withheld and diagnostic features, and retains documented departures from the observed Hill shape and R4R4 dynamic range.
4. Unit/smoke tests, checks for private inputs and deterministic examples. Optional scientific tests use original MAT inputs provided privately by an authorized researcher.

The repository is for **analysis and reproduction**. BioSensor Feature Studio, a separately archived browser app for analyzing preprocessed dose-response curves, remains in its existing repository and is cited independently (Boada & Vignoni, 2026, DOI 10.5281/zenodo.23461067).

## Scope and reproducibility conditions

- **No new fitting:** the plots use the historically frozen 11-parameter VBMC posterior and MATLAB PPC outputs from 21 September 2026. A plotting script may re-integrate the frozen ODE at selected parameter draws to illustrate dynamics, but that is not a new inference.
- **Data start point:** the scripts reproducibly consume previously calibrated `Data_pFdeR_Step1.mat`, `Data_struct_pLux.mat` and the archived `Data_pFdeR_final_*` MATLAB files. Raw Cytation Excel exports and the original plate-reader fluorescein/silica calibration/robot-program files have not yet been incorporated. This code package must not be described as fully reproducing those upstream steps until those sources are provided and checked.
- **Data separation:** the GitHub code archive intentionally excludes raw experiments, private `.mat`, Excel files, model-fit outputs and private generated figures. The source inputs will be supplied through the article's Supplementary Data 1 or a separate authorized deposit only after authors approve their contents and licensing.
- **Definition of intervals:** experimental bootstrap `n=1000` denotes Monte Carlo resamples of the original biological wells, not 1000 biological replicates; PPC `n=300` denotes paired draws from the frozen model output; 20,000 parameter vectors are *not* predictive curves. The KDE/HDR contours 50/95 are **pairwise 2D marginal** density regions, not simultaneous credible sets of all parameters.
- **Weak reporter exception:** nominal R4R4 Exp2 PPC dynamic range 7,547 MEFL/Part compared with experimental 6,616 MEFL/Part. Independent uncertainty in `qOUT` is propagated in a separate analysis and is not included in the plotted nominal PPC distribution.
- **Transfer limitation:** independent FdeR Exp3 is a true holdout with imperfect transfer; it does not demonstrate a fully validated external prediction.
- **MATLAB environment:** original VBMC analysis requires external MATLAB VBMC (and relevant toolboxes); the *new* Python visualization scripts work in GitHub Codespaces without MATLAB.

## Manuscript wording suggestions (English)

### Code availability — after an actual GitHub release and Zenodo deposit

> The source code used for downstream FdeR and LuxR/pLux processing, mechanistic simulation, Bayesian inference, posterior-predictive analysis, design-map generation and figure reproduction is available in `[REPOSITORY_NAME]` (`[GITHUB_REPOSITORY_URL]`), archived at Zenodo as release `[RELEASE_TAG]` (DOI: `[ZENODO_VERSION_DOI]`). The repository preserves the original MATLAB implementations and provides Python scripts to reproduce the figures from archived calibrated data and frozen parameter and PPC outputs. It includes synthetic demonstrations and tests but does not embed the private raw experimental inputs. The underlying data and frozen numeric outputs are supplied separately as `[DATA_ARCHIVE_DOI_OR_SUPPLEMENTARY_DATA_1]`. BioSensor Feature Studio v1.0.0, used for browser-based uncertainty-aware dose-response characterization, is a distinct MIT-licensed software package (https://doi.org/10.5281/zenodo.23461067).

### Code availability — if the repo/DOI is not deposited at submission time

> Research code for processing calibrated FdeR and LuxR/pLux measurements, simulating the final FdeR model and reproducing posterior and supplementary figures is being prepared for public release. The archive link and version-specific Zenodo DOI will be inserted following release. BioSensor Feature Studio v1.0.0 is separately available at https://doi.org/10.5281/zenodo.23461067. The data underlying figures and frozen inference outputs are described in Supplementary Data 1.

**Do not submit with unresolved bracketed placeholders.** After deposition, replace all bracketed fields with real URL/DOI/version and verify that the tag contains the sources used to generate the figures.

### Methods — reproducibility sentence

> Figures showing experimental response distributions, parameter-posterior dependence and model predictions were generated from the archived calibrated MATLAB data and frozen September 2026 VBMC/posterior-predictive outputs using the plotting scripts in `[REPOSITORY_NAME]` (`[RELEASE_TAG]`). The scripts do not refit the mechanistic model or replace the original observation and likelihood definitions.

## Specific SI integration guidance

Proposed Supplementary Figures S3–S6 and full English captions are supplied in `CAPTIONS_FOR_WRITER_EN.md` in the **separate author figure package**. S1 pLux and S2 BioSensor Feature Studio already exist. Retain the figure-concept separation: experimental curves (real biological wells), fitted/withheld features (1000 vs 300), parameter posterior (20,000 **parameters**), and time-dependent ODE states (component-wise median parameters). The three-draw ODE example remains an illustrative repository extra, not a population-wide 95% posterior interval.

## DOI/license governance

The present code candidate is proposed under the MIT license with copyright 2026 Universitat Politècnica de València. Confirm third-party MATLAB external dependencies and trademarks remain separately licensed. The published original source files are archived byte for byte with hashes. The research-code DOI is **not the existing Feature Studio DOI** and must not be cited as if it were.
