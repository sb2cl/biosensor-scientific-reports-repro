# Public research-code package: final QA, 7 December 2026

- Source: curated 2026-09-21/26 MATLAB code from `scripts_final.zip`; 27 original MATLAB .m files copied without modification; source SHA-256 manifest checked.
- Added: final four-context feature comparison based on 1000 experimental bootstrap and 300 archived valid PPC samples, per-feature/pairwise validity filtering and physically labeled 95% marginal intervals, along with English captions and repository handoff.
- **Public-only tests:** 16 passed, 5 intentionally skipped (private datasets absent).
- **With five original private frozen MATs:** 21 passed, 0 skipped.
- Python scripts compile; shell wrapper passes bash syntax check.
- End-to-end frozen-input run: four-context comparisons, dose curves and 11D posterior HDR completed and wrote outputs. Full-state dynamics exceeded the available single-run execution budget and remains an explicit opt-in via `INCLUDE_MODEL_DYNAMICS=1`; those specific temporal scripts and figures were validated in the previous version, and their outputs are included in the separate author figure package.
- Private `.mat`, `.xlsx`, `.h5`, and well-level data were **not** bundled with this GitHub-ready package. Scientific illustration files derived from private measurements are delivered separately to authors, pending their data-release decision.
- Original analysis is not recreated from raw plate-reader Excel because the original raw exports and calibration scripts are not yet part of the archived inputs.
- No VBMC inference, parameter refit, or new experiment has been performed.
- The research-code GitHub repository name and Zenodo DOI **are not assigned yet**; manuscript placeholders are deliberate. The DOI 10.5281/zenodo.23461067 is the distinct BioSensor Feature Studio archive.
