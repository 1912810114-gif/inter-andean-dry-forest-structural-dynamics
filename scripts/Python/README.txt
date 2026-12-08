# Python Analytical Pipeline (Phases 1–7 Pre-Modeling)

This directory contains the 13 sequential Python scripts covering Google Earth Engine (GEE) remote sensing extraction, plot-level quality control, parsimonious variable selection, machine learning calibration, wall-to-wall spatial upscaling (2016–2025), zonal accounting, and spatially stratified sampling.

## Execution Order

### Stage A: Cloud Extraction in Google Earth Engine (`01`–`03`, `08`–`10`)

*Requires an active GEE account (`ee.Authenticate()`) and exports outputs to Google Drive.*

1. `01_forest_area_and_mask.py` — Quantifies geodesic dry forest extent (2016 vs. 2025) and exports the binary 10 m 2025 master mask.
2. `02_sentinel2_extraction_and_glcm.py` — Builds dry-season (June–August) Sentinel-2 L2A median composites (2016–2025) with pre-median 20 m bilinear resampling, vegetation indices, and NIR GLCM textures; extracts 2024 plot signatures ($n = 15$).
3. `03_topography_aw3d30_extraction.py` — Derives Elevation, Slope, Aspect, and 300 m TPI from ALOS AW3D30 v4.1 DSM at 10 m (`EPSG:32718`) across the 15 field plots.
4. `08_phase6_export_topography_10m.py` — Exports the wall-to-wall 3-band static topographic stack (`Elevation`, `Aspect`, `TPI`) clipped to the 2016 forest extent.
5. `09_phase6_export_glcm_stack_10m.py` — Exports the 20-band decadal `GLCM_Contrast` and `GLCM_Entropy` stack (2016–2025).
6. `10_phase6_export_ndre_stack_10m.py` — Exports the 10-band decadal `NDRE` stack (2016–2025) clipped to the 2016 baseline forest extent.

### Stage B: Local Calibration, Upscaling, and Sampling (`04`–`07`, `11`–`13`)

*Runs locally or in Google Colab using `environment/requirements.txt`.*

7. `04_phase3_data_quality_audit.py` — Audits structural integrity, biophysical ranges, Shapiro-Wilk normality, IQR outliers, and bivariate correlations on the merged 15-plot calibration matrix.
8. `05_phase4_variable_selection_vif_rf.py` — Performs iterative multicollinearity pruning ($\text{VIF} < 5.0$) and exhaustive RF-LOOCV subset selection ($k = 2\text{--}5$) for Basal Area (`BA`), Total Height (`H`), and Canopy Cover (`CC`).
9. `06_phase5a_model_benchmarking_loocv.py` — Benchmarks regularized regressors (RF, SVR-RBF, SVR-Linear, Ridge, XGBoost) via LOOCV and inspects per-plot residuals.
10. `07_phase5b_hyperparameter_tuning_loocv.py` — Executes exhaustive grid search (LOOCV) and serializes final refitted models to `outputs/models/final_models_phase5_huanta.pkl`.
11. `11_phase6_spatial_upscaling_and_trends.py` — Generates wall-to-wall 10 m structural predictions (2016–2025) and pixel-wise Theil-Sen slopes and Mann-Kendall $p$-values ($\ge 6$ valid years).
12. `12_phase6_zonal_accounting_and_tests.py` — Computes symmetric area accounting (Persistent, Gross Loss, Gross Gain), Mann-Whitney $U$, Kruskal-Wallis, and Dunn-Holm post-hoc tests, and exports 4-class trajectory maps.
13. `13_phase7_stratified_spatial_sampling.py` — Derives 10 m `Slope` and `DIST_URBAN`, aligns `DIST_ROAD`, and draws $n = 2,000$ spatially thinned points ($\ge 100\text{ m}$ spacing) into `data/processed/Stratified_Sample_2000pts_Phase7.csv` for downstream modeling in R.
