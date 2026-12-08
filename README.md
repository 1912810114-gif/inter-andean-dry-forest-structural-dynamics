# Upscaling Decadal Structural Degradation in *Vachellia macracantha*-Dominated Inter-Andean Dry Forests (2016–2025)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24987235.svg)](https://doi.org/10.5281/zenodo.24987235)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10+-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![R 4.3+](https://img.shields.io/badge/R-4.3+-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/Code%20License-MIT-blue.svg)](https://opensource.org/licenses/MIT)
[![License: CC BY 4.0](https://img.shields.io/badge/Data%20License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

## Overview
This repository provides the complete, FAIR-compliant analytical workflow (Python and R) and processed datasets supporting the manuscript:

> **Gomez Ccochachi, Y. Y., et al. (2026).** *Code and Sources: Upscaling decadal structural degradation in Vachellia macracantha-dominated inter-Andean dry forests using Sentinel-2, machine learning, and spatial GAMs.* Universidad Nacional Autónoma de Huanta. DOI: 10.5281/zenodo.24987235

We integrate 2024 field dendrometric plots (n = 15, 30x30 m), dry-season harmonized Sentinel-2 L2A time series (2016–2025), Gray-Level Co-occurrence Matrix (GLCM) textures, ALOS AW3D30 v4.1 topography, regularized machine learning models (SVR-RBF, Random Forest, XGBoost), pixel-wise non-parametric trend testing (Theil-Sen slope and Mann-Kendall test), and spatially explicit ecological modeling (Gamma-log GLMs, REML spatial GAMs with `te(X, Y)` Moran's $I$ control, and bootstrapped Quantile Regression). All spatial layers are standardized to **WGS 84 / UTM Zone 18S (`EPSG:32718`)** at **10 m spatial resolution**.

---

## Repository Structure

* `data/` — Vector boundaries (`raw/`), processed calibration and stratified modeling tables (`processed/`), 10 m input rasters (`rasters/`, archived on Zenodo), and full variable metadata (`data/README_data.md`).
* `scripts/python/` — 13 sequential scripts covering Google Earth Engine (GEE) extraction, quality control, VIF + RF-LOOCV variable selection, ML benchmarking/tuning, wall-to-wall 2016–2025 spatial upscaling, symmetric zonal accounting, and Poisson-disk stratified sampling (`scripts/python/README.md`).
* `scripts/R/` — 5 sequential scripts covering Gamma-log multimodel GLMs, spatial GAMs (`mgcv`), residual Moran's I diagnostics (`ape`), quantile regression (`quantreg`), and 600 dpi publication figures (`scripts/R/README.md`).
* `environment/` — Reproducible dependency specifications for Python (`requirements.txt`) and R (`install_packages.R`).
* `outputs/` — Generated models (`models/`), 10 m GeoTIFFs (`rasters/`), statistical summary tables (`tables/`), and 600 dpi figures (`figures/`), indexed in `outputs/README.md`.

---

## Software Requirements & Installation

### 1. Python Environment (Scripts `01`–`13`)
Tested on **Python 3.10+** (Google Colab and local workstations). Install dependencies from the repository root:
```bash
pip install -r environment/requirements.txt
