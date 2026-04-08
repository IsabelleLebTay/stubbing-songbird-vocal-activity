# Stub retention and songbird vocal activity

Code and analysis pipeline for:

> Lebeuf-Taylor, I., Dhami, B., & Bayne, E. Limited short-term benefits of stub retention for open-canopy songbirds in foothills forests. *Forest Ecology and Management*.

## Overview

This repository contains the analysis code for evaluating the effects of stub retention on songbird vocal activity rate in harvested forest stands in the Alberta foothills. We used autonomous recording units (ARUs), automated species identification (HawkEars), amplitude-based distance truncation, and piecewise structural equation models to partition direct and vegetation-mediated effects of stubbing on four focal species: Lincoln's Sparrow, Dark-eyed Junco, Alder Flycatcher, and Clay-colored Sparrow.

## Data

Data files are archived on Borealis: **[DOI TBD]**

The deposit contains four files:

| File | Description |
|------|-------------|
| `validation_results.csv` | Manual validation of sampled HawkEars detections, used for threshold selection (script 2) |
| `detections_distance_estimated.csv` | Species detections with amplitude-based distance estimates, the primary input for statistical modeling (script 5) |
| `recording_filelist.csv` | Recording file list used for zero-filling (script 5) |
| `vegetation_covariates.csv` | Vegetation covariates measured at each site (scripts 5 and 6) |

To reproduce the analysis, download the data files and place them in a `0_Data/` directory alongside the `Code/` directory:

```
project/
  0_Data/
    validation_results.csv
    detections_distance_estimated.csv
    recording_filelist.csv
    vegetation_covariates.csv
  Code/
    1_run_HawkEars.ipynb
    ...
```

Raw audio recordings are not included due to size. Scripts 1, 3, and 4 require raw audio and cannot be rerun without it; the remaining scripts are fully reproducible from the deposited data.

## Workflow

Scripts in `Code/` are numbered in execution order.

### 1. Automated species identification

**`Code/1_run_HawkEars.ipynb`** (Python)

Runs HawkEars v1.0 (Huus et al. 2024) on audio recordings to detect bird species. Produces detection labels with species, confidence scores, and time offsets.

- **Input:** Audio files (.wav), file list with coordinates and dates
- **Output:** `HawkEars_labels_all_recordings.csv`
- **Note:** Requires raw audio not included in this repository
- **Dependencies:** [HawkEars](https://github.com/jhuus/HawkEars), PyTorch, pandas

### 2. Confidence threshold selection

**`Code/2_threshold_score.Rmd`** (R)

ROC-AUC analysis and precision-recall curves to select species-specific confidence thresholds at 90% recall.

- **Input:** `validation_results.csv` (from Borealis deposit)
- **Output:** Optimal confidence thresholds per species, ROC plots
- **Dependencies:** tidyverse, pROC

### 3. Amplitude extraction

**`Code/3_extract_amplitude.ipynb`** (Python)

Extracts RMS amplitude (dBFS) from bounding boxes drawn around validated detections using SoX.

- **Input:** Validated detections with bounding box coordinates, audio files
- **Output:** `amplitude_extraction_results.csv`
- **Note:** Requires raw audio not included in this repository
- **Dependencies:** pandas, numpy, librosa, SoX

### 4. Distance truncation

**`Code/4_apply_distance_truncation.py`** (Python)

Applies the distance estimation model from Lebeuf-Taylor et al. (2025) to convert amplitude to estimated singing distance, then truncates detections by distance buffer.

- **Input:** `amplitude_extraction_results.csv`
- **Output:** `detections_distance_estimated.csv`
- **Dependencies:** [limited_amplitude](https://github.com/isabelleLeworworthy/limited-amplitude) (Lebeuf-Taylor et al. 2025)

### 5. Regression modeling and structural equation models

**`Code/5_vocal_activity_rate_and_SEM.Rmd`** (R)

Core analysis script. Prepares vocal activity rate data at multiple distance buffers, merges with vegetation covariates, and fits piecewise structural equation models for each species.

- **Input:** `detections_distance_estimated.csv`, `vegetation_covariates.csv`, `recording_filelist.csv`
- **Output:** Scaled covariate tables, fitted piecewiseSEM model objects (`.rds`)
- **Dependencies:** tidyverse, glmmTMB, lme4, lmerTest, piecewiseSEM, DHARMa, performance, car

### 6. Effect decomposition and visualization

**`Code/6_SEM_decomposition_and_visualization.R`** (R)

Extracts coefficients from fitted piecewiseSEM models, calculates direct, indirect (via vegetation mediators), and total effects using the product-of-coefficients approach, and generates forest plots and marginal effects plots.

- **Input:** Fitted `.rds` model objects, scaled covariate data, `vegetation_covariates.csv`
- **Output:** Decomposition tables, forest plots, marginal effects plots
- **Dependencies:** piecewiseSEM, glmmTMB, emmeans, ggplot2, patchwork, boot, dplyr

### 7. DAG figures

**`Code/7_DAG_template_methods.R`** (R)

Generates the template DAG (Fig. 2 in manuscript) showing the hypothesized causal structure without data values.

**`Code/8_DAG_species_specific.R`** (R)

Generates species-specific DAGs annotated with fitted pathway coefficients.

- **Dependencies:** ggplot2, dplyr, patchwork

## Requirements

### Python
- Python 3.12+
- pandas, numpy, librosa, matplotlib, torch, torchaudio

### R
- R 4.x
- tidyverse, glmmTMB, lme4, lmerTest, piecewiseSEM, DHARMa, performance, car, emmeans, pROC, ggplot2, patchwork, boot

### External software
- [HawkEars v1.0](https://github.com/jhuus/HawkEars) for automated species identification
- [SoX](https://sox.sourceforge.net/) for amplitude extraction
