# AI-mrEMVI: Artificial Intelligence for Evaluation of MRI-Detected Extramural Vascular Invasion in Rectal Cancer

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![R 4.0+](https://img.shields.io/badge/R-4.0+-blue.svg)](https://www.r-project.org/)

## 📌 Project Overview

This repository contains the official codebase for our study evaluating an artificial intelligence deep learning model (based on the **nnUNet v2** framework) for predicting magnetic resonance extramural venous invasion (mrEMVI) in rectal cancer.

The analysis pipeline covers everything from 3D image mask status extraction and clinical data integration, to rigorous diagnostic performance evaluation (including complete 95% confidence intervals) and advanced survival prognosis analysis (Kaplan-Meier and Cox regression). The code design strictly follows international standardized reporting guidelines for medical imaging AI research, ensuring absolute reproducibility of our multicenter validation results.

---

## 🗂️ Code Structure and Features

The 9 core scripts in this repository are numbered sequentially according to the data flow and analysis logic. Please review or execute them in numerical order:

### Phase 1: Image Post-processing and Data Preparation

* **`00_Extract_AI_mrEMVI_Status.py`**: Automatically scans and parses 3D NIfTI mask files (`.nii.gz`) generated across multicenter cohorts. It determines and extracts the patient-level AI-mrEMVI positive/negative status based on the spatial distribution logic of Labels 2 and 3.
* **`01_Data_Preprocessing.R`**: The core data cleaning script. It merges the extracted AI prediction status with the multicenter clinical follow-up database, handles missing values, and standardizes/factorizes baseline characteristics and survival variables.

### Phase 2: Performance Evaluation and Agreement Analysis

* **`02_Clinical_Characteristics.R`**: Automatically calculates and generates baseline clinical and pathological characteristics tables for each validation cohort (Table 1).
* **`03_Diagnostic_Performance.R`**: Calculates independent diagnostic performance metrics for the AI model (Accuracy, Sensitivity, Specificity, PPV, NPV, AUC) and their 95% CIs using the Wilson method. Also includes a customized fan-shaped confusion matrix visualization.
* **`04_Extract_Segmentation_Metrics.py`**: Batch parses the `summary.json` files output by the segmentation network, extracting voxel-level segmentation metrics (e.g., Dice coefficient) and calculating 95% confidence intervals.
* **`05_Inter_Observer_Agreement.R`**: Uses Cohen's Kappa to evaluate diagnostic agreement between the AI and radiologists of varying experience levels, performs two-sided Z-tests, and outputs a standardized agreement heatmap. Standard errors are derived directly from `irr::kappa2()` using the correct Cohen (1960) formula.

### Phase 3: Survival Analysis and Incremental Value Validation

* **`06_Kaplan_Meier_Survival.R`**: Performs Disease-Free Survival (DFS) and Overall Survival (OS) Kaplan-Meier survival analysis, supporting subgroup robustness validation across multicenter independent cohorts and multi-dimensional clinical/imaging parameters.
* **`07_Cox_Regression_Analysis.R`**: Executes univariate and multivariate Cox proportional hazards regression models (Table 2) and includes the prerequisite test for the model: the Schoenfeld residuals test for the Proportional Hazards (PH) assumption.
* **`08_Incremental_Value_Analysis.R`**: Utilizes the bootstrap internal resampling technique (1000 iterations) to compute the optimism-corrected C-index for three competing models ("clinical base model", "clinical + radiologist mrEMVI", and "clinical + AI-mrEMVI"), quantitatively demonstrating the incremental prognostic value of AI-mrEMVI. Optimism correction follows Harrell's method: `corrected C = apparent C − optimism`.

---

## ⚖️ Supplementary Model Comparison

To verify the optimal applicability of the backbone model (nnUNet v2), this study synchronously trained advanced deep learning models such as **UNETR++**, **TransUNet**, and **SegResNet** for head-to-head comparisons.

To ensure absolute fairness and rigor in the comparison:

1. **Classification Performance Comparison:** The NIfTI masks for all comparative models were extracted using the exact same threshold logic as the primary model. The `03_Diagnostic_Performance.R` script in this repository was directly reused to calculate Accuracy, Sensitivity, Specificity, and AUC.
2. **Segmentation Performance Comparison:** Voxel-level Dice scores were extracted and evaluated using the `04_Extract_Segmentation_Metrics.py` script with the exact same statistical methodology (including 95% CIs).

---

## 🛠️ Dependencies and Configuration

### R Environment Dependencies

The statistical analysis and visualization in this project rely on the R environment and the following core packages. Please ensure they are installed before running the R scripts:

```r
required_packages <- c(
  "tidyverse", "survival", "survminer", "finalfit",
  "tableone", "pROC", "irr", "boot", "ggsci",
  "kableExtra", "binom", "reshape2", "openxlsx"
)
install.packages(required_packages)
```

### Python Environment

Python scripts are primarily used for NIfTI medical image parsing and JSON result extraction. Python 3.8+ is recommended:

```bash
pip install numpy scipy nibabel
```

---

## 🚀 Quick Start Guide

1. Place the original clinical Excel/CSV data tables in the `./data/` directory.
2. Place the NIfTI mask folders generated by the AI models in the `./data/masks/` directory.
3. Run `00_Extract_AI_mrEMVI_Status.py` followed by `01_Data_Preprocessing.R` to complete data integration. The preprocessing script will automatically save three CSV files to `./data/` for use by all downstream scripts.
4. Execute scripts `02` through `08` in order as needed. All statistical tables (CSV) will be output to `./results/`, and all high-resolution figures (PDF/PNG) will be saved to `./plots/`.

> **Note:** Each script from `02` onward loads data independently via `read.csv()` and can be run in isolation without relying on a pre-loaded R environment.

---

## 📁 Expected Directory Structure

```
.
├── data/
│   ├── Raw_Clinical_Data.xlsx
│   ├── FDCC_FollowUp.xlsx
│   ├── masks/
│   │   ├── SYSU6/
│   │   ├── SXCH/
│   │   ├── GDPH/
│   │   └── FDCC/
│   └── (preprocessed CSVs generated by 01_Data_Preprocessing.R)
├── results/
│   └── (statistical tables output by R scripts)
├── plots/
│   └── KM_Curves/
│       └── (KM curve PDFs output by 06_Kaplan_Meier_Survival.R)
├── 00_Extract_AI_mrEMVI_Status.py
├── 01_Data_Preprocessing.R
├── 02_Clinical_Characteristics.R
├── 03_Diagnostic_Performance.R
├── 04_Extract_Segmentation_Metrics.py
├── 05_Inter_Observer_Agreement.R
├── 06_Kaplan_Meier_Survival.R
├── 07_Cox_Regression_Analysis.R
└── 08_Incremental_Value_Analysis.R
```

---

## 📄 Data Availability Statement

Due to patient privacy protections and ethical restrictions regarding medical data sharing among collaborating hospitals, the original MRI imaging data and clinical follow-up databases containing sensitive personal information cannot be made publicly available in this repository. However, the core analysis code used in the study is fully open-sourced here for academic reference and methodological reproduction. For algorithm verification or collaboration requests, please contact the corresponding author to obtain a de-identified data sample.