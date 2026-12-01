# Gaussian Decomposition and Pigment Retrieval from Phytoplankton Absorption Spectra for Sea-Bird AC-S

MATLAB workflow for Gaussian decomposition of phytoplankton absorption spectra (**a<sub>ph</sub>(λ)**), retrieval of phytoplankton pigment concentrations using calibrated shape–magnitude Multiple Linear Regression (MLR) models, and optional hierarchical clustering of retrieved pigment composition.

## Overview

This repository provides an application example of the calibrated methodology, without requiring model retraining, HPLC measurements or MAT files. It retrieves total chlorophyll-*a* (TChla) and 13 diagnostic pigments: Chlc3, Chlc2, Peri, But, Fuco, Hex, Pras, Neo, Viola, Lut, Allo, Zea and TChlb.

The methodology is described in Costanzo et al., *Estimation of phytoplankton community composition from continuous spectrophotometric measurements in coastal waters* (under review).

## Prerequisite

The input is phytoplankton absorption, **a<sub>ph</sub>(λ)**, in m⁻¹, not total particulate absorption. For Sea-Bird AC-S measurements, non-algal particle absorption **a<sub>NAP</sub>(λ)** should first be estimated and subtracted from particulate absorption using the [companion repository](https://github.com/margherolla/anap-pigments-retrieval), which estimates a<sub>NAP</sub>(λ) from c<sub>p</sub>(660).

## Workflow

```text
Phytoplankton absorption spectra
        ↓
Gaussian decomposition (12 components)
        ↓
Gaussian amplitudes and spectral reconstruction
        ↓
Calibrated shape–magnitude MLR + TChla retrieval
        ↓
Pigment concentrations
        ↓
Relative pigment composition
        ↓
Optional hierarchical clustering of pigments
```

## Retrieval methodology

### Gaussian decomposition

The original Gaussian decomposition function is retained. Twelve Gaussian components with nominal centers at 410, 434, 451, 474, 496, 524, 560, 594, 634, 658, 676 and 700 nm are fitted using uncertainty-weighted non-negative least squares over 410–700 nm. The example runs without AC-S spectral un-smoothing (`acs = 0`).

### Shape–magnitude MLR

Let G₄₃₄, G₄₉₆, G₅₂₄ and G₆₇₆ denote the four selected Gaussian amplitudes (m⁻¹). Define:

$$S = G_{434}+G_{496}+G_{524}+G_{676}$$

$$f_{434}=G_{434}/S,\qquad f_{496}=G_{496}/S,\qquad f_{524}=G_{524}/S$$

For each diagnostic pigment, the calibrated model is:

$$\log_{10}(P_i)=\beta_{0,i}+\beta_{1,i}\log_{10}(S)+\beta_{2,i}f_{434}+\beta_{3,i}f_{496}+\beta_{4,i}f_{524}$$

Concentrations Pᵢ are obtained by back-transformation (10 raised to the predicted value) and expressed in mg m⁻³. The magnitude term represents the combined amplitude of the four selected Gaussians, while the three fractions describe their relative contributions. The fourth fraction is implicit because the four fractions sum to one.

TChla is retrieved separately:

$$\log_{10}(\mathrm{TChla})=a+b\log_{10}(G_{676})$$

Eleven diagnostic pigments use global coefficients. Hex and But use regime-specific coefficients, selected using **retrieved** TChla in this absorption-only application:

- LOW: TChla ≤ 0.387509 mg m⁻³.
- HIGH: TChla > 0.387509 mg m⁻³.

The diagnostic pigment MLR requires all four selected amplitudes to be finite and strictly positive. Invalid predictions are represented by NaN. TChla can be retrieved independently when G₆₇₆ is finite and positive.

### Relative pigment composition and optional clustering

Relative composition is calculated as Pᵢ divided by the sum of the 13 diagnostic pigment concentrations (excluding TChla). Only rows with finite, strictly positive concentrations for all 13 pigments are included. Hierarchical clustering groups pigments, not stations, using correlation distance and Ward linkage, with three clusters by default. Cluster membership is calculated from the supplied dataset rather than loaded from a predefined table.

## Repository structure

```text
.
├── data/
│   └── example_aph_stations.xlsx
├── models/
│   ├── FINAL_MLR_coefficients.csv
│   └── FINAL_TChla_agaus676_model.csv
├── functions/
│   ├── load_aph_excel.m
│   ├── spectral_decomp_aph.m
│   ├── predict_pigments_from_gaussians.m
│   └── cluster_pigments_stations.m
├── outputs/
├── figures/
├── run_gaussian_pigment_example.m
└── README.md
```

## Input data

The supplied Excel workbook contains one spectrum per row. Absorption columns are named `aph_410`, `aph_(410)` or similar; associated uncertainty columns are named `aph_sd_410`, `aph_sd_(410)` or similar. Decimal wavelengths such as `aph_410p5` are also supported. Wavelengths are in nm; absorption and its uncertainty are in m⁻¹. Use spectra covering the 410–700 nm fitting interval. Supply positive spectral uncertainties when available; the loader uses a 5% relative uncertainty fallback for positive absorption values where uncertainty is missing or nonpositive. Other columns (e.g., station identifiers and coordinates) are retained as metadata.

## Running the workflow

Clone or download the repository, open its root directory in MATLAB and run:

```matlab
run_gaussian_pigment_example
```

The script uses paths relative to its own location. To use your own input workbook, edit `input_file` in the user settings. Set `perform_clustering = false` to disable hierarchical clustering; `nPigmentClusters` controls the requested number of pigment clusters.

### MATLAB requirements

- MATLAB with support for `readtable`, `tiledlayout` and `exportgraphics` (R2020a or later is a reasonable starting point; minimum version has not been tested).
- Optimization Toolbox for `lsqnonneg` in the Gaussian decomposition.
- Statistics and Machine Learning Toolbox for hierarchical clustering and `nanmean` in the original Gaussian decomposition function.

## Outputs

Tables are written to `outputs/`:

| File | Contents |
| --- | --- |
| `gaussian_amplitudes.csv` | Metadata, 12 Gaussian amplitudes and reconstruction RMSE and R² |
| `pigment_concentrations.csv` | Metadata, TChla and 13 diagnostic pigment concentrations |
| `gaussian_pigment_predictions.csv` / `.xlsx` | Combined Gaussian, reconstruction and pigment results |
| `pigment_sumPigment_fractions.csv` | Relative pigment fractions (clustering enabled) |
| `pigment_fractions_with_metadata.csv` | Relative fractions with metadata (clustering enabled) |
| `pigment_clusters.csv` | Pigment cluster membership (successful clustering) |
| `clustering_valid_rows.csv` | Metadata and row eligibility for clustering (clustering enabled) |

Figures are written to `figures/`:

- `gaussian_reconstruction_examples.png`: measured and reconstructed absorption, individual Gaussian components and residuals for example spectra. RMSE (m⁻¹) and R² are evaluated over 410–700 nm at available measured wavelengths.
- `relative_pigment_composition.png`: stacked relative contributions of the 13 diagnostic pigments across valid input rows.
- `pigment_dendrogram.png`: hierarchical clustering of retrieved pigment fractions, when clustering succeeds.

The reconstruction diagnostics describe spectral fit quality, not independent validation of pigment retrieval. Relative composition and clustering are exploratory analyses of retrieved concentrations. For calibration, validation and scientific interpretation, refer to the associated manuscript.

## Citation

If you use this repository, please cite:

**Costanzo, M., Brando, V. E., Boss, E., Chase, A. P., & Doxaran, D.**, 2026. *A novel approach to estimate non-algal particle absorption for improved retrieval of pigment concentrations in coastal waters.*

and

**Costanzo, M., Brando, V. E., Boss, E., Chase, A. P., Doxaran, D. & Organelli, E.**, under review. *Estimation of phytoplankton community composition from continuous spectrophotometric measurements in coastal waters.*

For Gaussian decomposition, see also Chase et al. (2014), *Decomposition of in situ particulate absorption spectra*, Methods in Oceanography, https://doi.org/10.1016/j.mio.2014.02.022.
