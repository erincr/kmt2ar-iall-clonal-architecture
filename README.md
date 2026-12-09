# Dynamic clonal architecture and MRD in KMT2A-rearranged infant ALL

Code for "Dynamic Clonal Architecture and Minimal Residual Disease in KMT2A-Rearranged Acute Lymphoblastic Leukemia in Infants".

## Data

The scripts read igHTS data (Adaptive Biotechnologies clonoSEQ) and clinical metadata from:

- **COG AALL15P1** 
- **COG AALL0232 / AALL0331** 

The data are not included in this repository and are subject to Children's Oncology Group data-sharing approval.

## Setup

1. Copy `config_template.R` to `config.R` and fill in the locations on your machine.
2. Build the repertoire caches once: `Rscript data_prep/cache_infant_data.R` and
   `Rscript data_prep/cache_noninfant_data.R`.
3. Run the figure scripts (table below), e.g. `Rscript figures/fig1.R`.

## Table of contents

Outputs are written to `output/`.

| Script | Paper panels | Output files |
|---|---|---|
| `figures/fig1.R` | Fig. 1C, 1D | `fig1c.pdf`, `fig1d.pdf` |
| `figures/fig2.R` | Fig. 2A, 2B, 2C | `fig2a.pdf`, `fig2b.pdf`, `fig2c.pdf` |
| `figures/fig3.R` | Fig. 3A, 3B, 3C, 3D | `fig3a.pdf` … `fig3d.pdf` |
| `figures/fig4.R` | Fig. 4E, S8B | `fig4e.pdf`, `figS8b.pdf` |
| `figures/figS3.R` | Fig. S3B | `figS3b.pdf` |
| `figures/figS4.R` | Fig. S4 | `figS4.pdf` |
| `figures/figS5_S7.R` | Fig. S5, S7 | `figS5.pdf`, `figS7.pdf` |
| `figures/figS6.R` | Fig. S6 | `figS6.pdf` |

`fig2.R` and `figS6.R` call TabPFN through Python (`TABPFN_PYTHON` in `config.R`). `figS6.R` is slow.
Test results for Figs. 3C, S4, S5, S6 and S7 are also saved as CSV files in `output/stats/`.

Panels not made by this code: Figs. 1A, 1B, 4A–D, 5 and 6; Figs. S1, S2, S3A, S8A and S9–S11;
Tables 1, 2, S1 and S2.

Shared code lives in `R/`: `setup.R` (config, constants, plot style), `load_data.R`, `ml.R` (classifier features), `v_rank.R` (IGHV gene distance rank), `v_locs.R` (IMGT gene order), and `persistence_data.R` / `persistence_plot.R` (Figs. 4E, S8B).

## Definitions used in the code

- **DJ-only fraction:** DJ reads / IgH reads (IgH = `IGH` + `IGH_D`), per patient.
- **Locus composition:** fraction of all Ig reads (IgH VDJ, IgH DJ, Igκ, Igλ), compared using a two-sided Wilcoxon rank-sum test, BH-adjusted across the four loci.
- **IGHV genes shown in Fig. S4:** every IGHV gene with an IMGT locus position whose median usage is above 0 in at least one group, in IMGT gene order (`R/v_locs.R`).
- **IGHV gene distance rank:** IMGT IGH locus gene-order position (IMGT, updated 16/03/2026). Higher = more D-proximal.
- **DJ stem:** the 6 nt immediately 5′ of IGHJ, plus the IGHJ call. A stem is *abundant* at >= 5% of IgH reads.
- **Non-infant subgroups:** single-lesion rule. Patients with any untested marker or more than one lesion are excluded (except for patients with DT + TT, which we combine into a single category).

## Requirements

R >= 4.4 (analyses were run in R 4.6.1) with data.table, ggplot2, ggh4x, readxl, glmnet, grf, xgboost, pROC, callr, reticulate, patchwork and showtext; Python with `tabpfn`.

