# Sparse-Group Pliable Lasso <img src="man/figures/logo.png" align="right" height="139" alt="SGPL logo" />

`SGPL` is an R package implementing the **Sparse-Group Pliable Lasso (SGPL)**, a regularised varying-coefficient regression framework for high-dimensional data containing grouped predictors and modifying variables.

## About this repository

This repository accompanies the manuscript *Sparse-Group Pliable Lasso*. It contains the implementation of SGPL, the simulation and data analysis scripts, and the implementations of the competing methods used in the manuscript and its supplementary material. The sources of the data are given under [Data availability](#8-data-availability).

---

## What is this method about?

Modern data often display **effect modification**, where the effect of a main predictor $X$ on a response $Y$ depends on background characteristics or environmental modifiers $Z$.

While existing methods such as the **Pliable Lasso (PL)** capture varying coefficients and the **Group Pliable Lasso (GPL / svReg)** incorporate group-level structure, GPL has two limitations:

1. **Limited within-group main-effect sparsity:** GPL does not explicitly promote the selection of individual main effects within active predictor groups.
2. **Limited predictor-level hierarchical coupling:** Group-level hierarchical regularisation does not directly couple individual main effects with their corresponding interactions.

### The SGPL solution

The **Sparse-Group Pliable Lasso (SGPL)** introduces a unified, two-level regularisation framework that simultaneously promotes:

- **Group-level selection:** Selection of groups of main predictors and their associated interaction blocks.
- **Within-group predictor sparsity:** Selection of individual predictors within active groups through an element-wise $\ell_1$ penalty on the main-effect coefficients $\boldsymbol{\beta}$.
- **Predictor-level hierarchical coupling:** Encourages the inclusion of corresponding main effects when interactions are selected, without imposing strict hierarchy.
- **Within-block interaction sparsity:** Fine-grained selection of individual predictor–modifier interactions through an element-wise $\ell_1$ penalty on the interaction coefficients $\boldsymbol{\Theta}$.

---

## Supported models

The SGPL package supports:

- **Linear / Gaussian regression:** Squared-error loss.
- **Logistic regression:** Binary response with logistic loss.
- **Cox proportional hazards regression:** Survival analysis with negative partial log-likelihood.

---

## Installation

To install the version of SGPL associated with the manuscript, install the package directly from this repository:

```r
install.packages("devtools")

devtools::install_github("MJDavoudabadi/SGPL-paper")
```

Then load the package:

```r
library(SGPL)
```

A working C++ compilation environment is required to install the package and compile the accompanying implementations of the competing methods.

---

## Repository structure

The repository is organised as follows:

```text
SGPL-paper/
├── R/
├── src/
├── man/
├── tests/
├── modified-svReg/
│   ├── svreg_fast.cpp
│   └── svreg_fast_wrappers.R
├── reproducibility/
│   ├── ACC_data_comparison/
│   ├── PD_data_Logistic_PL_and_GPL/
│   ├── Runtime_evaluation/
│   ├── Sample_size_Effect/
│   ├── Simulation_comparison/
│   ├── alpha-sensitivity/
│   └── semisynthetic_alpha05/
├── DESCRIPTION
├── NAMESPACE
├── .Rbuildignore
├── LICENSE
├── LICENSE.md
└── README.md
```

### SGPL package source code

| Folder or file | Description |
|---|---|
| `R/` | R implementations and user-facing functions for model fitting, cross-validation, prediction and tuning-parameter selection. |
| `src/` | Compiled C++ implementations of computational routines used by SGPL. |
| `man/` | Package documentation, function reference manuals and associated figures. |
| `tests/` | Automated tests for checking package functionality and numerical behaviour. |
| `DESCRIPTION` | Package metadata, authorship, version information and dependencies. |
| `NAMESPACE` | Exported functions and imported package dependencies. |
| `.Rbuildignore` | Files and directories excluded when building the R package. |
| `LICENSE` and `LICENSE.md` | Package licensing information. |

---

## Implementations of competing methods

### `modified-svReg/`

This directory contains the accelerated implementations of the Pliable Lasso (PL) and Group Pliable Lasso (GPL) used in the Gaussian regression comparisons in the manuscript.

| File | Description |
|---|---|
| `svreg_fast.cpp` | C++ implementations of PL and GPL based on accelerated proximal-gradient optimisation. |
| `svreg_fast_wrappers.R` | R interfaces to the C++ solvers, including prediction and cross-validation routines that support common fold assignments across competing methods. |

These implementations are provided to facilitate reproducibility of the comparisons reported in the manuscript.

---

## Reproducing the manuscript results

The [`reproducibility/`](reproducibility/) directory contains the computational materials associated with the simulation studies, sensitivity analyses and data applications presented in the manuscript and supplementary material.

### 1. Main simulation study

Directory: [`reproducibility/Simulation_comparison/`](reproducibility/Simulation_comparison/)

This directory contains the scripts comparing SGPL, PL and GPL on simulated data. Within each of the 50 replications, all methods use the same training and test sets and the same cross-validation folds.

| File | Description |
|---|---|
| `SGPL_PL_GPL_comparison_n100_p12_K6_grouped_lowdim_cpp.R` | Low-dimensional setting, with 100 observations, 12 main predictors and six modifiers. |
| `SGPL_PL_GPL_comparison_n75_p100_K6_grouped_cpp.R` | High-dimensional setting, with 75 observations, 100 main predictors and six modifiers. |
| `svreg_fast.cpp` | Accelerated C++ implementations of PL and GPL used in the comparison. |
| `svreg_fast_wrappers.R` | R interfaces to the C++ solvers. |

The mixing parameter is set by `alpha` in the `cfg` list at the top of each script. Use `alpha = 0.80` for the main results and `alpha = 0.50` for the supplementary results.

### 2. ACC data application

Directory: [`reproducibility/ACC_data_comparison/`](reproducibility/ACC_data_comparison/)

This directory contains the materials for comparing PL, GPL and SGPL on the adrenocortical carcinoma (ACC) copy-number dataset.

| File | Description |
|---|---|
| `ACC_comparison.R` | Compares the predictive performance of PL, GPL and SGPL using repeated five-fold cross-validation with identical fold assignments across methods. |
| `ACC_CN500_SGPL_grouped_data.rds` | Processed ACC dataset containing the response, copy-number predictors, modifying variables and grouping information. |
| `svreg_fast.cpp` | Accelerated C++ implementations of PL and GPL used in the comparison. |

The analysis also supports a sensitivity experiment excluding the two chromosome-20 genes, SNRPB2 and PLCB1.

To perform the original analysis, use:

```r
drop_chr20 <- FALSE
```

To perform the chromosome-removal sensitivity analysis, change this setting to:

```r
drop_chr20 <- TRUE
```

The script generates CSV files containing the cross-validation results for individual repetitions and the corresponding summary statistics.

### 3. Parkinson's disease data application

Directory: [`reproducibility/PD_data_Logistic_PL_and_GPL/`](reproducibility/PD_data_Logistic_PL_and_GPL/)

This directory contains the logistic regression comparison and stability analysis for the Parkinson's disease (PD) microbiome dataset. The scripts download the data on first use (see [Data availability](#8-data-availability)).

| File | Description |
|---|---|
| `PD_logistic_comparison.R` | Main logistic regression analysis comparing PL, GPL and SGPL, including variable selection and predictive performance assessment. |
| `pl_gpl_logit.cpp` | C++ implementations of the logistic PL and GPL models. |
| `pl_gpl_logit.R` | R interfaces and supporting functions for the logistic PL and GPL implementations. |
| `PD_stability.R` | Stability analysis of the selected predictors and interactions. |
| `PD_part1_cv_without_theta0.csv` | Cross-validation results from the first part of the analysis. |
| `PD_part1_interactions_without_theta0.csv` | Selected predictor–modifier interactions. |
| `PD_part1_selected_ASVs_without_theta0.csv` | Selected amplicon sequence variants (ASVs). |
| `PD_part2_nested_cv_folds_without_theta0.csv` | Fold-level results from nested cross-validation. |
| `PD_part2_nested_cv_without_theta0.csv` | Results from the nested cross-validation analysis. |
| `PD_stability.csv` | Results of the stability analysis. |

### 4. Sensitivity to the training sample size

Directory: [`reproducibility/Sample_size_Effect/`](reproducibility/Sample_size_Effect/)

This directory contains the code for investigating the effect of increasing the training sample size on SGPL performance, as presented in Section C.4 of the supplementary material.

The script `SGPL_sample_size_p100_K6_grouped.R` considers:

- Training sample sizes $n \in \{50,75,100,150,200,300\}$.
- 100 main predictors and six modifying variables.
- 50 replications for each sample size.
- A fixed mixing parameter of $\alpha=0.8$.
- Tuning-parameter selection using the one-standard-error rule.

The analysis evaluates predictive accuracy, coefficient estimation and support recovery, and generates the summary statistics and figures associated with the sample size sensitivity analysis.

### 5. Sensitivity to the mixing parameter

Directory: [`reproducibility/alpha-sensitivity/`](reproducibility/alpha-sensitivity/)

This directory contains the scripts for investigating the sensitivity of SGPL to the mixing parameter $\alpha$ in both low- and high-dimensional settings.

| File | Description |
|---|---|
| `SGPL_alpha_sensitivity_n75_p100_K6_grouped.R` | Mixing-parameter sensitivity analysis in the high-dimensional setting, with 75 observations, 100 main predictors and six modifiers. |
| `SGPL_alpha_sensitivity_n100_p12_K6_grouped_lowdim.R` | Mixing-parameter sensitivity analysis in the low-dimensional setting, with 100 observations, 12 main predictors and six modifiers. |

Both analyses consider:

$$
\alpha \in \{0.2,0.4,0.5,0.6,0.7,0.8,0.9\}.
$$

The scripts generate replication-level results, summary statistics, paired comparisons against the reference value $\alpha=0.8$, and figures illustrating the trade-off between prediction, coefficient estimation and support recovery.

### 6. Semi-synthetic simulation study

Directory: [`reproducibility/semisynthetic_alpha05/`](reproducibility/semisynthetic_alpha05/)

This directory contains the computational materials associated with the semi-synthetic simulation study using a mixing parameter of $\alpha=0.5$.

The analysis uses a data-driven simulation setting to assess model performance under a more realistic predictor structure. It is based on the PD microbiome dataset, which the script downloads on first use.

| File | Description |
|---|---|
| `semisynthetic_alpha05.R` | Runs the semi-synthetic simulation study and the paired comparisons between methods. |
| `svreg_fast.cpp` | Accelerated C++ implementations of PL and GPL used in the comparison. |

### 7. Runtime evaluation

Directory: [`reproducibility/Runtime_evaluation/`](reproducibility/Runtime_evaluation/)

The script `SGPL_runtime_evaluation.R` compares the SGPL solver with blockwise updating (`cached = TRUE`) with the version that recomputes the residual and penalty from the full coefficient vector (`cached = FALSE`), as reported in Section G of the supplementary material. It varies the sample size, the number of predictors and the number of modifiers, with 50 datasets per configuration.

Timings depend on the computer, so they will not match the reported values exactly. Run the script in a single R session on an otherwise idle computer.

### 8. Data availability

**Parkinson's disease data.** The PD microbiome and nutrition data of Xu et al. (2023) are not stored in this repository. They are publicly available as `PD.rda` in the [NEMoE repository](https://github.com/SydneyBioX/NEMoE). The PD and semi-synthetic scripts download this file automatically the first time they are run, so an internet connection is needed for the first run.

**ACC data.** The original adrenocortical carcinoma data are from The Cancer Genome Atlas (TCGA) and are publicly available through the [Genomic Data Commons](https://portal.gdc.cancer.gov/projects/TCGA-ACC) and the Bioconductor package [`curatedTCGAData`](https://bioconductor.org/packages/curatedTCGAData/). The processed file used in the manuscript, `ACC_CN500_SGPL_grouped_data.rds`, is provided in [`reproducibility/ACC_data_comparison/`](reproducibility/ACC_data_comparison/).

Please cite the original data sources when using these data.

---

## General reproducibility instructions

To reproduce the computational analyses:

1. Clone or download this repository.
2. Install the manuscript-specific version of the SGPL package.
3. Install any additional R packages required by the individual analysis scripts.
4. Ensure that a suitable C++ compilation environment is available.
5. Set the R working directory to the folder containing the script, then run it, following the configuration and instructions provided within each script.
6. The `alpha-sensitivity` scripts reuse the output of the primary simulation studies when it is available. Otherwise, they regenerate the simulated datasets from the seeds.

Some analyses involve repeated cross-validation and multiple simulation replications and may therefore require substantial computational time.

---

## Citation

If you use the SGPL package or the accompanying computational materials in your research, please cite the associated *Sparse-Group Pliable Lasso* manuscript.
