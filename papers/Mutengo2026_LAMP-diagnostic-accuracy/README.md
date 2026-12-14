# Mutengo et al. — Diagnostic accuracy of molecular and non-molecular assays for urogenital schistosomiasis, Zambia

Analysis script for:

> Mutengo MM et al. Diagnostic accuracy of molecular and non-molecular assays for urogenital schistosomiasis in Zambian schoolchildren: a latent class and composite reference standard analysis. *Tropical Medicine and Health* (under review).

## Contents

| Script | Table | Description |
|---|---|---|
| `agreement_mcnemar.R` | Additional file 2 (Table S2) | Pairwise agreement between the six tests: percentage of overall agreement, Cohen's kappa with asymptotic 95% confidence interval, test of κ = 0 and Landis and Koch category |
| | Additional file 3 (Table S3) | Pairwise comparison of sensitivity and specificity within each reference standard (microscopy, latent class analysis, composite reference standard) with the exact McNemar test and Holm adjustment |

The latent class analysis itself (randomLCA) can be run with the general script [`general/diagnostics/random_lca.R`](../../general/diagnostics/random_lca.R). Sensitivity, specificity, predictive values and likelihood ratios (Tables 2–4) were calculated with the MedCalc diagnostic test calculator, as stated in the article.

## Data

`data/Table_S1.xlsx` is Additional file 1 (Table S1) of the article: one row per participant (n = 89) with the result (POSITIVE/NEGATIVE) of qPCR, microscopy, Sh-LAMP (`LAMP-Sh`), LAMP-G, microhaematuria (`HAEMATURIA`) and ELISA, and the classification by latent class analysis (`LCA_RESULT`) and the composite reference standard (`CRS`). The header is on the third row of the sheet. It contains no identifying information.

## Usage

From this folder:

```bash
Rscript agreement_mcnemar.R
```

The script writes `results/Table_S2_kappa.csv` and `results/Table_S3_mcnemar.csv`.

## Requirements

R (tested with R 4.5.3) and the `readxl` package, which the script installs if it is missing. All tests use base R (`stats`).

## Method notes

- **Kappa.** The 95% confidence interval uses the asymptotic standard error √(*p*o(1 − *p*o) / (*n*(1 − *p*e)²)); the test of κ = 0 uses √(*p*e / (*n*(1 − *p*e))).
- **McNemar.** The exact two-sided test is a binomial test on the discordant pairs. Sensitivity is compared among participants positive by the reference standard and specificity among those negative by it. Microscopy is not compared with itself when microscopy is the reference, so there are 10 pairs per measure for microscopy and 15 for LCA and the CRS (80 comparisons in total).
- **Multiple comparisons.** p-values are adjusted with the Holm method within each combination of reference standard and measure.

## Citation

If you use this script, please cite the article above.
