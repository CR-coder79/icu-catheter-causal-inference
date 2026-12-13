# Does Right Heart Catheterisation Help or Harm? A Causal Inference Study in R

Doctors chose which critically ill patients received a right heart catheter (RHC), and they chose sicker patients. This project uses modern causal inference methods to estimate the effect of RHC on death within 30 days, using data on **5,735 critically ill adults** from the SUPPORT study (Connors et al., 1996).

## Methods

- **Causal diagram (DAG)** setting out the assumptions: exchangeability, positivity and consistency
- **Balance checks** with standardised mean differences (SMD), written by hand
- **Regression adjustment** with g-computation
- **Propensity score** model, C-statistic and overlap check
- **Propensity score matching** (1:1, caliper 0.2 SD, MatchIt) with cluster-robust standard errors
- **Inverse probability weighting** with stabilised weights, effective sample size and a truncation check
- **Doubly robust estimation** (augmented IPW), written from scratch
- **500-sample bootstrap** confidence intervals
- **E-value** sensitivity analysis for unmeasured confounding

## Main findings

| Method | Extra deaths per 100 patients with RHC (95% CI) |
|--------|-------------------------------------------------|
| Unadjusted | 7.4 (4.8 to 9.9) |
| Regression (g-computation) | 5.6 (3.2 to 8.3) |
| Propensity score matching (ATT) | 5.9 (2.7 to 9.1) |
| Inverse probability weighting | 5.7 (2.7 to 9.2) |
| Doubly robust (AIPW) | 5.8 (3.0 to 9.1) |

- RHC patients were much sicker: 35 of 67 confounder columns were unbalanced before adjustment, and none were after matching or weighting.
- Every adjusted method agrees: about **6 extra deaths per 100 patients** within 30 days (risk ratio 1.18), and the result held at 180 days.
- The **E-value is 1.65** (1.38 for the confidence limit), so a moderately strong unmeasured confounder, such as bedside clinical judgement, could explain the result. A later UK randomised trial (PAC-Man, 2005) found no clear benefit or harm.

![Estimates by method](output/chart_estimates.png)

## Repository structure

```
rhc_causal_analysis.R   The full analysis (14 steps, with comments)
data/                   Put rhc.csv here (see data/README.txt)
output/                 Results tables and charts
report/                 The full write-up (PDF)
```

## How to run

1. Install R and the packages: `install.packages(c("MatchIt", "sandwich", "lmtest"))`
2. Download `rhc.csv` from https://hbiostat.org/data/repo/rhc.csv into the `data` folder.
3. Run `Rscript rhc_causal_analysis.R` (the bootstrap takes about five minutes).

## Limitations

The data comes from five US hospitals between 1989 and 1994. Three mostly missing columns were left out, "RHC" was used differently by different doctors, and no observational method can adjust for confounders that were not measured.

## Data and licence

Data: Vanderbilt University Department of Biostatistics, https://hbiostat.org/data/. Original study: Connors, A.F. et al. (1996) JAMA, 276(11), pp. 889-897.

Code: MIT (see `LICENSE`).
