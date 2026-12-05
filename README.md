# Bayesian survival analysis of the NCCTG lung cancer trial

Final project for Bayesian Modelling 2026/27. It is a fully Bayesian analysis of `survival::lung` using Weibull, exponential and log-normal survival models with right censoring. The MCMC samplers are written by hand in R.

## How to reproduce

Run everything from this folder (R 4.6 and Quarto 1.11; no JAGS and no LaTeX needed):

```
Rscript R/01_simulation.R     # parameter-recovery study      -> results/sim.rds   (~2 min)
Rscript R/02_fit_models.R     # all fits, comparison, checks  -> results/fits.rds  (~3 min)
Rscript R/03_missing_data.R   # weight loss with imputation   -> results/missing.rds (~1 min)
quarto render report.qmd      # report.pdf (Typst engine)
```

If Quarto can't find R, set `QUARTO_R` to the folder that contains `Rscript.exe`, for example `C:\Program Files\R\R-4.6.2\bin`.

## Files

| File | Content |
|---|---|
| `R/00_packages.R` | installs and loads the CRAN packages |
| `R/functions.R` | data preparation, MCMC samplers (random-walk Metropolis; Gibbs with data augmentation), DIC/WAIC/LOO/CPO, bridge sampling, posterior predictive checks, Cox–Snell residuals, frequentist helpers |
| `R/01_simulation.R` | step 3 of the guidelines: recovering parameters from simulated data |
| `R/02_fit_models.R` | fits on the real data and every quantity used in the report |
| `R/03_missing_data.R` | extension: weight loss as a covariate, its missing values imputed inside a Metropolis-within-Gibbs sampler, compared with a complete-case analysis |
| `models/*.jags` | equivalent BUGS/JAGS specification of each model (documentation; not run) |
| `report.qmd` | the written report |

JAGS could not be used on the original machine because Windows Smart App Control blocks its unsigned binaries. That is why the samplers are written in R.
