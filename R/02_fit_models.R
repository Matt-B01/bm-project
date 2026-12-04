# Fit all models to the real NCCTG lung cancer data, then compute everything that
# needs the per-observation log-likelihood (DIC, WAIC/LOO, CPO, bridge sampling)
# plus posterior predictive checks, Cox-Snell residuals and frequentist fits.
# Run from the bm-project folder:  Rscript R/02_fit_models.R

source("R/00_packages.R")
source("R/functions.R")
dir.create("results", showWarnings = FALSE)

df <- prep_lung()
X  <- make_X(df)
X0 <- make_X(df, sex = FALSE)

fit_one <- function(model, X, prior = prior_sets$base, seed = 2026)
  fit_mcmc(model, df$time, df$d, X, prior = prior,
           n.burn = 2000, n.iter = 8000, seed = seed)

cat("\n== Main models ==\n")
fits <- list(
  exponential   = fit_one("exponential", X),
  weibull       = fit_one("weibull", X),
  lognormal     = fit_one("lognormal", X),
  weibull_nosex = fit_one("weibull", X0)
)

cat("\n== Prior sensitivity (Weibull) ==\n")
sens <- list(
  vague         = fit_one("weibull", X,  prior_sets$vague),
  inform        = fit_one("weibull", X,  prior_sets$inform),
  inform_nosex  = fit_one("weibull", X0, prior_sets$inform)
)

cat("\n== Model comparison ==\n")
main <- c("exponential", "weibull", "lognormal", "weibull_nosex")
dic  <- t(sapply(fits[main], dic_manual))
lw   <- lapply(fits[main], loo_waic)
cpos <- lapply(fits[main], cpo)
lpml <- sapply(cpos, sum)
ml   <- lapply(c(fits, sens), marg_lik)
logml <- sapply(ml, function(b) b$logml)

comparison <- data.frame(
  model = main,
  dic[, c("Dbar", "pD", "DIC", "pV", "DIC_V")],
  WAIC  = sapply(lw, function(x) x$waic$estimates["waic", "Estimate"]),
  LOOIC = sapply(lw, function(x) x$loo$estimates["looic", "Estimate"]),
  LPML  = lpml,
  logML = logml[main],
  row.names = NULL)
print(comparison)

bayes_factors <- c(
  log_BF_weibull_vs_exponential = logml[["weibull"]] - logml[["exponential"]],
  log_BF_weibull_vs_lognormal   = logml[["weibull"]] - logml[["lognormal"]],
  log_BF_sex_base   = logml[["weibull"]] - logml[["weibull_nosex"]],
  log_BF_sex_inform = logml[["inform"]]  - logml[["inform_nosex"]])
print(bayes_factors)

cat("\n== Posterior predictive checks and residuals ==\n")
ppc <- lapply(fits[c("exponential", "weibull", "lognormal")], ppc_survival, nrep = 1000)
coxsnell <- lapply(fits[c("exponential", "weibull", "lognormal")], cox_snell)

cat("\n== Frequentist fits ==\n")
S <- survival::Surv(df$time, df$d)
freq <- list(
  exponential = survival::survreg(S ~ female + age10 + ecog, data = df, dist = "exponential"),
  weibull     = survival::survreg(S ~ female + age10 + ecog, data = df, dist = "weibull"),
  lognormal   = survival::survreg(S ~ female + age10 + ecog, data = df, dist = "lognormal"),
  cox         = survival::coxph(S ~ female + age10 + ecog, data = df)
)
freq_ph <- list(exponential = survreg_ph(freq$exponential), weibull = survreg_ph(freq$weibull))

# drop the bulky log-likelihood arrays before saving
strip <- function(f) { f$ll <- NULL; f }
saveRDS(list(df = df, fits = lapply(fits, strip), sens = lapply(sens, strip),
             comparison = comparison, bayes_factors = bayes_factors, logml = logml,
             cpo = cpos, loo = lapply(lw, function(x) x$loo),
             ppc = ppc, coxsnell = coxsnell, freq = freq, freq_ph = freq_ph),
        "results/fits.rds")
cat("\nSaved results/fits.rds\n")
