# Extension: weight loss as a covariate, with its missing values imputed inside
# the MCMC sampler (course slides on missing data), compared with a complete-case
# analysis that simply drops the patients with a missing value.
# Run from the bm-project folder:  Rscript R/03_missing_data.R

source("R/00_packages.R")
source("R/functions.R")
dir.create("results", showWarnings = FALSE)

df  <- prep_lung()
mis <- which(is.na(df$wt.loss))
cat(sprintf("%d patients with missing weight loss (%d deaths)\n", length(mis), sum(df$d[mis])))

cat("\n== Imputation inside the sampler (n = 227) ==\n")
imp <- fit_impute(df, n.burn = 2000, n.iter = 8000)

cat("\n== Complete-case analysis (patients with missing weight loss dropped) ==\n")
cc  <- df[-mis, ]
Xcc <- cbind(make_X(cc), wt10 = cc$wt.loss / 10)
fit_cc <- fit_mcmc("weibull", cc$time, cc$d, Xcc, n.burn = 2000, n.iter = 8000, keep_ll = FALSE)

# convergence summary
conv <- function(s, pars) c(
  max.PSRF = max(coda::gelman.diag(s[, pars], multivariate = FALSE)$psrf[, 1]),
  min.ESS  = min(coda::effectiveSize(s[, pars])))
p_imp <- grep("^(beta_|r$|gamma_|sigma_w|wt10_mis)", colnames(imp$samples[[1]]), value = TRUE)
p_cc  <- grep("^(beta_|r$)", colnames(fit_cc$samples[[1]]), value = TRUE)
print(rbind(imputation = conv(imp$samples, p_imp), complete_case = conv(fit_cc$samples, p_cc)))
print(imp$acc)

saveRDS(list(imp = imp, cc = fit_cc, mis = mis, n_cc = nrow(cc)), "results/missing.rds")
cat("\nSaved results/missing.rds\n")
