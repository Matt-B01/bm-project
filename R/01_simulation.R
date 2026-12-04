# Step 3 of the guidelines: can a fully Bayesian analysis recover the parameters
# of the Weibull PH model from data simulated from the model itself?
# Run from the bm-project folder:  Rscript R/01_simulation.R

source("R/00_packages.R")
source("R/functions.R")
dir.create("results", showWarnings = FALSE)

df <- prep_lung()
X  <- make_X(df)                      # keep the real covariate configuration

# "true" values, close to what one expects for these data (time in years)
truth <- c(-0.40, -0.50, 0.10, 0.40, 0.90, 1.30)   # intercept, female, age10, ecog1, ecog2, r
names(truth) <- c(paste0("beta_", colnames(X)), "r")
beta_true <- truth[1:ncol(X)]
r_true    <- truth[["r"]]

cmax <- tune_cmax(X, beta_true, r_true, target = 0.28)
cat(sprintf("Uniform censoring bound giving ~28%% censoring: %.2f years\n", cmax))

n_rep <- 50
set.seed(2026)
res <- vector("list", n_rep)
detailed <- NULL
cens_rate <- numeric(n_rep)

for (k in seq_len(n_rep)) {
  sim <- simulate_weibull_ph(X, beta_true, r_true, cmax)
  cens_rate[k] <- 1 - mean(sim$d)
  fit <- fit_mcmc("weibull", sim$time, sim$d, X, n.burn = 1000, n.iter = 3000,
                  keep_ll = FALSE, quiet = TRUE, seed = 1000 + k)
  s <- post_summary(fit$samples, names(truth))
  s$truth <- truth[s$parameter]
  s$rep <- k
  s$rhat <- coda::gelman.diag(fit$samples[, names(truth)], multivariate = FALSE)$psrf[, 1]
  res[[k]] <- s
  if (k == 1) detailed <- list(fit = fit, data = sim)
  cat(sprintf("replicate %2d / %d done (censoring %.0f%%)\n", k, n_rep, 100 * cens_rate[k]))
}

res <- do.call(rbind, res)
recovery <- res |>
  dplyr::group_by(parameter) |>
  dplyr::summarise(
    truth    = dplyr::first(truth),
    mean_est = mean(mean),
    bias     = mean(mean - truth),
    rmse     = sqrt(mean((mean - truth)^2)),
    avg_sd   = mean(sd),
    coverage = mean(q2.5 <= truth & truth <= q97.5),
    max_rhat = max(rhat),
    .groups = "drop") |>
  as.data.frame()
print(recovery)

saveRDS(list(truth = truth, cmax = cmax, cens_rate = cens_rate, replicates = res,
             recovery = recovery, detailed = detailed),
        "results/sim.rds")
