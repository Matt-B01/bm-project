# Helper functions for the Bayesian survival analysis of the NCCTG lung cancer data.
# Sourced by the analysis scripts and by report.qmd.

# ---------------------------------------------------------------------------
# 1. Data preparation
# ---------------------------------------------------------------------------

#' Clean survival::lung for the analysis.
#' time in YEARS, d = 1 death / 0 censored, female dummy, age per decade
#' centred at 60, ECOG performance score as 0 / 1 / 2+ (2 and 3 merged).
prep_lung <- function() {
  df <- survival::lung
  df <- df[!is.na(df$ph.ecog), ]
  data.frame(
    time   = df$time / 365.25,
    d      = as.integer(df$status == 2),
    female = as.integer(df$sex == 2),
    age    = df$age,
    age10  = (df$age - 60) / 10,
    ecog   = factor(pmin(df$ph.ecog, 2), levels = 0:2, labels = c("0", "1", "2+")),
    wt.loss = df$wt.loss
  )
}

#' Design matrix: intercept = male, aged 60, ECOG 0.
make_X <- function(df, sex = TRUE) {
  X <- cbind(
    "(Intercept)" = 1,
    female = df$female,
    age10  = df$age10,
    ecog1  = as.integer(df$ecog == "1"),
    ecog2  = as.integer(df$ecog == "2+")
  )
  if (!sex) X <- X[, colnames(X) != "female", drop = FALSE]
  X
}

# ---------------------------------------------------------------------------
# 2. Priors, JAGS data and initial values
# ---------------------------------------------------------------------------

#' Prior settings. "base" is the main analysis; the other two are for the
#' sensitivity analysis.
prior_sets <- list(
  base   = list(beta.prec = 0.01, r.a = 1,    r.b = 1,    tau.a = 0.01, tau.b = 0.01), # beta sd 10
  vague  = list(beta.prec = 1e-4, r.a = 0.01, r.b = 0.01, tau.a = 0.001, tau.b = 0.001), # beta sd 100
  inform = list(beta.prec = 1,    r.a = 2,    r.b = 2,    tau.a = 1,    tau.b = 1)       # beta sd 1
)

model_files <- c(
  exponential = "models/exponential.jags",
  weibull     = "models/weibull.jags",
  lognormal   = "models/lognormal.jags"
)

# The .jags files are NOT run (JAGS is blocked on this machine by Windows Smart
# App Control); they document the equivalent BUGS specification of each model.

# ---------------------------------------------------------------------------
# 3. Hand-written MCMC samplers
# ---------------------------------------------------------------------------
#
# * Exponential and Weibull PH: block random-walk Metropolis on the
#   unconstrained vector phi = (beta, log r), using the censored-data likelihood
#   prod f(t_i)^d_i S(t_i)^(1-d_i) directly. The Gaussian proposal starts from
#   the inverse Hessian at the posterior mode (Laplace approximation) and is
#   re-tuned from the chain's own history during burn-in ONLY (Haario et al.
#   2001); after burn-in the kernel is fixed, so the kept chain is a standard
#   Metropolis-Hastings chain with the posterior as invariant distribution.
#
# * Log-normal AFT: Gibbs sampler with data augmentation. The log survival
#   times of censored patients are treated as missing data and imputed from a
#   normal truncated to (log c_i, Inf) by inverse-CDF; given the completed data
#   the model is a normal linear regression with semi-conjugate priors, so
#   beta | . is multivariate normal and tau | . is Gamma.

#' Log posterior on phi = (beta, log r); includes the Jacobian of r = exp(phi).
log_post_phi <- function(phi, model, X, time, d, prior) {
  p <- ncol(X)
  beta <- phi[1:p]
  lp <- sum(dnorm(beta, 0, 1 / sqrt(prior$beta.prec), log = TRUE))
  if (model == "weibull") {
    r <- exp(phi[p + 1])
    lp <- lp + dgamma(r, prior$r.a, prior$r.b, log = TRUE) + phi[p + 1]
    lp + sum(ll_obs("weibull", beta, X, time, d, r = r))
  } else {
    lp + sum(ll_obs("exponential", beta, X, time, d))
  }
}

#' One random-walk Metropolis chain.
rwm_chain <- function(model, X, time, d, prior, phi0, Sigma, n.burn, n.iter,
                      keep_ll = TRUE, adapt_every = 100) {
  k <- length(phi0); p <- ncol(X)
  lpost <- function(phi) log_post_phi(phi, model, X, time, d, prior)
  sc <- 2.38^2 / k                      # optimal scaling for Gaussian targets
  L <- chol(sc * Sigma)
  phi <- phi0; lp <- lpost(phi)
  burn <- matrix(NA_real_, n.burn, k)
  out  <- matrix(NA_real_, n.iter, k)
  ll   <- if (keep_ll) matrix(NA_real_, n.iter, nrow(X)) else NULL
  acc  <- 0
  for (it in seq_len(n.burn + n.iter)) {
    prop <- phi + drop(rnorm(k) %*% L)
    lp_prop <- lpost(prop)
    if (is.finite(lp_prop) && log(runif(1)) < lp_prop - lp) {
      phi <- prop; lp <- lp_prop
      if (it > n.burn) acc <- acc + 1
    }
    if (it <= n.burn) {
      burn[it, ] <- phi
      if (it >= 500 && it %% adapt_every == 0) {     # adapt during burn-in only
        S <- cov(burn[(it %/% 2):it, , drop = FALSE])
        if (all(diag(S) > 0)) L <- chol(sc * S + 1e-8 * diag(k))
      }
    } else {
      j <- it - n.burn
      out[j, ] <- phi
      if (keep_ll) ll[j, ] <- ll_obs(model, phi[1:p], X, time, d,
                                     r = if (model == "weibull") exp(phi[k]))
    }
  }
  list(draws = out, ll = ll, acc = acc / n.iter)
}

#' One Gibbs chain with data augmentation for the log-normal AFT model.
gibbs_lognormal_chain <- function(X, time, d, prior, beta0, tau0, n.burn, n.iter,
                                  keep_ll = TRUE) {
  n <- nrow(X); p <- ncol(X)
  ly <- log(time); cens <- d == 0; lc <- ly[cens]; Xc <- X[cens, , drop = FALSE]
  z <- ly; z[cens] <- lc + 0.1          # completed log times
  XtX <- crossprod(X); P0 <- diag(prior$beta.prec, p)
  beta <- beta0; tau <- tau0
  out <- matrix(NA_real_, n.iter, p + 1)
  ll  <- if (keep_ll) matrix(NA_real_, n.iter, n) else NULL
  for (it in seq_len(n.burn + n.iter)) {
    sigma <- 1 / sqrt(tau)
    # 1. impute censored log-times: N(mu, sigma^2) truncated to (log c, Inf), inverse CDF
    mu_c <- drop(Xc %*% beta)
    pu <- pmax(pnorm((lc - mu_c) / sigma, lower.tail = FALSE), 1e-300)
    z[cens] <- mu_c + sigma * qnorm(runif(length(lc)) * pu, lower.tail = FALSE)
    # 2. beta | z, tau ~ N(V tau X'z, V),  V = (tau X'X + P0)^-1
    V <- chol2inv(chol(tau * XtX + P0))
    m <- V %*% (tau * crossprod(X, z))
    beta <- drop(m + t(chol(V)) %*% rnorm(p))
    # 3. tau | z, beta ~ Gamma(a + n/2, b + SSR/2)
    res <- z - drop(X %*% beta)
    tau <- rgamma(1, prior$tau.a + n / 2, prior$tau.b + sum(res^2) / 2)
    if (it > n.burn) {
      j <- it - n.burn
      out[j, ] <- c(beta, tau)
      if (keep_ll) ll[j, ] <- ll_obs("lognormal", beta, X, time, d, sigma = 1 / sqrt(tau))
    }
  }
  list(draws = out, ll = ll, acc = 1)
}

#' Fit one model with n.chains chains from over-dispersed starting values.
#' Returns a compact list:
#'   samples : coda mcmc.list of the parameters + derived HR (PH) / TR (AFT)
#'   ll      : array [iteration, chain, observation] of log-likelihood terms
#'   acc     : acceptance rate per chain; laplace : Laplace log marginal likelihood
fit_mcmc <- function(model, time, d, X, prior = prior_sets$base,
                     n.chains = 3, n.burn = 2000, n.iter = 4000,
                     keep_ll = TRUE, quiet = FALSE, seed = 2026) {
  p <- ncol(X); xn <- colnames(X)
  spread <- c(0.5, 1, 2, 0.75, 1.5)
  laplace <- NA_real_
  if (model != "lognormal") {
    k <- p + (model == "weibull")
    nlp <- function(phi) -log_post_phi(phi, model, X, time, d, prior)
    opt <- optim(rep(0, k), nlp, method = "BFGS", hessian = TRUE,
                 control = list(maxit = 2000, reltol = 1e-12))
    Sigma <- solve(opt$hessian)
    laplace <- -opt$value + k / 2 * log(2 * pi) +
      0.5 * as.numeric(determinant(Sigma, logarithm = TRUE)$modulus)
  }
  chains <- lapply(seq_len(n.chains), function(ch) {
    set.seed(seed + ch)
    beta0 <- rnorm(p, 0, 1)              # over-dispersed starting values
    if (!quiet) cat(sprintf("  %s: chain %d\n", model, ch))
    if (model == "lognormal") {
      gibbs_lognormal_chain(X, time, d, prior, beta0, spread[ch], n.burn, n.iter, keep_ll)
    } else {
      phi0 <- c(beta0, if (model == "weibull") log(spread[ch]))
      rwm_chain(model, X, time, d, prior, phi0, Sigma, n.burn, n.iter, keep_ll)
    }
  })

  to_mcmc <- function(dr) {
    B <- dr[, 1:p, drop = FALSE]
    colnames(B) <- paste0("beta_", xn)
    out <- switch(model,
      exponential = cbind(B, setNames(as.data.frame(exp(B)), paste0("HR_", xn))),
      weibull     = cbind(B, r = exp(dr[, p + 1]),
                          setNames(as.data.frame(exp(B)), paste0("HR_", xn))),
      lognormal   = cbind(B, tau = dr[, p + 1], sigma = 1 / sqrt(dr[, p + 1]),
                          setNames(as.data.frame(exp(B)), paste0("TR_", xn))))
    coda::mcmc(as.matrix(out))
  }
  samples <- coda::as.mcmc.list(lapply(chains, function(c) to_mcmc(c$draws)))

  ll <- NULL
  if (keep_ll) {
    ll <- array(NA_real_, dim = c(n.iter, n.chains, nrow(X)))
    for (k in seq_len(n.chains)) ll[, k, ] <- chains[[k]]$ll
  }
  list(model = model, samples = samples, ll = ll, X = X, time = time, d = d,
       prior = prior, acc = sapply(chains, `[[`, "acc"), laplace = laplace)
}

draws_matrix <- function(fit) as.matrix(fit$samples)

beta_draws <- function(fit) {
  m <- draws_matrix(fit)
  m[, grep("^beta_", colnames(m)), drop = FALSE]
}

# ---------------------------------------------------------------------------
# 4. Log-likelihoods in R (used for DIC plug-in, bridge sampling, residuals)
# ---------------------------------------------------------------------------

ll_obs <- function(model, beta, X, time, d, r = NULL, sigma = NULL) {
  eta <- drop(X %*% beta)
  switch(model,
    exponential = d * eta - exp(eta) * time,
    weibull     = d * (log(r) + eta + (r - 1) * log(time)) - exp(eta) * time^r,
    lognormal   = {
      z <- (log(time) - eta) / sigma
      d * (dnorm(z, log = TRUE) - log(sigma) - log(time)) +
        (1 - d) * pnorm(z, lower.tail = FALSE, log.p = TRUE)
    })
}

#' Cumulative hazard H(t) = -log S(t), used for Cox-Snell residuals.
cum_hazard <- function(model, beta, X, time, r = NULL, sigma = NULL) {
  eta <- drop(X %*% beta)
  switch(model,
    exponential = exp(eta) * time,
    weibull     = exp(eta) * time^r,
    lognormal   = -pnorm((log(time) - eta) / sigma, lower.tail = FALSE, log.p = TRUE))
}

#' Pull the extra parameter (r or sigma) out of one row of draws.
extra_par <- function(model, row) {
  list(r = if (model == "weibull") row[["r"]] else NULL,
       sigma = if (model == "lognormal") 1 / sqrt(row[["tau"]]) else NULL)
}

# ---------------------------------------------------------------------------
# 5. Model comparison: DIC (by hand), WAIC/LOO, CPO/LPML, bridge sampling
# ---------------------------------------------------------------------------

ll_matrix <- function(fit) {
  a <- fit$ll
  matrix(a, nrow = dim(a)[1] * dim(a)[2], ncol = dim(a)[3])
}

#' DIC computed from the full censored-data likelihood.
#' JAGS' own DIC would ignore the survivor-function term of censored patients.
dic_manual <- function(fit) {
  llm <- ll_matrix(fit)
  D <- -2 * rowSums(llm)
  m <- draws_matrix(fit)
  pm <- colMeans(m)
  b  <- pm[grep("^beta_", names(pm))]
  ex <- list(r = if (fit$model == "weibull") pm[["r"]] else NULL,
             sigma = if (fit$model == "lognormal") 1 / sqrt(pm[["tau"]]) else NULL)
  Dhat <- -2 * sum(ll_obs(fit$model, b, fit$X, fit$time, fit$d, ex$r, ex$sigma))
  Dbar <- mean(D)
  pD <- Dbar - Dhat
  pV <- var(D) / 2
  c(Dbar = Dbar, Dhat = Dhat, pD = pD, DIC = Dbar + pD, pV = pV, DIC_V = Dbar + pV)
}

#' Conditional predictive ordinates (Ntzoufras ch. 10): CPO_i = 1 / E[1/f(y_i|theta)]
cpo <- function(fit) {
  llm <- ll_matrix(fit)
  # log CPO_i = -log mean(exp(-ll_i)), computed stably
  apply(llm, 2, function(l) { a <- -l; m <- max(a); -(m + log(mean(exp(a - m)))) })
}

loo_waic <- function(fit) {
  r_eff <- loo::relative_eff(exp(fit$ll))
  list(loo = loo::loo(fit$ll, r_eff = r_eff), waic = loo::waic(ll_matrix(fit)))
}

#' Unnormalised log posterior for bridge sampling (all priors fully normalised).
log_post_factory <- function(model, X, time, d, prior) {
  p <- ncol(X)
  function(pars, data) {
    beta <- pars[paste0("beta[", 1:p, "]")]
    lp <- sum(dnorm(beta, 0, 1 / sqrt(prior$beta.prec), log = TRUE))
    if (model == "weibull") {
      r <- pars[["r"]]
      lp <- lp + dgamma(r, prior$r.a, prior$r.b, log = TRUE)
      lp + sum(ll_obs(model, beta, X, time, d, r = r))
    } else if (model == "lognormal") {
      tau <- pars[["tau"]]
      lp <- lp + dgamma(tau, prior$tau.a, prior$tau.b, log = TRUE)
      lp + sum(ll_obs(model, beta, X, time, d, sigma = 1 / sqrt(tau)))
    } else {
      lp + sum(ll_obs(model, beta, X, time, d))
    }
  }
}

#' Log marginal likelihood via bridge sampling on the JAGS draws.
marg_lik <- function(fit, seed = 1) {
  p <- ncol(fit$X)
  keep <- c(grep("^beta_", colnames(fit$samples[[1]]), value = TRUE),
            intersect(c("r", "tau"), colnames(fit$samples[[1]])))
  smp <- coda::as.mcmc.list(lapply(fit$samples, function(ch) {
    out <- ch[, keep, drop = FALSE]
    colnames(out) <- c(paste0("beta[", 1:p, "]"), setdiff(keep, grep("^beta_", keep, value = TRUE)))
    coda::mcmc(out)
  }))
  cn <- colnames(smp[[1]])
  lb <- setNames(rep(-Inf, length(cn)), cn)
  ub <- setNames(rep(Inf, length(cn)), cn)
  lb[cn %in% c("r", "tau")] <- 0
  set.seed(seed)
  bridgesampling::bridge_sampler(
    samples = smp,
    log_posterior = log_post_factory(fit$model, fit$X, fit$time, fit$d, fit$prior),
    data = NULL, lb = lb, ub = ub, silent = TRUE)
}

# ---------------------------------------------------------------------------
# 6. Posterior summaries
# ---------------------------------------------------------------------------

post_summary <- function(samples, pars = NULL) {
  m <- as.matrix(samples)
  if (!is.null(pars)) m <- m[, pars, drop = FALSE]
  hpd <- coda::HPDinterval(coda::as.mcmc(m), prob = 0.95)
  data.frame(
    parameter = colnames(m),
    mean = colMeans(m), sd = apply(m, 2, sd),
    q2.5 = apply(m, 2, quantile, 0.025), median = apply(m, 2, median),
    q97.5 = apply(m, 2, quantile, 0.975),
    hpd.low = hpd[, 1], hpd.high = hpd[, 2],
    row.names = NULL
  )
}

#' Median survival time (years) for a covariate profile x0, per posterior draw.
median_surv <- function(fit, x0) {
  m <- draws_matrix(fit)
  eta <- drop(beta_draws(fit) %*% x0)
  switch(fit$model,
    exponential = log(2) / exp(eta),
    weibull     = (log(2) / exp(eta))^(1 / m[, "r"]),
    lognormal   = exp(eta))
}

# ---------------------------------------------------------------------------
# 7. Simulation from the models (recovery study + posterior predictive checks)
# ---------------------------------------------------------------------------

#' Draw survival times given linear predictor and extra parameter.
r_surv <- function(model, eta, r = NULL, sigma = NULL) {
  n <- length(eta)
  switch(model,
    exponential = rexp(n, exp(eta)),
    weibull     = rweibull(n, shape = r, scale = exp(-eta / r)),
    lognormal   = rlnorm(n, eta, sigma))
}

#' Simulate a censored Weibull PH data set for the recovery study.
simulate_weibull_ph <- function(X, beta, r, cmax) {
  T <- r_surv("weibull", drop(X %*% beta), r = r)
  C <- runif(nrow(X), 0, cmax)
  data.frame(time = pmin(T, C), d = as.integer(T <= C))
}

#' Pick the upper bound of Uniform(0, cmax) censoring giving a target censoring rate.
tune_cmax <- function(X, beta, r, target = 0.28, nsim = 200000, seed = 99) {
  set.seed(seed)
  idx <- sample(nrow(X), nsim, replace = TRUE)
  T <- r_surv("weibull", drop(X[idx, ] %*% beta), r = r)
  f <- function(cmax) mean(runif(nsim, 0, cmax) < T) - target
  uniroot(f, c(0.1, 100))$root
}

#' Sample censoring times from the reverse Kaplan-Meier estimate of G.
r_censor <- function(n, time, d) {
  km <- survival::survfit(survival::Surv(time, 1 - d) ~ 1)
  Ft <- 1 - km$surv
  u <- runif(n)
  idx <- findInterval(u, Ft, left.open = TRUE) + 1
  out <- km$time[pmin(idx, length(km$time))]
  out[idx > length(km$time)] <- max(time)   # administrative end of follow-up
  out
}

#' Statistics of a (possibly censored) data set used in the posterior predictive checks.
km_stats <- function(time, d) {
  km <- survival::survfit(survival::Surv(time, d) ~ 1)
  s1 <- summary(km, times = 1, extend = TRUE)$surv
  med <- unname(summary(km)$table["median"])
  c(median = med, surv1y = s1, deaths6m = sum(d == 1 & time <= 0.5))
}

km_curve <- function(time, d, grid) {
  km <- survival::survfit(survival::Surv(time, d) ~ 1)
  summary(km, times = grid, extend = TRUE)$surv
}

#' Posterior predictive check: replicate data sets under the fitted model,
#' censor them with times drawn from the observed censoring distribution.
ppc_survival <- function(fit, nrep = 1000, grid = seq(0, 2.5, by = 0.05), seed = 7) {
  set.seed(seed)
  m <- draws_matrix(fit)
  B <- beta_draws(fit)
  rows <- sample(nrow(m), nrep)
  n <- nrow(fit$X)
  stats <- matrix(NA_real_, nrep, 3, dimnames = list(NULL, c("median", "surv1y", "deaths6m")))
  curves <- matrix(NA_real_, nrep, length(grid))
  for (k in seq_len(nrep)) {
    i <- rows[k]
    ex <- extra_par(fit$model, m[i, ])
    T <- r_surv(fit$model, drop(fit$X %*% B[i, ]), ex$r, ex$sigma)
    C <- r_censor(n, fit$time, fit$d)
    tt <- pmin(T, C); dd <- as.integer(T <= C)
    stats[k, ] <- km_stats(tt, dd)
    curves[k, ] <- km_curve(tt, dd, grid)
  }
  obs <- km_stats(fit$time, fit$d)
  pval <- sapply(colnames(stats), function(s) mean(stats[, s] >= obs[[s]], na.rm = TRUE))
  list(stats = stats, obs = obs, pval = pval, curves = curves, grid = grid,
       obs_curve = km_curve(fit$time, fit$d, grid))
}

#' Posterior-mean Cox-Snell residuals.
cox_snell <- function(fit, ndraw = 2000, seed = 3) {
  set.seed(seed)
  m <- draws_matrix(fit); B <- beta_draws(fit)
  rows <- sample(nrow(m), min(ndraw, nrow(m)))
  H <- sapply(rows, function(i) {
    ex <- extra_par(fit$model, m[i, ])
    cum_hazard(fit$model, B[i, ], fit$X, fit$time, ex$r, ex$sigma)
  })
  rowMeans(H)
}

# ---------------------------------------------------------------------------
# 8. Frequentist counterparts
# ---------------------------------------------------------------------------

#' Weibull/exponential survreg fits re-expressed on the PH (log-hazard) scale.
#' beta_PH = -beta_AFT / scale, intercept and shape r = 1 / scale; delta-method SEs.
survreg_ph <- function(fit) {
  co <- coef(fit); V <- vcov(fit)
  p <- length(co)
  if (fit$dist == "exponential") {
    est <- -co; se <- sqrt(diag(V))
    return(data.frame(term = names(co), est = est, se = se,
                      low = est - 1.96 * se, high = est + 1.96 * se, row.names = NULL))
  }
  ls <- log(fit$scale)
  g  <- function(th) { s <- exp(th[p + 1]); c(-th[1:p] / s, 1 / s) }
  th <- c(co, ls)
  J  <- numDeriv_jac(g, th)
  est <- g(th); se <- sqrt(diag(J %*% V %*% t(J)))
  data.frame(term = c(names(co), "r"), est = est, se = se,
             low = est - 1.96 * se, high = est + 1.96 * se, row.names = NULL)
}

numDeriv_jac <- function(f, x, h = 1e-6) {
  f0 <- f(x)
  sapply(seq_along(x), function(j) { xj <- x; xj[j] <- xj[j] + h; (f(xj) - f0) / h })
}

# ---------------------------------------------------------------------------
# 9. Missing covariate: weight loss imputed inside the sampler
# ---------------------------------------------------------------------------
#
# Weibull PH model with the extra covariate wt10 = weight loss / 10 lb, which is
# missing for some patients. The missing values are treated as unknown
# quantities with the imputation model (missing at random given z_i)
#     wt10_i | z_i ~ N(z_i' gamma, 1 / tau_w),   z_i = (1, female, age10, ecog1, ecog2)
# One iteration of the Metropolis-within-Gibbs sampler:
#   1. phi = (beta, log r) | completed data   block random-walk Metropolis
#   2. wt10_i, i missing   | rest             Metropolis-Hastings with an independence
#        proposal drawn from the imputation model N(z_i' gamma, 1/tau_w); the
#        imputation density cancels, so the acceptance ratio is the ratio of the
#        patient's survival-likelihood contributions
#   3. gamma | wt10, tau_w                    normal (conjugate)
#   4. tau_w | wt10, gamma                    Gamma  (conjugate)

ll_weibull_i <- function(eta, r, time, d) d * (log(r) + eta + (r - 1) * log(time)) - exp(eta) * time^r

impute_chain <- function(X, Z, mis, time, d, prior, phi0, Sigma, n.burn, n.iter,
                         gamma.prec = 0.01, tw.a = 0.01, tw.b = 0.01, adapt_every = 100) {
  n <- nrow(X); p <- ncol(X); k <- p + 1; q <- ncol(Z); jw <- p   # wt10 = last column of X
  nm <- length(mis)
  lpost <- function(phi) log_post_phi(phi, "weibull", X, time, d, prior)
  sc <- 2.38^2 / k
  L <- chol(sc * Sigma)
  w <- X[, jw]
  ZtZ <- crossprod(Z); G0 <- diag(gamma.prec, q)
  gamma <- rep(0, q); tau_w <- 1
  phi <- phi0; lp <- lpost(phi)
  burn <- matrix(NA_real_, n.burn, k)
  out  <- matrix(NA_real_, n.iter, k + q + 1 + nm)
  acc  <- c(phi = 0, w = 0)
  for (it in seq_len(n.burn + n.iter)) {
    # 1. survival parameters given the completed covariates
    prop <- phi + drop(rnorm(k) %*% L)
    lp_prop <- lpost(prop)
    if (is.finite(lp_prop) && log(runif(1)) < lp_prop - lp) {
      phi <- prop; lp <- lp_prop
      if (it > n.burn) acc["phi"] <- acc["phi"] + 1
    }
    beta <- phi[1:p]; r <- exp(phi[k])
    # 2. missing weight loss: independence proposal from the imputation model
    mu_w   <- drop(Z[mis, , drop = FALSE] %*% gamma)
    w_prop <- rnorm(nm, mu_w, 1 / sqrt(tau_w))
    eta0   <- drop(X[mis, -jw, drop = FALSE] %*% beta[-jw])
    l_cur  <- ll_weibull_i(eta0 + beta[jw] * w[mis], r, time[mis], d[mis])
    l_prop <- ll_weibull_i(eta0 + beta[jw] * w_prop, r, time[mis], d[mis])
    a <- log(runif(nm)) < l_prop - l_cur
    w[mis[a]] <- w_prop[a]
    if (it > n.burn) acc["w"] <- acc["w"] + mean(a)
    X[, jw] <- w
    lp <- lpost(phi)                    # the completed data changed
    # 3. gamma | w, tau_w ~ N(V tau_w Z'w, V),  V = (tau_w Z'Z + G0)^-1
    V <- chol2inv(chol(tau_w * ZtZ + G0))
    gamma <- drop(V %*% (tau_w * crossprod(Z, w)) + t(chol(V)) %*% rnorm(q))
    # 4. tau_w | w, gamma ~ Gamma(a + n/2, b + SSR/2)
    res <- w - drop(Z %*% gamma)
    tau_w <- rgamma(1, tw.a + n / 2, tw.b + sum(res^2) / 2)

    if (it <= n.burn) {
      burn[it, ] <- phi
      if (it >= 500 && it %% adapt_every == 0) {
        S <- cov(burn[(it %/% 2):it, , drop = FALSE])
        if (all(diag(S) > 0)) L <- chol(sc * S + 1e-8 * diag(k))
      }
    } else {
      out[it - n.burn, ] <- c(beta, r, gamma, 1 / sqrt(tau_w), w[mis])
    }
  }
  list(draws = out, acc = acc / c(n.iter, n.iter))
}

#' Weibull PH model with weight loss, missing values imputed inside the sampler.
fit_impute <- function(df, prior = prior_sets$base, n.chains = 3, n.burn = 2000,
                       n.iter = 8000, seed = 2026, quiet = FALSE) {
  Z <- make_X(df)
  X <- cbind(Z, wt10 = df$wt.loss / 10)
  mis <- which(is.na(X[, "wt10"]))
  wbar <- mean(X[, "wt10"], na.rm = TRUE)
  p <- ncol(X); k <- p + 1
  # proposal covariance for phi: inverse Hessian at the mode with mean-imputed data
  Xm <- X; Xm[mis, "wt10"] <- wbar
  opt <- optim(rep(0, k), function(phi) -log_post_phi(phi, "weibull", Xm, df$time, df$d, prior),
               method = "BFGS", hessian = TRUE, control = list(maxit = 2000, reltol = 1e-12))
  Sigma <- solve(opt$hessian)
  chains <- lapply(seq_len(n.chains), function(ch) {
    set.seed(seed + ch)
    if (!quiet) cat(sprintf("  imputation model: chain %d\n", ch))
    X0 <- X
    X0[mis, "wt10"] <- rnorm(length(mis), wbar, 2)      # dispersed starting imputations
    phi0 <- c(rnorm(p, 0, 1), log(c(0.5, 1, 2, 0.75, 1.5)[ch]))
    impute_chain(X0, Z, mis, df$time, df$d, prior, phi0, Sigma, n.burn, n.iter)
  })
  nm <- c(paste0("beta_", colnames(X)), "r", paste0("gamma_", colnames(Z)), "sigma_w",
          paste0("wt10_mis[", mis, "]"))
  samples <- coda::as.mcmc.list(lapply(chains, function(c) {
    m <- c$draws; colnames(m) <- nm
    hr <- exp(m[, grep("^beta_", nm), drop = FALSE])
    colnames(hr) <- sub("^beta_", "HR_", colnames(hr))
    coda::mcmc(cbind(m, hr))
  }))
  list(model = "weibull_impute", samples = samples, mis = mis, X = X,
       acc = t(sapply(chains, `[[`, "acc")))
}
