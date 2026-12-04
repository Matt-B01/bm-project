# Install (once) and load every package the project needs.
# The MCMC samplers are hand-written in R/functions.R (no JAGS needed).

pkgs <- c("coda", "bayesplot", "survival", "ggplot2", "dplyr",
          "tidyr", "bridgesampling", "loo", "knitr", "patchwork", "rmarkdown")

missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  install.packages(missing, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages(invisible(lapply(pkgs, library, character.only = TRUE)))
