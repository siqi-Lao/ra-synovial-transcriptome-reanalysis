#!/usr/bin/env Rscript
# Proper random-effects meta-analysis with metafor.
#   - REML tau^2 + Hartung-Knapp (knha) CI/P   <- primary
#   - DerSimonian-Laird + Hartung-Knapp        <- sensitivity
#   - DerSimonian-Laird + Wald (t) CI          <- what v2 actually did (kept for comparison)
#   - Inverse-variance fixed effect
# Input : CSV with columns analysis,study,yi,vi
# Output: CSV with one row per analysis x method
suppressPackageStartupMessages(library(metafor))

args <- commandArgs(trailingOnly = TRUE)
infile <- args[1]
outfile <- args[2]

d <- read.csv(infile, stringsAsFactors = FALSE)
stopifnot(all(c("analysis", "study", "yi", "vi") %in% names(d)))

res <- list()
for (a in unique(d$analysis)) {
  s <- d[d$analysis == a, ]
  s <- s[is.finite(s$yi) & is.finite(s$vi) & s$vi > 0, ]
  k <- nrow(s)
  if (k < 2) next

  fit_fixed <- rma(yi = yi, vi = vi, data = s, method = "FE")
  fit_reml  <- rma(yi = yi, vi = vi, data = s, method = "REML", test = "knha")
  fit_dl_hk <- rma(yi = yi, vi = vi, data = s, method = "DL",   test = "knha")
  fit_dl_t  <- rma(yi = yi, vi = vi, data = s, method = "DL",   test = "t")

  add <- function(fit, method) {
    ci <- predict(fit, transf = identity)  # not used; use fit$ci.lb/hi
    data.frame(
      analysis = a, method = method, k = k,
      estimate = as.numeric(fit$b[1]),
      se = as.numeric(fit$se),
      ci_lo = as.numeric(fit$ci.lb),
      ci_hi = as.numeric(fit$ci.ub),
      stat = as.numeric(fit$zval),
      p = as.numeric(fit$pval),
      tau2 = ifelse(is.na(fit$tau2), 0, as.numeric(fit$tau2)),
      I2 = as.numeric(fit$I2),
      H2 = as.numeric(fit$H2),
      Q = as.numeric(fit$QE),
      Q_df = as.numeric(fit$k - 1),
      Q_p = as.numeric(fit$QEp),
      stringsAsFactors = FALSE
    )
  }
  res[[length(res) + 1]] <- add(fit_fixed, "FE_IVW_z")
  res[[length(res) + 1]] <- add(fit_reml,  "REML_HK")
  res[[length(res) + 1]] <- add(fit_dl_hk, "DL_HK")
  res[[length(res) + 1]] <- add(fit_dl_t,  "DL_t")
}

out <- do.call(rbind, res)
write.csv(out, outfile, row.names = FALSE)
cat("wrote", outfile, "rows", nrow(out), "\n")
