# =============================================================================
# 17_build_edsm_full_record_weights.R  (copy of scripts/wy2018_2021/05_build_wy1821_weights.R)
# -----------------------------------------------------------------------------
# After the EDSM full-record (WY2017-2025) fits finish: convergence check, slim k-fold
# sidecars, criteria bundle, stacking weights and the loo_compare-format comparison CSV,
# all in fits_edsm_full_record/ (same file names as the WY2018-2021 set apart from the
# convergence file's suffix). Refuses to overwrite anything.
#
# loo 2.10: loo_compare() puts the model names in a `model` column and numbers the row
# names 1, 2, 3 -- the count-fix script 07 used rownames(), which would now mislabel fits.
#
#   Rscript scripts/edsm_full_record/17_build_edsm_full_record_weights.R            # fits 0-21 (main set)
# =============================================================================

suppressPackageStartupMessages({library(brms); library(loo); library(posterior)})

FIT_DIR <- "fits_edsm_full_record"
SC_DIR  <- file.path(FIT_DIR, "kfold_sidecars")
dir.create(SC_DIR, showWarnings = FALSE)
NUMS  <- 0:21
NAMES <- paste0("fit_edsm_", NUMS)
N_TOW <- 7985L

say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n"); flush.console() }
no_clobber <- function(p) if (file.exists(p)) { say("EXISTS, not overwriting: %s", p); TRUE } else FALSE

## --- 1. sidecars + convergence, one fit in memory at a time ------------------
diag_rows <- list()
for (n in NUMS) {
  f  <- file.path(FIT_DIR, sprintf("fit_edsm_%d.rds", n))
  sc <- file.path(SC_DIR, sprintf("kfold_edsm_%d.rds", n))
  if (!file.exists(f)) stop("missing ", f)
  fit <- readRDS(f)
  kf  <- fit$criteria[["kfold5_StationCode"]]
  if (is.null(kf)) stop("no kfold5_StationCode in ", f)
  stopifnot(nobs(fit) == N_TOW, nrow(kf$pointwise) == N_TOW)
  if (!file.exists(sc))
    saveRDS(list(kfold = kf, formula = paste(deparse(formula(fit)$formula), collapse = " "),
                 nobs = nobs(fit), fit_num = n), sc, compress = "xz")
  sm <- summarise_draws(as_draws_df(fit), "rhat", "ess_bulk", "ess_tail")
  sm <- sm[!grepl("^(lp__|lprior|z_|zs_|r_StationCode|s_)", sm$variable), ]
  sp <- rstan::get_sampler_params(fit$fit, inc_warmup = FALSE)
  diag_rows[[length(diag_rows) + 1L]] <- data.frame(
    model = sprintf("fit_edsm_%d", n),
    max_rhat = round(max(sm$rhat, na.rm = TRUE), 4),
    min_ess_bulk = round(min(sm$ess_bulk, na.rm = TRUE)),
    min_ess_tail = round(min(sm$ess_tail, na.rm = TRUE)),
    divergences = sum(sapply(sp, function(x) sum(x[, "divergent__"]))),
    treedepth_hits = sum(sapply(sp, function(x) sum(x[, "treedepth__"] >= 12))),
    elpd_kfold = kf$estimates["elpd_kfold", "Estimate"],
    se = kf$estimates["elpd_kfold", "SE"])
  say("fit %d: Rhat %.3f, min bulk ESS %d, %d divergences", n, diag_rows[[length(diag_rows)]]$max_rhat,
      diag_rows[[length(diag_rows)]]$min_ess_bulk, diag_rows[[length(diag_rows)]]$divergences)
  rm(fit); gc(verbose = FALSE)
}
diag <- do.call(rbind, diag_rows)
dp <- file.path(FIT_DIR, "fit_edsm0-21_convergence_full_record.csv")
if (!no_clobber(dp)) write.csv(diag, dp, row.names = FALSE)

## --- 2. criteria bundle ------------------------------------------------------
crit <- setNames(lapply(NUMS, function(i) readRDS(file.path(SC_DIR, sprintf("kfold_edsm_%d.rds", i)))$kfold), NAMES)
bp <- file.path(FIT_DIR, "kfold5_station_criteria_bundle.rds")
if (!no_clobber(bp)) saveRDS(crit, bp, compress = "xz")

## --- 3. stacking + pseudo-BMA weights ----------------------------------------
lpd <- do.call(cbind, lapply(crit, function(k) k$pointwise[, "elpd_kfold"]))
colnames(lpd) <- NAMES
wt <- data.frame(
  model      = NAMES,
  elpd_kfold = vapply(crit, function(k) k$estimates["elpd_kfold", "Estimate"], numeric(1)),
  se         = vapply(crit, function(k) k$estimates["elpd_kfold", "SE"], numeric(1)),
  p_kfold    = vapply(crit, function(k) if ("p_kfold" %in% rownames(k$estimates))
                 k$estimates["p_kfold", "Estimate"] else NA_real_, numeric(1)),
  stacking   = as.numeric(loo::stacking_weights(lpd)),
  pbma_bb    = as.numeric(loo::pseudobma_weights(lpd)))
wt <- wt[order(-wt$stacking), ]
wp <- file.path(FIT_DIR, "fit_edsm0-21_kfold5_station_weights.csv")
if (!no_clobber(wp)) write.csv(wt, wp, row.names = FALSE)

## --- 4. loo_compare-format comparison CSV (first column = fit name) ----------
cmp <- as.data.frame(loo::loo_compare(crit))
fit_col <- if ("model" %in% names(cmp)) cmp$model else rownames(cmp)
cmp$model <- NULL
cdf <- data.frame(fit = fit_col, cmp, row.names = NULL, check.names = FALSE)
stopifnot(all(cdf$fit %in% NAMES), !anyDuplicated(cdf$fit))
cp <- file.path(FIT_DIR, "fit_edsm_topmods_catch_kfold5_station_comparisons.csv")
if (!no_clobber(cp)) write.csv(cdf, cp, row.names = FALSE)

cat("\n--- convergence (worst first) ---\n")
print(head(diag[order(-diag$max_rhat), ], 6), row.names = FALSE)
cat("\n--- EDSM full-record (WY2017-2025) stacking weights (fits 0-21) ---\n")
print(wt[wt$stacking > 1e-3, c("model", "elpd_kfold", "se", "stacking", "pbma_bb")], row.names = FALSE)
cat("\n--- top of loo_compare ---\n"); print(head(cdf, 6), row.names = FALSE)
say("DONE")
