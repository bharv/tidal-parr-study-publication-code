# =============================================================================
# edsm_build_comparison_caches.R  (2026-12-06)
# -----------------------------------------------------------------------------
# EDSM (Kodiak trawl) appendix: WY2018-2021 (the TPS years) vs the full record (WY2017-2025).
# One pass over each record's fits 0-21 (main set) builds two small caches, in the SKT
# comparison-cache format (skt_analysis/skt_full_record_appendix.Rmd chunk cache-fns and
# skt_analysis/skt_build_ce_highflow_cache.R), so the comparison figures and the write-up
# need no fit:
#   <tag>_figure_cache.rds    weights (k-fold stacking, from the record's weights CSV),
#                             every fit's b_* draws, ensemble CE with the other covariates at
#                             their record means (0 on the z-scale)
#   <tag>_ce_highflow_cache.rds  the same CE, but the non-outflow main effects (Secchi,
#                             dissolved oxygen, water-body type) at that record's OWN
#                             90th-percentile 30-day outflow
#   <tag>_stacked_coefficients_main.csv  stack-weighted coefficient mixture (SKT method)
#
# Ensemble CE as in the SKT appendix: every model with weight > 0 predicts on the same grid,
# draws summed as weight x prediction (a model without the covariate adds a flat line);
# population level (re_formula = NA) x exp(sd_station^2 / 2) (station-marginal mean); catch per
# 10,000 m3; water-year day at its record mean; water-body type at its reference level
# (Distributary); interaction panels at the 10/50/90th percentiles of the record's outflow;
# 5/95% bands.
#
# EDSM_CE_MODE=shared (2026-12-08, user: "match main text"): writes ONLY
#   <tag>_ce_shared2000_cache.rds  CE with the main-text WY2018-2021 conditioning, shared by both
#                             records: non-outflow main effects at 2,000 cms, distance x outflow
#                             panels at 200 / 350 / 2,000 cms (WY_HIGH_CMS / WY_LEVELS_CMS in
#                             scripts/wy2018_2021/wy1821_notebook.R); only fits with weight > 0 read
#   EDSM_CE_MODE=shared caffeinate -ims Rscript edsm_full_record_appendix/edsm_build_comparison_caches.R
#
# Needs the fit .rds files: working project only (the submission repo carries the caches).
# Refuses to overwrite an existing cache.
#   caffeinate -ims Rscript edsm_full_record_appendix/edsm_build_comparison_caches.R [wy1821|full]
# =============================================================================

suppressMessages({ library(dplyr); library(tibble); library(purrr); library(readr)
                   library(brms); library(posterior) })

APP <- "edsm_full_record_appendix"
OUT <- file.path(APP, "cache")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
CFS_TO_CMS <- 0.0283168
VOLUME_REF <- 10000
HIGH_PROB  <- 0.9
MODE       <- Sys.getenv("EDSM_CE_MODE", "q90")
SHARED_HIGH_CMS   <- 2000                 # = WY_HIGH_CMS   (main-text WY2018-2021 CE figure)
SHARED_LEVELS_CMS <- c(200, 350, 2000)    # = WY_LEVELS_CMS
INT_EFFECTS <- c("distance_along_channel_z:out30_z", "distance_m_z:out30_z")
CE_EFFECTS   <- c("out30_z", "secchi_z", "dox_z", "distance_along_channel_z:out30_z",
                  "distance_m_z:out30_z", "habitat2020")
COND_EFFECTS <- c("secchi_z", "dox_z", "habitat2020")       # conditioned at the 90th-pct outflow

RUNS <- list(
  wy1821 = list(fit_dir = "fits_edsm_wy2018_2021", tag = "edsm_wy1821", n = 3637L,
                data = "fits_edsm_wy2018_2021/data/tow_12_6_edsm_wq_nona_v7.4_wy2018_2021.csv"),
  full   = list(fit_dir = "fits_edsm_full_record", tag = "edsm_full", n = 7985L,
                data = "fits_edsm_full_record/data/tow_12_6_edsm_wq_nona_full_record.csv"))
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) RUNS <- RUNS[args]

read_rds_icloud <- function(p) {
  for (i in 1:6) {
    r <- try(readRDS(p), silent = TRUE)
    if (!inherits(r, "try-error")) return(r)
    system2("brctl", c("download", shQuote(p))); Sys.sleep(15)
  }
  stop("cannot read ", p)
}

z_back <- list(
  out30_z                  = list(col = "OUT_Moving_Mean_30d", f = function(x) x * CFS_TO_CMS),
  distance_along_channel_z = list(col = "DistanceAlongChannel", f = identity),
  distance_m_z             = list(col = "Distance_m", f = identity),
  secchi_z                 = list(col = "Secchi", f = identity),
  dox_z                    = list(col = "Dissolved_Oxygen", f = identity))
z_to_orig <- function(var, z, data) { b <- z_back[[var]]; x <- data[[b$col]]; b$f(z * sd(x) + mean(x)) }

base_row <- function(data) {
  tibble(out30_z = 0, distance_along_channel_z = 0, distance_m_z = 0, secchi_z = 0, dox_z = 0,
         water_year_day = mean(data$water_year_day), Volume = VOLUME_REF,
         habitat2020 = factor(levels(data$habitat2020)[1], levels = levels(data$habitat2020)))
}
build_effect_grid <- function(effect, data, resolution = 100, levels_z = NULL) {
  b <- base_row(data)
  if (effect == "habitat2020") {
    g <- b[rep(1, nlevels(data$habitat2020)), ]
    g$habitat2020 <- factor(levels(data$habitat2020), levels = levels(data$habitat2020))
    g$x_orig <- NA_real_; g$level <- NA_real_
    return(g)
  }
  parts <- strsplit(effect, ":", fixed = TRUE)[[1]]; xv <- parts[1]
  xs <- seq(min(data[[xv]]), max(data[[xv]]), length.out = resolution)
  if (length(parts) == 1L) {
    g <- b[rep(1, resolution), ]; g[[xv]] <- xs; g$level <- NA_real_
  } else {
    lv <- parts[2]; q <- if (is.null(levels_z)) quantile(data[[lv]], c(0.1, 0.5, 0.9)) else levels_z
    g <- b[rep(1, resolution * 3), ]
    g[[xv]] <- rep(xs, 3); g[[lv]] <- rep(q, each = resolution); g$level <- rep(q, each = resolution)
  }
  g$x_orig <- z_to_orig(xv, g[[xv]], data)
  g
}
epred_marginal <- function(fit, newdata) {
  ep <- posterior_epred(fit, newdata = newdata, re_formula = NA)
  sd_draws <- as.numeric(as_draws_matrix(fit, variable = "sd_StationCode__Intercept"))
  sweep(ep, 1, exp(sd_draws^2 / 2), `*`)
}
normalize_b <- function(p) {
  raw <- sub("^b_", "", p); is_int <- grepl(":", raw, fixed = TRUE)
  raw[is_int] <- vapply(strsplit(raw[is_int], ":", fixed = TRUE), function(x) paste(sort(x), collapse = ":"), "")
  paste0("b_", raw)
}
stacked_coef_table <- function(draws, weights, n_mix = 8000, seed = 1) {   # = SKT fig-forest-fn
  set.seed(seed)
  params <- unique(unlist(lapply(draws, names)))
  map_dfr(params, function(p) {
    has <- names(draws)[vapply(draws, function(d) p %in% names(d), TRUE)]
    w <- weights[has]; w_in <- sum(w)
    if (w_in <= 0) return(NULL)
    take <- round(n_mix * w / w_in)
    mix  <- unlist(map2(has, take, ~ sample(draws[[.x]][[p]], .y, replace = TRUE)))
    unc_median <- if (w_in <= 0.5) 0 else median(c(mix, rep(0, round(n_mix * (1 - w_in) / w_in))))
    tibble(param = p, weight_with_term = w_in, n_models = length(has),
           median = median(mix), q2.5 = quantile(mix, 0.025), q5 = quantile(mix, 0.05),
           q95 = quantile(mix, 0.95), q97.5 = quantile(mix, 0.975), p_gt0 = mean(mix > 0),
           uncond_median = unc_median, uncond_mean = w_in * mean(mix))
  })
}
summarise_ce <- function(acc, grids, probs = c(0.05, 0.95)) lapply(setNames(names(acc), names(acc)), function(eff) {
  m <- acc[[eff]]; g <- grids[[eff]]
  g$estimate <- apply(m, 2, median)
  g$lower <- apply(m, 2, quantile, probs[1]); g$upper <- apply(m, 2, quantile, probs[2])
  g$effect <- eff; g
})

cms_to_z <- function(cms, data) { x <- data$OUT_Moving_Mean_30d; (cms / CFS_TO_CMS - mean(x)) / sd(x) }

for (k in names(RUNS)) {
  r <- RUNS[[k]]
  if (MODE == "shared") {
    f_sh <- file.path(OUT, paste0(r$tag, "_ce_shared2000_cache.rds"))
    if (file.exists(f_sh)) { message(k, ": ", basename(f_sh), " exists -- skipped (no overwrite)"); next }
    dat <- read.csv(r$data, stringsAsFactors = FALSE)
    dat$habitat2020 <- factor(dat$habitat2020)
    stopifnot(nrow(dat) == r$n, max(abs(cms_to_z(dat$OUT_Moving_Mean_30d * CFS_TO_CMS, dat) - dat$out30_z)) < 1e-8)
    wt <- read.csv(file.path(r$fit_dir, "fit_edsm0-21_kfold5_station_weights.csv"))
    w  <- setNames(wt$stacking, wt$model)
    stopifnot(length(w) == 22, abs(sum(w) - 1) < 1e-6)
    z_high <- cms_to_z(SHARED_HIGH_CMS, dat); z_lev <- cms_to_z(SHARED_LEVELS_CMS, dat)
    message(sprintf("%s: out30_z at %s cms = %s", k, paste(SHARED_LEVELS_CMS, collapse = "/"),
                    paste(round(z_lev, 3), collapse = "/")))
    grids <- c(setNames(lapply(COND_EFFECTS, function(e) { g <- build_effect_grid(e, dat); g$out30_z <- z_high; g }), COND_EFFECTS),
               setNames(lapply(INT_EFFECTS, build_effect_grid, data = dat, levels_z = z_lev), INT_EFFECTS))
    acc <- list()
    for (nm in names(w)[w > 0]) {
      fit <- read_rds_icloud(file.path(r$fit_dir, paste0(nm, ".rds")))
      stopifnot(nobs(fit) == r$n)
      for (eff in names(grids)) {
        pr <- w[[nm]] * epred_marginal(fit, grids[[eff]])
        acc[[eff]] <- if (is.null(acc[[eff]])) pr else acc[[eff]] + pr
      }
      rm(fit); gc(verbose = FALSE); message("  ", nm, sprintf(" (w = %.3f)", w[[nm]]))
    }
    saveRDS(list(ce = list(main = summarise_ce(acc, grids)), weights = list(main = w),
                 cond_cms = SHARED_HIGH_CMS, levels_cms = SHARED_LEVELS_CMS, cond_out30_z = z_high,
                 levels_out30_z = z_lev, cond_effects = names(grids), built = Sys.time(),
                 volume_ref = VOLUME_REF), f_sh)
    message("wrote ", f_sh)
    next
  }
  f_cache <- file.path(OUT, paste0(r$tag, "_figure_cache.rds"))
  f_hf    <- file.path(OUT, paste0(r$tag, "_ce_highflow_cache.rds"))
  if (file.exists(f_cache) || file.exists(f_hf)) { message(k, ": cache exists -- skipped (no overwrite)"); next }
  dat <- read.csv(r$data, stringsAsFactors = FALSE)
  dat$habitat2020 <- factor(dat$habitat2020)
  stopifnot(nrow(dat) == r$n)
  wt <- read.csv(file.path(r$fit_dir, "fit_edsm0-21_kfold5_station_weights.csv"))
  w  <- setNames(wt$stacking, wt$model)
  stopifnot(length(w) == 22, abs(sum(w) - 1) < 1e-6)

  z_high   <- unname(quantile(dat$out30_z, HIGH_PROB))
  cms_high <- unname(quantile(dat$OUT_Moving_Mean_30d, HIGH_PROB)) * CFS_TO_CMS
  message(sprintf("%s: %d tows; 90th-pct outflow %.0f cms (out30_z %.3f)", k, nrow(dat), cms_high, z_high))
  grids    <- setNames(lapply(CE_EFFECTS, build_effect_grid, data = dat), CE_EFFECTS)
  grids_hf <- setNames(lapply(COND_EFFECTS, function(e) { g <- grids[[e]]; g$out30_z <- z_high; g }), COND_EFFECTS)

  draws <- list(); acc <- list(); acc_hf <- list()
  for (nm in names(w)) {
    fit <- read_rds_icloud(file.path(r$fit_dir, paste0(nm, ".rds")))
    stopifnot(nobs(fit) == r$n, is.null(fit$data$habitat2020) ||
              identical(levels(factor(fit$data$habitat2020)), levels(dat$habitat2020)))
    df <- as.data.frame(as_draws_df(fit))
    bc <- setdiff(grep("^b_", names(df), value = TRUE), "b_Intercept")
    d  <- df[, bc, drop = FALSE]; if (length(bc)) names(d) <- normalize_b(bc)
    draws[[nm]] <- d
    if (w[[nm]] > 0) {
      for (eff in CE_EFFECTS) {
        pr <- w[[nm]] * epred_marginal(fit, grids[[eff]])
        acc[[eff]] <- if (is.null(acc[[eff]])) pr else acc[[eff]] + pr
      }
      for (eff in COND_EFFECTS) {
        pr <- w[[nm]] * epred_marginal(fit, grids_hf[[eff]])
        acc_hf[[eff]] <- if (is.null(acc_hf[[eff]])) pr else acc_hf[[eff]] + pr
      }
    }
    rm(fit, df); gc(verbose = FALSE); message("  ", nm, sprintf(" (w = %.3f)", w[[nm]]))
  }
  ce    <- list(main = summarise_ce(acc, grids))
  ce_hf <- ce; ce_hf$main[COND_EFFECTS] <- summarise_ce(acc_hf, grids_hf)
  weights <- list(main = w)
  saveRDS(list(weights = weights, draws = draws, ce = ce, built = Sys.time(),
               response = "n_l_75", volume_ref = VOLUME_REF, fit_dir = r$fit_dir), f_cache)
  saveRDS(list(ce = ce_hf, weights = weights, cond_out30_z = z_high, cond_cms = cms_high,
               cond_prob = HIGH_PROB, cond_effects = COND_EFFECTS, built = Sys.time(),
               volume_ref = VOLUME_REF), f_hf)
  write_csv(stacked_coef_table(draws, w), file.path(OUT, paste0(r$tag, "_stacked_coefficients_main.csv")))
  message("wrote ", f_cache, " + ", basename(f_hf))
}
