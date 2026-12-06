# =============================================================================
# 06_build_wy1821_figure_cache.R
# -----------------------------------------------------------------------------
# Builds cache_wy2018_2021/fast_figure_cache_kfold_wy1821_per10k.rds: the figure cache for
# the TPS vs EDSM figures with EDSM refit on WY2018-2021 (fits 0-21, main set).
#
#   * TPS catch draws + PSIS-LOO criteria, TPS catch CE and all fork-length pieces are COPIED
#     from cache/fast_figure_cache_kfold_countfix_per10k.rds (TPS fits unchanged).
#   * EDSM b_* draws and the EDSM ensemble CE (per 10,000 m3, outflow at its 10/50/90th
#     percentiles) are RE-STREAMED from fits_edsm_wy2018_2021/, weighted by that folder's
#     k-fold stacking weights (run 02_edsm_catch_models/wy2018_2021/05_build_wy1821_weights.R first).
#   * Same covariate panels, resolution, re_formula and probabilities as the notebook.
# Refuses to overwrite. Nothing in cache/ is written.
#
#   caffeinate -ims Rscript 05_figures/wy2018_2021/06_build_wy1821_figure_cache.R
# =============================================================================

source("05_figures/wy2018_2021/wy1821_notebook.R")
if (file.exists(WY_CACHE)) stop(WY_CACHE, " already exists -- refusing to overwrite")
OLD_CACHE <- "cache/fast_figure_cache_kfold_countfix_per10k.rds"

wy_run(until = "build-or-load-cache")
stopifnot(cache_path == WY_CACHE,
          all(grepl(paste0("^", WY_FIT_DIR, "/"), fit_paths_edsm)),
          nrow(tow_12_6_edsm_wq_nona) == 3637L,
          identical(combined_cond_plot_inputs$volume_ref, 10000),
          identical(combined_cond_plot_inputs$int_probs, c(0.1, 0.5, 0.9)))

old <- base::readRDS(OLD_CACHE)
# (catch_selected no longer compared: since 2026-12-05 the facet_spec drops Chlorophyll-a / DO, and the
#  figure's catch CE comes from 06b_build_wy1821_ce_cache.R, not from this cache)
stopifnot(identical(old$meta$fl_selected,         cond_plot_inputs_fl$selected_params_cond),
          identical(old$meta$resolution,          combined_cond_plot_inputs$resolution),
          identical(old$meta$probs,               combined_cond_plot_inputs$probs),
          identical(old$meta$volume_ref,          combined_cond_plot_inputs$volume_ref),
          identical(old$meta$int_probs,           combined_cond_plot_inputs$int_probs))

t0 <- Sys.time()
message("Streaming EDSM b_* draws from ", WY_FIT_DIR, " ...")
edsm_be <- extract_beta_and_criterion(fit_names_edsm_catch, fit_paths_edsm)

w <- stacking_weights_streamed(fit_names_edsm_catch, fit_paths_edsm, edsm_criteria)
message("EDSM WY2018-2021 stacking weights:")
print(round(sort(w[w > 0.001], decreasing = TRUE), 3))
# must agree with the weights CSV written by script 05
w05 <- read.csv(file.path(WY_FIT_DIR, "fit_edsm0-21_kfold5_station_weights.csv"))
w05 <- setNames(w05$stacking, sub("fit_edsm_", "fit_edsm_catch", w05$model))
stopifnot(max(abs(w05[names(w)] - w)) < 1e-6)

message("EDSM ensemble conditional effects per 10,000 m3 ...")
edsm_result <- compute_survey_ce(
  fit_names_edsm_catch, fit_paths_all,
  combined_cond_plot_inputs$edsm_selected_params, edsm_criteria,
  resolution = combined_cond_plot_inputs$resolution,
  re_formula = combined_cond_plot_inputs$re_formula,
  probs      = combined_cond_plot_inputs$probs,
  epred_fn   = epred_marginal_lognormal,
  volume_ref = combined_cond_plot_inputs$volume_ref,
  int_probs  = combined_cond_plot_inputs$int_probs)

figcache <- old
figcache$beta_draws_cache[fit_names_edsm_catch] <- edsm_be$draws
figcache$cond_catch$edsm_result <- edsm_result
figcache$meta$built_at     <- Sys.time()
figcache$meta$edsm_source  <- paste("fits_edsm_wy2018_2021 (EDSM WY2018-2021, fits 0-21),",
                                    "re-streamed by 06_build_wy1821_figure_cache.R")
figcache$meta$tps_fl_source <- paste("copied from", OLD_CACHE)
figcache$meta$edsm_weights <- w
dir.create(dirname(WY_CACHE), showWarnings = FALSE)
saveRDS(figcache, WY_CACHE)
message("Wrote ", WY_CACHE, " in ", format(round(difftime(Sys.time(), t0, units = "mins"), 1)))
