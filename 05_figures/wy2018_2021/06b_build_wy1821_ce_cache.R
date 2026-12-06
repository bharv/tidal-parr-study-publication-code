# =============================================================================
# 06b_build_wy1821_ce_cache.R  (2026-12-05; adopted from the ce_shared_outflow trial)
# Re-streams ONLY the TPS + EDSM catch conditional effects (per 10,000 m3) with outflow
# conditioning shared across surveys: non-outflow main effects at WY_HIGH_CMS, interaction
# outflow levels at WY_LEVELS_CMS (both converted to each survey's own out30_z). Same fits,
# stacking weights, resolution, re_formula and probs as the WY2018-2021 figure cache, which is
# only READ (run 06 first). Writes WY_CE_CACHE (refuses to overwrite). ~40 s.
# The catch CE stored inside the 06 cache (outflow at survey means / percentiles) is NOT used by
# the figure any more; 07 replaces it with this one.
#
#   caffeinate -ims Rscript 05_figures/wy2018_2021/06b_build_wy1821_ce_cache.R
# =============================================================================

source("05_figures/wy2018_2021/wy1821_notebook.R")
if (file.exists(WY_CE_CACHE)) stop(WY_CE_CACHE, " already exists -- refusing to overwrite")

wy_run(until = "build-or-load-cache", extra = "build-or-load-cache")   # loads the WY cache
stopifnot(cache_path == WY_CACHE, nrow(tow_12_6_edsm_wq_nona) == 3637L,
          all(grepl(paste0("^", WY_FIT_DIR, "/"), fit_paths_edsm)))

surveys <- list(
  tps  = list(names = fit_names_tps_catch,  crit = tps_criteria_cache, dat = tow_12_6_tps_wq_nona,
              params = combined_cond_plot_inputs$tps_selected_params),
  edsm = list(names = fit_names_edsm_catch, crit = edsm_criteria,      dat = tow_12_6_edsm_wq_nona,
              params = combined_cond_plot_inputs$edsm_selected_params))

t0 <- Sys.time()
res <- list(); cond <- list()
for (s in names(surveys)) {
  sv <- surveys[[s]]
  z_high   <- cms_to_z(WY_HIGH_CMS,   sv$dat)
  z_levels <- cms_to_z(WY_LEVELS_CMS, sv$dat)
  cond[[s]] <- list(z_high = z_high, z_levels = z_levels)
  message(sprintf("%s: out30_z at %s cms = %s", s, paste(WY_LEVELS_CMS, collapse = "/"),
                  paste(round(z_levels, 3), collapse = "/")))
  res[[paste0(s, "_result")]] <- compute_survey_ce(
    sv$names, fit_paths_all, sv$params, sv$crit,
    resolution  = combined_cond_plot_inputs$resolution,
    re_formula  = combined_cond_plot_inputs$re_formula,
    probs       = combined_cond_plot_inputs$probs,
    epred_fn    = epred_marginal_lognormal,
    volume_ref  = combined_cond_plot_inputs$volume_ref,
    int_levels  = list(out30_z = z_levels),
    cond_values = list(out30_z = z_high))
  # Check 4: stacking weight carried by models that contain each covariate
  w <- stacking_weights_streamed(sv$names, fit_paths_all, sv$crit, "stacking")
  cond[[s]]$weights  <- w
  cond[[s]]$fit_vars <- WY_FIT_VARS[names(w)[w > 0]]
}

out <- list(cond_catch = res, cond = cond, fit_vars = WY_FIT_VARS,
            meta = list(built_at = Sys.time(), high_cms = WY_HIGH_CMS, levels_cms = WY_LEVELS_CMS,
                        volume_ref = combined_cond_plot_inputs$volume_ref,
                        resolution = combined_cond_plot_inputs$resolution,
                        probs = combined_cond_plot_inputs$probs, wy_cache = WY_CACHE))
saveRDS(out, WY_CE_CACHE)
message("wrote ", WY_CE_CACHE, " in ", format(round(Sys.time() - t0, 1)))
