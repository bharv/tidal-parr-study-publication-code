# =============================================================================
# wy1821_notebook.R -- shared by 06_build_wy1821_figure_cache.R and 07_render_wy1821_figures.R
# -----------------------------------------------------------------------------
# Reads 05_figures/main_text_ensemble_figures.Rmd, applies exact text substitutions IN MEMORY (each must
# match exactly once, or the run stops) so that it points at the EDSM WY2018-2021 fits, data,
# k-fold bundle, cache and figure folder, then evaluates chosen chunks by label -- including
# chunks marked eval=FALSE / purl=FALSE. The Rmd itself is never edited. TPS and fork-length
# inputs are untouched (TPS already covers WY2018-2021).
#
# 2026-12-05 (adopted from the ce_shared_outflow trial): the catch CE figure conditions on a SHARED
# absolute outflow for both surveys -- non-outflow panels at WY_HIGH_CMS, distance x outflow panels at
# WY_LEVELS_CMS -- streamed by 06b_build_wy1821_ce_cache.R; Chlorophyll-a/DO row dropped; curves
# dashed outside the covariate range seen near the conditioning outflow (07); labels harmonised
# between the CE and butterfly figures; butterflies at 84 mm with the empty left band trimmed.
# =============================================================================

WY_RMD      <- "05_figures/main_text_ensemble_figures.Rmd"
WY_FIT_DIR  <- "fits_edsm_wy2018_2021"
WY_CACHE    <- "cache_wy2018_2021/fast_figure_cache_kfold_wy1821_per10k.rds"
WY_OUT      <- "output_figs_wy2018_2021"   # only the (undrawn) z-scale CE path points here; every reviewed figure goes to WY_MAIN_OUT
WY_MAIN_OUT <- "output_figs"               # submission folder: reviewed figures (CE + butterflies)
WY_PREVIEW_DIR <- file.path(WY_MAIN_OUT, "png_previews")
WY_EDSM_RAW <- file.path(WY_FIT_DIR, "data/tow_12_6_edsm_wq_nona_v7.4_wy2018_2021.csv")

# ---- shared-outflow CE + figure knobs ----
WY_CE_CACHE <- "cache_wy2018_2021/ce_catch_shared_outflow_wy1821.rds"   # 06b_build_wy1821_ce_cache.R
CMS_PER_CFS     <- 0.0283168
WY_HIGH_CMS     <- 2000                 # shared conditioning outflow (Check 1)
WY_LEVELS_CMS   <- c(200, 350, 2000)    # shared interaction levels (Check 2)
WY_BAND         <- 0.25                 # "near" a level = within +-25%; high level: >= 0.75 x level
WY_CE_HEIGHT_IN       <- 7.4   # CE height: 9.25 in (235 mm) after dropping 1 of 6 rows, then -20% -> 7.4 in (188 mm)
WY_CE_NOOFFMAIN_HEIGHT_IN <- 7.4 * 4 / 5 + 0.15  # 4-row CE (no distance off mainstem): same panel heights
WY_WIDE_YLIM          <- c(0, 6)  # outflow-row y-axis (bands above 6 are clipped)
WY_NARROW_YLIM_FIXED  <- c(0, 2)  # other panels; NULL = smallest round top clearing all in-support bands
                                 # (bars past the top get an arrow + printed bound; ribbons are clipped)
WY_BFLY_LEFT_TRIM_MM  <- 13    # empty band cut from the left of the butterfly figure
WY_ANNOT_X_GAP        <- 0.45  # spacing of the butterfly number(weight) labels (was 0.35)
WY_FIT_VARS     <- list()               # filled during the CE stream (Check 4)


wy_subs <- list(
  c('cache_path    <- "cache/fast_figure_cache_kfold_countfix_per10k.rds"',
    sprintf('cache_path    <- "%s"', WY_CACHE)),
  # raw EDSM rows: the z -> original-unit back-transform and the rug ticks must use the
  # WY2018-2021 rows the z-scores were standardised on
  c('read.csv("data/tow_12_6_edsm_wq_nona_v7.4.csv", stringsAsFactors = FALSE)',
    sprintf('read.csv("%s", stringsAsFactors = FALSE)', WY_EDSM_RAW)),
  c('paste0("fits_edsm_countfix/fit_edsm_", edsm_nums, ".rds")',
    sprintf('paste0("%s/fit_edsm_", edsm_nums, ".rds")', WY_FIT_DIR)),
  c('readRDS("fits_edsm_countfix/kfold5_station_criteria_bundle.rds")',
    sprintf('readRDS("%s/kfold5_station_criteria_bundle.rds")', WY_FIT_DIR)),
  # butterfly labels carry hard-coded [TPS;EDSM] tow counts -- EDSM WY2018-2021 counts
  # (Terminal stays 28: no terminal-channel tows were lost)
  c('Shoal [319;3473]\\n(ref: Distrib [276;740])', 'Shoal [319;2940]\\n(ref: Distributary [276;669])'),
  c('"output_figs/combined_TPS_EDSM_conditional_effects_kfold"',
    sprintf('"%s/combined_TPS_EDSM_conditional_effects_kfold_wy1821"', WY_OUT)),
  # ---- compute_survey_ce: fixed (z) interaction levels + conditioning values ----
  c('volume_ref = NULL, int_probs = NULL) {',
    'volume_ref = NULL, int_probs = NULL,\n                              int_levels = NULL, cond_values = NULL) {'),
  c('if (!is.null(int_probs) && any(is_int)) {',
    'if ((!is.null(int_probs) || !is.null(int_levels)) && any(is_int)) {'),
  c('int_cond <- setNames(lapply(mods, function(v) unname(quantile(f$data[[v]], int_probs))), mods)',
    'int_cond <- if (!is.null(int_levels)) int_levels[mods] else setNames(lapply(mods, function(v) unname(quantile(f$data[[v]], int_probs))), mods)'),
  # main effects (not the conditioning variable itself) get the conditioning values in their grid
  c('grids[[key]] <- nd',
    paste0('if (!grepl(":", key, fixed = TRUE)) for (cv in setdiff(names(cond_values), key)) {\n',
           '            nd[[cv]] <- cond_values[[cv]]; ce_template[[key]][[cv]] <- cond_values[[cv]] }\n',
           '          grids[[key]] <- nd')),
  # record each weighted fit's predictors (Check 4: which models carry which covariate)
  c('    pred_names <- union(pred_names, all.vars(f$formula$formula[[3]]))',
    paste0('    pred_names <- union(pred_names, all.vars(f$formula$formula[[3]]))\n',
           '    WY_FIT_VARS[[nm]] <<- all.vars(f$formula$formula[[3]])')),
  # ---- CE plot: x breaks at round ORIGINAL-unit values, never negative (TPS Secchi "-3") ----
  c('          p <- p + scale_x_continuous(\n            labels = function(z_val) {',
    paste0('          p <- p + scale_x_continuous(\n',
           '            breaks = function(lims) { o <- pretty(lims * eff_stats$sd + eff_stats$mean, n = 4)\n',
           '              o <- o[o >= 0]; (o - eff_stats$mean) / eff_stats$sd },\n',
           '            labels = function(z_val) {')),
  # ---- butterfly labels: match the CE factor levels ----
  c('Earthen levee [225]\\n(ref: Cutbank [169])', 'Earthen Levee [225]\\n(ref: Cut Bank [169])'),
  c('"Emergent vegetation [88]"', '"Emergent Vegetation [88]"'),
  c('"Natural edge [43]"',        '"Natural Edge [43]"'),
  c('"Shoal [293]"',              '"Open Shoal [293]"'),
  # ---- CE: drop the Chlorophyll-a (TPS) / Dissolved oxygen (EDSM) row (flat, < 0.25 CPUE);
  #      height cut by one row so panel heights stay the same (11 in for 6 rows) ----
  c('  5L,   "tps",    "b_chlorophyll_z",\n  5L,   "edsm",   "b_dox_z",\n', ''),
  c('  output_height = 11\n', sprintf('  output_height = %s\n', WY_CE_HEIGHT_IN)),
  # ---- butterfly alt4: trim the empty band left of the angled labels (negative left plot
  #      margin; the panel takes the width) and space the number(weight) labels further apart ----
  c('output_width  = 88  / 25.4,', 'output_width  = 84  / 25.4,'),  # E&C one-column max; no cropping needed
  # interaction legends at the TOP-RIGHT of their panels
  c('          legend.position      = c(0, 1.1),\n          legend.justification = c(0, 1),',
    '          legend.position      = c(1, 1.1),\n          legend.justification = c(1, 1),'),
  c('  annot_x_gap      = 0.35,', sprintf('  annot_x_gap      = %s,', WY_ANNOT_X_GAP)),
  c('  edsm_annot_x = 2,', '  edsm_annot_x = 1.75,'),            # last EDSM label clears the right edge
  c('  outer_pad_frac_bottom = 0.55,   # bottom margin = 55%', '  outer_pad_frac_bottom = 0.75,   # bottom margin = 55%'))  # bottom label no longer cut off

wy_chunks <- function() rmd_chunks(WY_RMD, wy_subs)

# any Rmd -> named list of chunk code after exact one-match substitutions
rmd_chunks <- function(rmd, subs) {
  txt <- paste(readLines(rmd, warn = FALSE), collapse = "\n")
  for (s in subs) {
    n <- lengths(regmatches(txt, gregexpr(s[1], txt, fixed = TRUE)))
    if (n != 1) stop(sprintf("%s: substitution matched %d times, expected 1:\n  %s", rmd, n, s[1]))
    txt <- sub(s[1], s[2], txt, fixed = TRUE)
  }
  ln <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  st <- grep("^```\\{r", ln); en <- grep("^```\\s*$", ln)
  lab <- sub("^```\\{r[ ,]*([^,} ]*).*$", "\\1", ln[st])
  code <- lapply(st, function(s) { e <- en[en > s][1]; if (e > s + 1) ln[(s + 1):(e - 1)] else character() })
  setNames(code, lab)
}

# evaluate every chunk BEFORE `until` (exclusive), then the named extra chunks in order
wy_run <- function(until = "build-or-load-cache", extra = character()) {
  ch <- wy_chunks()
  stopifnot(until %in% names(ch), all(extra %in% names(ch)))
  todo <- c(names(ch)[seq_len(match(until, names(ch)) - 1L)], extra)
  for (l in todo) {
    message(">> chunk ", l)
    eval(parse(text = ch[[l]]), envir = globalenv())
  }
  invisible(todo)
}

# cms -> each survey's out30_z (the model z-scores are the data file's mean/sd standardisation)
cms_to_z <- function(cms, dat) {
  o <- dat$OUT_Moving_Mean_30d
  stopifnot(max(abs((o - mean(o)) / sd(o) - dat$out30_z)) < 1e-8)
  (cms / CMS_PER_CFS - mean(o)) / sd(o)
}

# tows "at" an outflow level: within +-WY_BAND, or >= (1 - WY_BAND) x level for the high level
near_level <- function(dat, cms) {
  q <- dat$OUT_Moving_Mean_30d * CMS_PER_CFS
  if (cms >= WY_HIGH_CMS) q >= (1 - WY_BAND) * cms else abs(q - cms) <= WY_BAND * cms
}
