# =============================================================================
# 07_render_wy1821_figures.R
# -----------------------------------------------------------------------------
# TPS vs EDSM main-text figures with EDSM refit on WY2018-2021 (fits 0-21), "_wy1821" suffix
# (EPS/TIFF only; PDF follows the global tps.save_pdf_png toggle). Needs 05_build_wy1821_weights.R,
# 06_build_wy1821_figure_cache.R and (ce) 06b_build_wy1821_ce_cache.R first. Source notebooks are
# not edited.
#   ce / alt4 / alt5 -> output_figs/ (submission folder; reviewed 2026-12-05) + a 200-dpi PNG preview
#                       in output_figs/png_previews/. These replace the old *_kfold_countfix figures,
#                       whose drawing chunks were removed from 05_figures/main_text_ensemble_figures.Rmd; the
#                       drawing code now lives HERE.
#   comparison       -> output_figs_wy2018_2021/ (still under review)
#
# One figure per process (marquee glyph glitch: never draw a butterfly after the CE figure):
#   Rscript 05_figures/wy2018_2021/07_render_wy1821_figures.R ce          # catch CE, original scale (needs 06b)
#   Rscript 05_figures/wy2018_2021/07_render_wy1821_figures.R alt4        # butterfly, annotated
#   Rscript 05_figures/wy2018_2021/07_render_wy1821_figures.R alt5        # butterfly, clean
#   Rscript 05_figures/wy2018_2021/07_render_wy1821_figures.R comparison  # EDSM model-comparison lines
# Optional second argument: folder for PNG previews. Default: output_figs/png_previews for
# ce/alt4/alt5, none for comparison.
#
# CE figure (2026-12-05): catch CE from WY_CE_CACHE (06b, shared-outflow conditioning); continuous
# non-outflow curves solid over the covariate range seen in tows near the conditioning outflow
# (high level: out30 >= 0.75 x WY_HIGH_CMS; 200/350: within +-25%), dashed + faint outside it; rug:
# those tows black, the rest light grey (outflow panels: plain rug); y 0-6 outflow row, 0-2 (ticks
# 0/1/2) elsewhere, categorical bars past the top truncated with an arrow + printed bound;
# "Emergent Vegitation" -> "Emergent Vegetation", "Terminal" -> "Terminal Channel".
# =============================================================================

source("05_figures/wy2018_2021/wy1821_notebook.R")
args    <- commandArgs(trailingOnly = TRUE)
what    <- args[1]
preview <- if (length(args) >= 2) args[2] else if (what %in% c("ce", "alt4", "alt5")) WY_PREVIEW_DIR else NA
dir.create(WY_OUT, showWarnings = FALSE); dir.create(WY_MAIN_OUT, showWarnings = FALSE)

save_preview <- function(p, name, w_in, h_in) {
  if (is.na(preview)) return(invisible())
  dir.create(preview, showWarnings = FALSE, recursive = TRUE)
  ggplot2::ggsave(file.path(preview, paste0(name, ".png")), p, width = w_in, height = h_in,
                  dpi = 200, bg = "white")
}

if (what == "ce") {
  stopifnot(file.exists(WY_CE_CACHE))
  wy_run(until = "build-or-load-cache", extra = "build-or-load-cache")
  stopifnot(cache_path == WY_CACHE, nrow(tow_12_6_edsm_wq_nona) == 3637L)
  cs <- readRDS(WY_CE_CACHE)
  stopifnot(identical(cs$meta$high_cms, WY_HIGH_CMS), identical(cs$meta$levels_cms, WY_LEVELS_CMS))
  cond_catch <- cs$cond_catch

  level_fix <- c("Emergent Vegitation" = "Emergent Vegetation", "Terminal" = "Terminal Channel")

  # support flags (supp__) + rug attribute on every panel
  prep_survey <- function(ce, dat, z_levels) {
    hi_tows <- near_level(dat, WY_HIGH_CMS)
    for (eff in names(ce)) {
      d <- ce[[eff]]
      if (is.factor(d$effect1__)) {
        lv <- levels(d$effect1__); hit <- lv %in% names(level_fix)
        lv[hit] <- level_fix[lv[hit]]; levels(d$effect1__) <- lv
        ce[[eff]] <- d; next
      }
      v <- strsplit(eff, ":", fixed = TRUE)[[1]][1]
      x <- dat[[v]]; stopifnot(!is.null(x))
      if (eff == "out30_z") {                      # outflow panel: unchanged, plain rug
        attr(d, "rug") <- data.frame(x = x, hi = NA); ce[[eff]] <- d; next
      }
      if ("effect2__" %in% names(d)) {
        e2  <- d$out30_z              # effect2__ is a rounded label; use the exact z (legend -> exact cms)
        d$effect2__ <- e2
        lev <- sort(unique(e2))
        stopifnot(length(lev) == 3L, max(abs(lev - z_levels)) < 1e-6)
        d$supp__ <- FALSE
        for (i in seq_along(lev)) {
          r   <- range(x[near_level(dat, WY_LEVELS_CMS[i])])
          idx <- abs(e2 - lev[i]) < 1e-9
          d$supp__[idx] <- d$effect1__[idx] >= r[1] & d$effect1__[idx] <= r[2]
        }
      } else {
        stopifnot(max(abs(d$out30_z - cms_to_z(WY_HIGH_CMS, dat))) < 1e-6)   # conditioning applied
        r <- range(x[hi_tows])
        d$supp__ <- d$effect1__ >= r[1] & d$effect1__ <= r[2]
      }
      attr(d, "rug") <- data.frame(x = x, hi = hi_tows)
      ce[[eff]] <- d
    }
    ce
  }
  cond_catch$tps_result$ce  <- prep_survey(cond_catch$tps_result$ce,  tow_12_6_tps_wq_nona,
                                           cs$cond$tps$z_levels)
  cond_catch$edsm_result$ce <- prep_survey(cond_catch$edsm_result$ce, tow_12_6_edsm_wq_nona,
                                           cs$cond$edsm$z_levels)

  # Chlorophyll-a (TPS) / Dissolved oxygen (EDSM) panels are not drawn (flat, < 0.25 CPUE; see caption)
  cond_catch$tps_result$ce$chlorophyll_z <- NULL
  cond_catch$edsm_result$ce$dox_z        <- NULL

  # narrow (non-outflow) y-axis: smallest round top clearing every in-support band
  tops <- unlist(lapply(c(cond_catch$tps_result$ce, cond_catch$edsm_result$ce), function(d) {
    if (is.factor(d$effect1__)) return(max(d$upper__))
    if (!"supp__" %in% names(d)) return(NULL)
    max(d$upper__[d$supp__])
  }))
  nice_up <- function(m) { s <- 10^floor(log10(m)) / 2; ceiling(m / s) * s }
  WY_NARROW_YLIM <- if (!is.null(WY_NARROW_YLIM_FIXED)) WY_NARROW_YLIM_FIXED else c(0, nice_up(max(tops)))
  message("narrow y-limit: ", paste(WY_NARROW_YLIM, collapse = "-"),
          " (max in-support upper ", signif(max(tops), 3), ")")

  # plot_ce_effect override: in-support solid, out-of-support dashed/faint, rug from attribute
  plot_ce_effect_orig <- plot_ce_effect
  plot_ce_effect <- function(effect_data, ...) {
    rug <- attr(effect_data, "rug")
    # categorical interval running past the y-axis top: bar truncated at the top with an
    # arrowhead, true upper bound printed beside it (1 decimal)
    ylim_top <- list(...)$y_limits[2]
    if (is.factor(effect_data$effect1__) && !is.null(ylim_top) && any(effect_data$upper__ > ylim_top)) {
      over <- effect_data$upper__ > ylim_top
      p <- plot_ce_effect_orig(effect_data, ...)
      p$layers[[2]]$data <- effect_data[!over, , drop = FALSE]        # errorbars that fit
      od <- effect_data[over, , drop = FALSE]
      od$top <- ylim_top * 0.995
      od$lab <- sprintf("%.1f", od$upper__)
      p <- p +
        ggplot2::geom_segment(data = od, ggplot2::aes(x = effect1__, xend = effect1__, y = lower__, yend = top),
          inherit.aes = FALSE, linewidth = 0.5,
          arrow = grid::arrow(length = grid::unit(1.6, "mm"), angle = 25, type = "closed")) +
        ggplot2::geom_errorbar(data = od, ggplot2::aes(x = effect1__, ymin = lower__, ymax = lower__),
          inherit.aes = FALSE, width = 0.2) +                       # lower cap, as on the other bars
        ggplot2::geom_text(data = od, ggplot2::aes(x = effect1__, y = ylim_top * 0.93, label = lab),
          inherit.aes = FALSE, nudge_x = 0.12, hjust = 0, size = 8 / ggplot2::.pt)
      return(p)
    }
    if (!"supp__" %in% names(effect_data)) {
      p <- plot_ce_effect_orig(effect_data, ...)
    } else {
      grp <- if ("effect2__" %in% names(effect_data)) as.character(effect_data$effect2__) else rep("1", nrow(effect_data))
      out_draw <- logical(nrow(effect_data))
      for (g in unique(grp)) {                     # out-of-support + its neighbouring point (no gap)
        ii <- which(grp == g); ii <- ii[order(effect_data$effect1__[ii])]
        o  <- !effect_data$supp__[ii]
        out_draw[ii] <- o | c(FALSE, head(o, -1)) | c(tail(o, -1), FALSE)
      }
      in_df  <- effect_data; in_df[!in_df$supp__, c("estimate__", "lower__", "upper__")] <- NA
      out_df <- effect_data; out_df[!out_draw,   c("estimate__", "lower__", "upper__")] <- NA
      if ("effect2__" %in% names(out_df)) out_df$effect2_factor <- factor(out_df$effect2__)
      attr(in_df, "rug") <- NULL
      p <- suppressWarnings(plot_ce_effect_orig(in_df, ...)) +
        ggplot2::geom_ribbon(data = out_df, ggplot2::aes(ymin = lower__, ymax = upper__),
                             alpha = 0.07, colour = NA, na.rm = TRUE) +
        ggplot2::geom_line(data = out_df, linewidth = 0.4, linetype = "22", na.rm = TRUE)
      p$layers[[1]]$geom_params$na.rm <- TRUE; p$layers[[2]]$geom_params$na.rm <- TRUE
    }
    if (!is.null(rug)) {
      rug_layer <- function(df, col, a) ggplot2::geom_rug(
        data = df, ggplot2::aes(x = x), inherit.aes = FALSE, sides = "b", colour = col, alpha = a,
        linewidth = 0.25, length = grid::unit(0.03, "npc"))
      p <- if (all(is.na(rug$hi))) p + rug_layer(rug, "black", 0.3) else
        p + rug_layer(rug[!rug$hi, , drop = FALSE], "grey60", 0.25) +
            rug_layer(rug[rug$hi, , drop = FALSE], "black", 0.6)
    }
    p
  }

  # whole-number y ticks (0, 1, 2) on the non-outflow panels; the outflow row keeps its own ticks
  plot_ce_effect_masked <- plot_ce_effect
  plot_ce_effect <- function(effect_data, ...) {
    p <- plot_ce_effect_masked(effect_data, ...)
    yl <- list(...)$y_limits
    if (!is.null(yl) && isTRUE(all.equal(yl, WY_NARROW_YLIM)))
      p <- p + ggplot2::scale_y_continuous(breaks = seq(yl[1], yl[2], by = 1))
    p
  }
  ci <- combined_cond_plot_inputs_origscale
  stopifnot(dirname(ci$output_file) == WY_MAIN_OUT, grepl("_wy1821$", ci$output_file))
  ens_cond_combined_orig <- combined_cond_effects_plot_cached(
    tps_result           = cond_catch$tps_result,
    edsm_result          = cond_catch$edsm_result,
    wide_y_params        = ci$wide_y_params,
    narrow_y_params      = ci$narrow_y_params,
    param_labels         = ci$param_labels,
    y_axis_label         = ci$y_axis_label,
    tps_title            = ci$tps_title,
    edsm_title           = ci$edsm_title,
    main_title           = ci$main_title,
    show_facet_subtitles = ci$show_facet_subtitles,
    legend_position      = ci$legend_position,
    tps_z_stats          = tps_z_stats_origscale,
    edsm_z_stats         = edsm_z_stats_origscale,
    facet_spec           = ci$facet_spec,
    tps_rug_data         = NULL,   # rug drawn by the plot_ce_effect override above
    edsm_rug_data        = NULL,
    y_limits_wide        = WY_WIDE_YLIM,
    y_limits_narrow      = WY_NARROW_YLIM)
  if (SAVE_PDF_PNG) ggsave(paste0(ci$output_file, ".pdf"), ens_cond_combined_orig, device = "pdf",
                           width = ci$output_width, height = ci$output_height)
  save_eps_or_tiff(ens_cond_combined_orig, ci$output_file, width = ci$output_width,
                   height = ci$output_height, dpi = 600)
  save_preview(ens_cond_combined_orig, basename(ci$output_file), ci$output_width, ci$output_height)

} else if (what %in% c("alt4", "alt5")) {
  stopifnot(file.exists(WY_CACHE))
  wy_run(until = "build-or-load-cache",
         extra = c("build-or-load-cache", "butterfly-alt4-fn", "alt4-inputs", "alt5-inputs"))
  stopifnot(cache_path == WY_CACHE, nrow(tow_12_6_edsm_wq_nona) == 3637L,
            grepl("wy2018_2021", figcache$meta$edsm_source))
  bi <- if (what == "alt4") butterfly_forest_alt4_inputs else butterfly_forest_alt5_inputs
  stopifnot(dirname(bi$output_file) == WY_MAIN_OUT, grepl("_wy1821$", bi$output_file))
  # every alt4 argument passed through by name (alt5 = alt4 inputs + cosmetic flags)
  bf_args <- intersect(names(bi), names(formals(combined_cluster_butterfly_plot_alt4)))
  bf <- do.call(combined_cluster_butterfly_plot_alt4, c(
    list(tps_fit_names = fit_names_tps_catch, edsm_fit_names = fit_names_edsm_catch,
         fit_paths = fit_paths_all, tps_criteria = tps_criteria_cache,
         edsm_criteria = edsm_criteria, draws_cache = beta_draws_cache),
    bi[bf_args]))
  # trim the empty band left of the angled labels; the forest panel takes the width (84 mm total)
  bf <- bf + ggplot2::theme(plot.margin = grid::unit(
    c(5.5, 5.5, 5.5, -WY_BFLY_LEFT_TRIM_MM * 72.27 / 25.4), "pt"))
  if (SAVE_PDF_PNG) ggsave(paste0(bi$output_file, ".pdf"), bf, device = "pdf",
                           width = bi$output_width, height = bi$output_height)
  save_eps_or_tiff(bf, bi$output_file, width = bi$output_width, height = bi$output_height,
                   dpi = bi$output_dpi)
  save_preview(bf, basename(bi$output_file), bi$output_width, bi$output_height)

} else if (what == "comparison") {
  ch <- rmd_chunks("05_figures/model_comparison_forest.Rmd", list(
    c('OUT_DIR <- "output_figs"', sprintf('OUT_DIR <- "%s"', WY_OUT)),
    c('readRDS("fits_edsm_countfix/kfold5_station_criteria_bundle.rds")',
      sprintf('readRDS("%s/kfold5_station_criteria_bundle.rds")', WY_FIT_DIR)),
    c('read_comparison("fits_edsm_countfix/fit_edsm_topmods_catch_kfold5_station_comparisons.csv")',
      sprintf('read_comparison("%s/fit_edsm_topmods_catch_kfold5_station_comparisons.csv")', WY_FIT_DIR)),
    c('"model_comparison_edsm_kfold_lines.png"', '"model_comparison_edsm_kfold_lines_wy1821.png"')))
  todo <- names(ch)[seq_len(match("fig-edsm-lines", names(ch)))]   # stop before the TPS-only figures
  for (l in todo) { message(">> chunk ", l); eval(parse(text = ch[[l]]), envir = globalenv()) }
  save_preview(fig_edsm_lines, "model_comparison_edsm_kfold_lines_wy1821", 10, 8.5)

} else stop("unknown figure: ", what)
message("done: ", what)
