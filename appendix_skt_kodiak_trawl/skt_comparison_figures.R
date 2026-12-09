# =============================================================================
# skt_comparison_figures.R
# -----------------------------------------------------------------------------
# SKT (Spring Kodiak Trawl): WY2018-2021 (the TPS years, database counts) vs the full
# record (WY2002-2023). Both fit sets already exist (skt_full_record_appendix.Rmd,
# SKT_RUN = wy2018_2021 / full); this script only draws figures, from the small figure
# caches, the model datasets and the LOO comparison tables. No fit is loaded.
# (The WY2017-2021 comparison, SKT_CMP_WY=wy2017_2021, was retired 2026-12-05.)
#
#   1. butterfly coefficient forest, WY2018-2021 above each axis / full record below
#      (template: combined_TPS_EDSM_butterfly_forest_alt4_kfold_countfix)
#   2. ensemble conditional effects, one column per record, original units, with a
#      rug of observed tows (template: combined_TPS_EDSM_conditional_effects_origscale_kfold_wy1821).
#      2026-12-05: non-outflow panels conditioned at each record's OWN 90th-percentile 30-day
#      outflow (cache: skt_build_ce_highflow_cache.R); curves solid over the covariate range seen
#      in tows near the conditioning outflow, dashed + faint outside; rug black for those tows,
#      grey otherwise; round non-negative x breaks; arrow + value for bars past the y-limit.
#   3. model comparison (ELPD forest + stacking weight + covariate grid), one per record
#      and model set (template: model_comparison_edsm_kfold_lines_countfix)
#   4. Secchi-depth (water clarity) conditional effect, the two records side by side,
#      Estuaries & Coasts sizing (174 mm two-column width, Helvetica, >= 8 pt)
#
# The figure FUNCTIONS are not copied: they are sourced from the main-text notebooks
# (the butterfly / CE functions from the ensemble-figure notebook, the comparison
# builder from model_comparison_forest), so the SKT figures stay identical in style.
#
# Coefficient scale (figure 1). Each record z-scores its covariates against its OWN
# mean and SD, and the SDs differ between records, so raw z-score coefficients are not
# comparable across records. With RESCALE_TO_FULL = TRUE the WY2018-2021 draws are re-expressed per SD of the full
# record: beta * sd_full / sd_wy (product over both terms for an interaction). Terms
# that appear in an interaction are main effects at each record's own covariate means,
# so those rows remain approximately, not exactly, comparable.
#
# Run from the project root:  Rscript skt_analysis/skt_comparison_figures.R
# (in the submission repo:     Rscript appendix_skt_kodiak_trawl/skt_comparison_figures.R)
# Needs (once) skt_build_ce_highflow_cache.R, working project only (it loads the fits).
# Outputs: <SKT folder>/comparison_figs/ (TIFF/EPS) + comparison_figs/png_previews/ (200-dpi
# PNG copies the write-up knits from, skt_appendix_writeup_wy1821.Rmd)
# =============================================================================

suppressMessages({
  library(dplyr); library(tidyr); library(tibble); library(stringr)
  library(ggplot2); library(patchwork)
})

# ---- where things live (working project vs submission repo) ---------------------------
IS_PNAS <- file.exists("05_figures/main_text_ensemble_figures.Rmd")
NB_FIGS <- if (IS_PNAS) "05_figures/main_text_ensemble_figures.Rmd" else "Ensemble_figures_fast_kfold.Rmd"
NB_CMP  <- if (IS_PNAS) "05_figures/model_comparison_forest.Rmd"     else "model_comparison_forest.Rmd"
SKT_DIR <- if (IS_PNAS) "appendix_skt_kodiak_trawl"                  else "skt_analysis"
# The truncated run compared with the full record: WY2018-2021, the TPS years.
WY_CFG  <- list(dir = "wy2018_2021_db", tag = "skt_wy1821db", label = "WY2018-2021",
                out = "comparison_figs", stem = "skt_wy1821_vs_full", secchi = "_wy1821")
OUT     <- file.path(SKT_DIR, WY_CFG$out)
PREVIEW <- file.path(OUT, "png_previews")
dir.create(PREVIEW, showWarnings = FALSE, recursive = TRUE)

RESCALE_TO_FULL <- TRUE
CMS <- 0.0283168

# Evaluate named chunks of an Rmd (function definitions only). `drop` removes matching lines;
# `subs` = list of c(old, new) exact substitutions applied in memory (each must match once).
source_chunks <- function(rmd, labels, drop = NULL, subs = NULL) {
  txt <- paste(readLines(rmd, warn = FALSE), collapse = "\n")
  for (s in subs) {
    n <- lengths(regmatches(txt, gregexpr(s[1], txt, fixed = TRUE)))
    if (n != 1) stop(sprintf("%s: substitution matched %d times, expected 1:\n  %s", rmd, n, s[1]))
    txt <- sub(s[1], s[2], txt, fixed = TRUE)
  }
  ln <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  st <- grep("^```\\{r", ln); en <- grep("^```\\s*$", ln)
  lab <- sub("^```\\{r[ ,]*([^, }]+).*", "\\1", ln[st])
  for (l in labels) {
    i <- which(lab == l); if (length(i) != 1) stop("chunk '", l, "' not found once in ", rmd)
    body <- ln[(st[i] + 1):(en[en > st[i]][1] - 1)]
    if (!is.null(drop)) body <- body[!grepl(drop, body)]
    eval(parse(text = body), envir = globalenv())
  }
}
# As in the main-text WY2018-2021 CE figure (scripts/wy2018_2021/wy1821_notebook.R): x breaks at
# round ORIGINAL-unit values, never negative; interaction legends at the top right.
CE_SUBS <- list(
  c('          p <- p + scale_x_continuous(\n            labels = function(z_val) {',
    paste0('          p <- p + scale_x_continuous(\n',
           '            breaks = function(lims) { o <- pretty(lims * eff_stats$sd + eff_stats$mean, n = 4)\n',
           '              o <- o[o >= 0]; (o - eff_stats$mean) / eff_stats$sd },\n',
           '            labels = function(z_val) {')),
  c('          legend.position      = c(0, 1.1),\n          legend.justification = c(0, 1),',
    '          legend.position      = c(1, 1.1),\n          legend.justification = c(1, 1),'))
source_chunks(NB_FIGS, c("setup", "helpers", "ccep-cached", "butterfly-alt4-fn"), subs = CE_SUBS)
source_chunks(NB_CMP,  c("setup", "covariate-defs", "figure-builder"), drop = "dir.create\\(OUT_DIR")
OUT_DIR <- OUT                                        # save_figure() writes here
# TIFF (or EPS) only by default; options(tps.save_pdf_png = TRUE) adds .pdf + _preview.png
# (user, 2026-12-03: TIFF only, appendices included).
SAVE_PDF_PNG <- isTRUE(getOption("tps.save_pdf_png", FALSE))

read_rds_icloud <- function(p) {
  for (i in 1:6) {
    r <- try(readRDS(p), silent = TRUE)
    if (!inherits(r, "try-error")) return(r)
    system2("brctl", c("download", shQuote(p))); Sys.sleep(15)
  }
  stop("cannot read ", p)
}

# ---- the two fit sets --------------------------------------------------------------------
RUNS <- list(
  wy   = WY_CFG[c("dir", "tag", "label")],
  full = list(dir = "full_record",    tag = "skt_full",     label = "WY2002-2023"))
for (k in names(RUNS)) {
  r <- RUNS[[k]]
  r$cache <- read_rds_icloud(file.path(SKT_DIR, r$dir, "cache", paste0(r$tag, "_figure_cache.rds")))
  r$data  <- read.csv(file.path(SKT_DIR, r$dir, "data", paste0(r$tag, "_tow_model_data.csv")))
  r$cmp   <- lapply(c(main = "main", appendix = "appendix"), function(s)
    read.csv(file.path(SKT_DIR, r$dir, "fits", sprintf("%s_loo_comparison_%s.csv", r$tag, s)),
             stringsAsFactors = FALSE))
  RUNS[[k]] <- r
}
cat("tows:", nrow(RUNS$wy$data), paste0("(", RUNS$wy$label, ") /"), nrow(RUNS$full$data), "(full record)\n")

z_src <- c(out30_z = "OUT_Moving_Mean_30d", secchi_z = "Secchi",
           distance_along_channel_z = "DistanceAlongChannel", distance_m_z = "Distance_m",
           salinity_z = "Salinity", temperature_z = "Temperature")
# every z column must be (x - mean) / sd of that record
for (r in RUNS) for (v in names(z_src)) {
  x <- r$data[[z_src[[v]]]]
  stopifnot(max(abs((x - mean(x)) / sd(x) - r$data[[v]])) < 1e-8)
}
sd_ratio <- vapply(z_src, function(col) sd(RUNS$full$data[[col]]) / sd(RUNS$wy$data[[col]]), 0)
cat("SD ratio full /", RUNS$wy$label, ":\n"); print(round(sd_ratio, 3))

# TIFF/EPS in OUT; a 200-dpi PNG copy in OUT/png_previews/ (the write-up knits from it: Word
# cannot embed TIFF); PDF only with options(tps.save_pdf_png = TRUE)
save_set <- function(p, stem, w_in, h_in, dpi = 600) {
  f <- file.path(OUT, stem)
  if (SAVE_PDF_PNG) ggsave(paste0(f, ".pdf"),  p, device = "pdf",  width = w_in, height = h_in)
  save_eps_or_tiff(p, f, width = w_in, height = h_in, dpi = dpi)
  ggsave(file.path(PREVIEW, paste0(stem, "_preview.png")), p, device = "png", dpi = 600,   # 600 dpi since 2026-12-06
         width = w_in, height = h_in, bg = "white")
  message("wrote ", f, " (", round(w_in * 25.4), " x ", round(h_in * 25.4), " mm)")
}

# =============================================================================
# 1. Butterfly forest (drawn FIRST: drawing a CE figure earlier in the same session
#    corrupts the butterfly's marquee x-axis labels)
# =============================================================================
SET <- "main"
scale_factor <- function(param) {
  parts <- strsplit(sub("^b_", "", param), ":", fixed = TRUE)[[1]]
  prod(vapply(parts, function(v) if (v %in% names(sd_ratio)) sd_ratio[[v]] else 1, 0))
}
prep_draws <- function(run, prefix, rescale) {
  w  <- run$cache$weights[[SET]]
  dr <- run$cache$draws[names(w)]
  if (rescale) dr <- lapply(dr, function(d) { for (p in names(d)) d[[p]] <- d[[p]] * scale_factor(p); d })
  names(dr) <- paste0(prefix, names(dr)); names(w) <- paste0(prefix, names(w))
  list(draws = dr, w = w)
}
bw_wy   <- prep_draws(RUNS$wy,   "wy_",   RESCALE_TO_FULL)
bw_full <- prep_draws(RUNS$full, "full_", FALSE)

# The butterfly function asks stacking_weights_streamed() for each set's weights; serve the
# stacking weights already computed by the SKT notebook (PSIS-LOO, main set) instead.
W_LOOKUP <- c(bw_wy$w, bw_full$w)
stacking_weights_streamed <- function(fit_names, fit_paths = NULL, criteria = NULL, method = "stacking") {
  w <- W_LOOKUP[fit_names]; stopifnot(!anyNA(w)); w
}

skt_labels <- c(
  "b_out30_z"                          = "30-day outflow",
  "b_secchi_z"                         = "Secchi depth",
  "b_distance_along_channel_z"         = "Distance downstream",
  "b_distance_along_channel_z:out30_z" = "Distance downstream\nx Outflow",
  "b_distance_m_z"                     = "Distance off mainstem",
  "b_distance_m_z:out30_z"             = "Distance off mainstem\nx Outflow",
  "b_habitat2020Shoal"                 = "**Waterbody Type**\nOpen Shoal\n(ref: Distributary)",
  "b_salinity_z"                       = "Salinity",
  "b_temperature_z"                    = "Temperature")
lab_bf <- sub("Distance ", "Distance\n", skt_labels, fixed = TRUE)
lab_bf <- center_md_lines(lab_bf, family = "Helvetica", size = 8.5)
lab_bf <- gsub("\n", "  \n", lab_bf, fixed = TRUE)
names(lab_bf) <- names(skt_labels)

bf_cols <- c(TPS = "#009E73", EDSM = "#CC79A7")     # "TPS" slot = WY2018-2021, "EDSM" slot = full record
bf_labs <- c(TPS = RUNS$wy$label, EDSM = RUNS$full$label)

all_b  <- unlist(lapply(c(bw_wy$draws, bw_full$draws), function(d) unlist(d)))
xq     <- quantile(all_b, c(0.005, 0.995))
x_lo   <- floor(xq[[1]]); x_hi <- ceiling(xq[[2]])
# Labels sit in two staggered columns right of the slabs (WY2018-2021 first, then the full
# record), as the template staggers TPS / EDSM, so labels of adjacent axes never collide.
# Column widths follow the number of labels the function will draw (same declutter rules).
n_labels <- function(bw, declutter = 0.95, min_weight = 0.01) {
  params <- unique(unlist(lapply(bw$draws, names)))
  max(vapply(params, function(p) {
    has <- names(bw$draws)[vapply(bw$draws, function(d) p %in% names(d), TRUE)]
    w <- sort(bw$w[has], decreasing = TRUE); if (sum(w) <= 0) return(0L)
    w <- w[seq_len(which(cumsum(w / sum(w)) >= declutter)[1])]
    sum(w >= min_weight)
  }, 0L))
}
# 2026-12-06 (E&C single column, 84 mm): labels start at x = ANNOT_START (they may sit over the thin
# slab tails), wider spacing between label lines (ANNOT_GAP, was 0.42; labels overlapped), and the
# full-record block starts BLOCK_SHIFT label lines closer to the WY2018-2021 block.
ANNOT_START <- 1.5
ANNOT_GAP   <- 0.6
BLOCK_SHIFT <- 0.5
# Legend (2026-12-06): straddles the 30-day-outflow axis at the left, where that row has no
# slab (WY2018-2021 swatch above the line, full record below); short two-line labels, narrow
# swatches, text close to them. LEG_NUDGE_ROWS shifts it up (+) / down (-) in axis rows.
# two-line labels need a markdown hard break ("  \n"); marquee renders a bare "\n" as a space
LEG_LABELS     <- c(TPS = "WY2018-  \n2021", EDSM = "WY2002-  \n2023")   # or c("2018-21", "2002-23")
LEG_X          <- 0.02     # legend left edge, panel-normalised
LEG_NUDGE_ROWS <- 0
LEG_KEY_W_MM   <- 2.2      # swatch width (narrow rectangle)
LEG_KEY_H_MM   <- 5.5      # swatch height
LEG_TEXT_GAP_PT <- 2       # gap between swatch and text
# Vertical layout: headroom above the outflow axis holds its tallest labels; extra room below
# the last axis holds its downward labels. Axis spacing = the template's.
ROW_SP   <- 2 * 1.5 + 0.4                       # 2 * band_half + band_gap
PAD_TOP  <- 1.35; PAD_BOT <- 0.95
K_params <- length(intersect(names(skt_labels), unique(unlist(lapply(c(bw_wy$draws, bw_full$draws), names)))))
LEG_NUDGE <- LEG_NUDGE_ROWS / (K_params - 1 + PAD_TOP + PAD_BOT)
wy_annot_x   <- ANNOT_START
full_annot_x <- wy_annot_x + (n_labels(bw_wy) - BLOCK_SHIFT) * ANNOT_GAP + 0.2
x_right      <- full_annot_x + n_labels(bw_full) * ANNOT_GAP
bf <- combined_cluster_butterfly_plot_alt4(
  tps_fit_names = names(bw_wy$w), edsm_fit_names = names(bw_full$w),
  fit_paths = setNames(rep(NA_character_, length(W_LOOKUP)), names(W_LOOKUP)),
  draws_cache = c(bw_wy$draws, bw_full$draws),
  preferred_param_order = names(skt_labels), param_labels = lab_bf,
  survey_colors = bf_cols, survey_labels = LEG_LABELS,
  declutter_threshold = 0.95, min_weight = 0.01,
  x_axis_label = if (RESCALE_TO_FULL) "Posterior beta (per full-record SD)"
                 else "Posterior beta estimate (z-score)",
  x_limits = c(x_lo, x_right),
  slab_scale = 1.5, band_half = 1.5, slab_n = 128L, band_gap = 0.4,
  alpha_range = c(0.12, 0.85), median_tick_len = 0.4,
  outer_pad_frac_top = PAD_TOP, outer_pad_frac_bottom = PAD_BOT,
  legend_on_param = "b_out30_z", legend_x = LEG_X, legend_y_nudge = LEG_NUDGE,
  base_family = "Helvetica", annot_size = 2.85, axis_text_y_size = 8.5,
  axis_text_x_size = 8, axis_title_size = 9, legend_text_size = 8,
  annot_x_gap = ANNOT_GAP, tps_annot_angle = 90, edsm_annot_angle = -90,
  tps_annot_hjust = 0, edsm_annot_hjust = 0,
  tps_annot_x = wy_annot_x, edsm_annot_x = full_annot_x, tps_annot_y = 0.4, edsm_annot_y = 0.35) +
  theme(legend.key.width  = unit(LEG_KEY_W_MM, "mm"), legend.key.height = unit(LEG_KEY_H_MM, "mm"),
        legend.key.spacing.y = unit(0, "mm"),
        legend.text = marquee::element_marquee(size = 8, lineheight = 0.95,
                                               margin = margin(l = LEG_TEXT_GAP_PT, unit = "pt")))
# Same physical axis spacing as the 16-axis, 234 mm TPS/EDSM template (15 gaps + 0.64 + 0.55
# padding + ~1 row of x-axis), scaled to this figure's axes and padding.
mm_per_row <- 234 / (15 + 0.64 + 0.55 + 1)
if (Sys.getenv("SKT_ONLY") != "ce")                                      # SKT_ONLY=ce: CE figures only
save_set(bf, paste0(WY_CFG$stem, "_butterfly_forest_alt4"), 84 / 25.4,   # E&C one column
         mm_per_row * (K_params - 1 + PAD_TOP + PAD_BOT + 1) / 25.4)
if (Sys.getenv("SKT_ONLY") == "butterfly") quit(save = "no")   # quick iteration on figure 1

# =============================================================================
# 2. Conditional effects, one column per record (original units, rug = observed tows)
#
# 2026-12-05 (as the main-text WY2018-2021 TPS/EDSM figure, but each record conditioned on its
# OWN outflow: the question is whether the WY2018-2021 inference holds over the longer record):
#  - non-outflow main effects (Secchi, water-body type, salinity) at the record's 90th-percentile
#    30-day outflow (skt_build_ce_highflow_cache.R); other continuous covariates at record means;
#    the outflow panel and the distance x outflow panels (10/50/90th-percentile levels) unchanged;
#  - solid line + ribbon over the covariate range seen in tows NEAR the conditioning outflow
#    (90th-percentile level: out30 >= CE_HIGH_FRAC x that value; 10th/50th: within +-CE_BAND),
#    dashed + faint ribbon outside it;
#  - rug: those near-high-flow tows black, the rest light grey (outflow panel: plain rug);
#  - y-limits unchanged (CE_SHARED_Y_LIMITS); a water-body bar past the top is truncated with an
#    arrow and its upper bound printed;
#  - "Shoal" -> "Open Shoal" (Terminal Channel would be dropped: no SKT station is one).
#
# 2026-12-08 (as the EDSM appendix; user: "match main text"): both records now use the main-text
# conditioning -- non-outflow main effects at 2,000 cms, distance x outflow panels at
# 200 / 350 / 2,000 cms (skt_build_ce_highflow_cache.R, SKT_CE_MODE=shared ->
# <tag>_ce_shared2000_cache.rds); legend colours and order as the main text (200 first); label
# "Shoal" as the main text. New stems *_shared2000; the q90 figures are left in place.
# =============================================================================
CE_HIGH_FRAC  <- 0.75    # high level: tows with out30 >= 0.75 x the 90th-percentile outflow
CE_BAND       <- 0.25    # 10th/50th levels: tows within +-25%
CE_WIDTH_IN   <- 6.5     # 165.1 mm, as the main-text TPS/EDSM figure
CE_ROW_IN     <- 7.4 / 5 # 188.0 mm for 5 rows (main set); the salinity set adds one row (225 mm cap)
TOP2_EXTRA_IN <- 0.13    # top-two-rows figure: height added so its panels match the 5-row figure
TOP3_EXTRA_IN <- 0.03    # top-three-rows figure (adds distance downstream x outflow), same idea
level_fix     <- c("Terminal" = "Terminal Channel")   # "Shoal" kept, as the main text (2026-12-08)
CE_HIGH_CMS   <- 2000                 # = WY_HIGH_CMS   (scripts/wy2018_2021/wy1821_notebook.R)
CE_LEVELS_CMS <- c(200, 350, 2000)    # = WY_LEVELS_CMS
cms_to_z_of <- function(cms, d) { x <- d$OUT_Moving_Mean_30d * CMS; (cms - mean(x)) / sd(x) }

for (k in names(RUNS)) {
  sh <- read_rds_icloud(file.path(SKT_DIR, RUNS[[k]]$dir, "cache",
                                  paste0(RUNS[[k]]$tag, "_ce_shared2000_cache.rds")))
  stopifnot(sh$mode == "shared", sh$cond_cms == CE_HIGH_CMS, identical(sh$levels_cms, CE_LEVELS_CMS),
            identical(sh$weights, RUNS[[k]]$cache$weights))
  RUNS[[k]]$ce_hf <- sh$ce
  RUNS[[k]]$q_cms <- CE_LEVELS_CMS
}

# tows "at" an outflow level (cms): >= CE_HIGH_FRAC x the top level, else within +-CE_BAND
near_level <- function(d, cms, top) {
  q <- d$OUT_Moving_Mean_30d * CMS
  if (cms >= top - 1e-9) q >= CE_HIGH_FRAC * cms else abs(q - cms) <= CE_BAND * cms
}

# cache list -> brms-style CE list, with support flags (supp__) and a rug attribute
to_brms_ce <- function(ce, run) {
  dat <- run$data; qc <- run$q_cms; top <- max(qc)
  hi_tows <- near_level(dat, top, top)
  out <- lapply(names(ce), function(eff) {
    d <- ce[[eff]]
    base <- data.frame(estimate__ = d$estimate, lower__ = d$lower, upper__ = d$upper)
    if (eff == "habitat2020") {
      lv <- as.character(d$habitat2020)
      keep <- lv != "Terminal" | lv %in% as.character(dat$habitat2020)   # no SKT terminal stations
      lv <- ifelse(lv %in% names(level_fix), level_fix[lv], lv)
      return(cbind(effect1__ = factor(lv[keep], levels = unique(lv[keep])), base[keep, ]))
    }
    xv <- strsplit(eff, ":", fixed = TRUE)[[1]][1]
    x  <- dat[[xv]]
    if (eff == "out30_z") {                                  # outflow panel: unchanged, plain rug
      r <- cbind(effect1__ = d[[eff]], base)
      attr(r, "rug") <- data.frame(x = x, hi = NA)
      return(r)
    }
    if (grepl(":", eff, fixed = TRUE)) {
      lev <- sort(unique(d$level))
      stopifnot(length(lev) == 3L)
      lev_cms <- lev * sd(dat$OUT_Moving_Mean_30d) * CMS + mean(dat$OUT_Moving_Mean_30d) * CMS
      stopifnot(max(abs(lev_cms - qc)) < 1e-6)
      supp <- logical(nrow(d))
      for (i in seq_along(lev)) {
        rg  <- range(x[near_level(dat, qc[i], top)])
        idx <- abs(d$level - lev[i]) < 1e-9
        supp[idx] <- d[[xv]][idx] >= rg[1] & d[[xv]][idx] <= rg[2]
      }
      r <- cbind(effect1__ = d[[xv]],
                 effect2__ = d$level,     # numeric z, as the main text: legend 200 first
                 base, supp__ = supp)
    } else {
      stopifnot(max(abs(d$out30_z - cms_to_z_of(CE_HIGH_CMS, dat))) < 1e-6)   # conditioning applied
      rg <- range(x[hi_tows])
      r  <- cbind(effect1__ = d[[eff]], base, supp__ = d[[eff]] >= rg[1] & d[[eff]] <= rg[2])
    }
    attr(r, "rug") <- data.frame(x = x, hi = hi_tows)
    r
  })
  list(ce = setNames(out, names(ce)),
       pred_names = c("out30_z", "secchi_z", "distance_along_channel_z", "distance_m_z",
                      "habitat2020", "temperature_z", "salinity_z"))
}

# plot_ce_effect override (as scripts/wy2018_2021/07_render_wy1821_figures.R): in-support solid,
# out-of-support dashed/faint, rug from the attribute, categorical bars past the top -> arrow
plot_ce_effect_orig <- plot_ce_effect
plot_ce_effect <- function(effect_data, ...) {
  rug <- attr(effect_data, "rug")
  ylim_top <- list(...)$y_limits[2]
  if (is.factor(effect_data$effect1__)) {
    p <- plot_ce_effect_orig(effect_data, ...)
    if (!is.null(ylim_top) && any(effect_data$upper__ > ylim_top)) {
      over <- effect_data$upper__ > ylim_top
      p$layers[[2]]$data <- effect_data[!over, , drop = FALSE]        # errorbars that fit
      od <- effect_data[over, , drop = FALSE]
      od$top <- ylim_top * 0.995
      od$lab <- sprintf("%.1f", od$upper__)
      p <- p +
        ggplot2::geom_segment(data = od, ggplot2::aes(x = effect1__, xend = effect1__, y = lower__, yend = top),
          inherit.aes = FALSE, linewidth = 0.5,
          arrow = grid::arrow(length = grid::unit(1.6, "mm"), angle = 25, type = "closed")) +
        ggplot2::geom_errorbar(data = od, ggplot2::aes(x = effect1__, ymin = lower__, ymax = lower__),
          inherit.aes = FALSE, width = 0.2) +
        ggplot2::geom_text(data = od, ggplot2::aes(x = effect1__, y = ylim_top * 0.93, label = lab),
          inherit.aes = FALSE, nudge_x = 0.06, hjust = 0, size = 8 / ggplot2::.pt)
    }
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

z_stats_of <- function(d) list(
  out30_z                  = list(mean = mean(d$OUT_Moving_Mean_30d) * CMS, sd = sd(d$OUT_Moving_Mean_30d) * CMS, digits = -1),
  secchi_z                 = list(mean = mean(d$Secchi), sd = sd(d$Secchi), digits = 0),
  distance_along_channel_z = list(mean = mean(d$DistanceAlongChannel), sd = sd(d$DistanceAlongChannel), digits = -3),
  distance_m_z             = list(mean = mean(d$Distance_m), sd = sd(d$Distance_m), digits = -3))

ce_spec <- tribble(
  ~row, ~survey, ~covariate,
  1L, "tps",  "b_out30_z",                    1L, "edsm", "b_out30_z",
  2L, "tps",  "b_secchi_z",                   2L, "edsm", "b_secchi_z",
  3L, "tps",  "b_distance_along_channel_z:out30_z", 3L, "edsm", "b_distance_along_channel_z:out30_z",
  4L, "tps",  "b_distance_m_z:out30_z",       4L, "edsm", "b_distance_m_z:out30_z",
  5L, "tps",  "b_habitat2020",                5L, "edsm", "b_habitat2020")
ce_x_labels <- c(
  "b_out30_z"                  = "30-day outflow (cms)",
  "b_secchi_z"                 = "Secchi depth (cm)",
  "b_distance_along_channel_z" = "Distance downstream (m)",
  "b_distance_m_z"             = "Distance off mainstem (m)",
  "b_habitat2020"              = "Water Body Type")

# support report: tows near each conditioning level, and how much of each curve is dashed
for (k in names(RUNS)) {
  r <- RUNS[[k]]; top <- max(r$q_cms)
  for (i in 1:3) {
    n <- near_level(r$data, r$q_cms[i], top)
    cat(sprintf("%s level %s cms (%s): %d tows near it, %d with catch, %d fish <75 mm, WY %s\n",
                r$label, format(round(r$q_cms[i]), big.mark = ","),
                if (i == 3) sprintf(">= %s", format(round(CE_HIGH_FRAC * top), big.mark = ",")) else "+-25%",
                sum(n), sum(r$data$n_l_75[n] > 0), sum(r$data$n_l_75[n]),
                paste(sort(unique(r$data$water_year[n & r$data$n_l_75 > 0])), collapse = ",")))
  }
}

for (set in c("main", "appendix")) {
  ce_wy   <- to_brms_ce(RUNS$wy$ce_hf[[set]],   RUNS$wy)
  ce_full <- to_brms_ce(RUNS$full$ce_hf[[set]], RUNS$full)
  spec <- if (set == "main") ce_spec else bind_rows(ce_spec, tribble(
    ~row, ~survey, ~covariate, 6L, "tps", "b_salinity_z", 6L, "edsm", "b_salinity_z"))
  for (k in c("wy", "full")) {
    cl <- if (k == "wy") ce_wy$ce else ce_full$ce
    for (eff in intersect(c("secchi_z", "distance_along_channel_z:out30_z", "distance_m_z:out30_z",
                            if (set == "appendix") "salinity_z"), names(cl))) {
      d <- cl[[eff]]
      by <- if ("effect2__" %in% names(d)) d$effect2__ else rep("main", nrow(d))
      fr <- tapply(!d$supp__, by, mean)
      cat(sprintf("[%s] %s %s: dashed share of grid %s\n", set, RUNS[[k]]$label, eff,
                  paste(sprintf("%.0f%%", 100 * fr), collapse = " / ")))
    }
  }
  zs_wy <- z_stats_of(RUNS$wy$data); zs_full <- z_stats_of(RUNS$full$data)
  xl <- ce_x_labels
  if (set == "appendix") {
    zs_wy$salinity_z   <- list(mean = mean(RUNS$wy$data$Salinity),   sd = sd(RUNS$wy$data$Salinity),   digits = 0)
    zs_full$salinity_z <- list(mean = mean(RUNS$full$data$Salinity), sd = sd(RUNS$full$data$Salinity), digits = 0)
    xl <- c(xl, "b_salinity_z" = "Salinity (PSU)")
  }
  ce_args <- list(
    tps_result = ce_wy, edsm_result = ce_full,
    # same axis grouping as the TPS/EDSM figure; limits CE_SHARED_Y_LIMITS (0-15 / 0-5, defined
    # in the notebook's ccep-cached chunk); taller than the main-text and EDSM appendix figures
    # (0-6 / 0-2) because SKT predicted CPUE is ~5-6x EDSM's
    wide_y_params = "b_out30_z",
    narrow_y_params = NULL,
    y_limits_wide = CE_SHARED_Y_LIMITS$wide, y_limits_narrow = CE_SHARED_Y_LIMITS$narrow,
    param_labels = xl,
    y_axis_label = "Predicted CPUE (catch per 10,000 m³)",
    tps_title = paste("SKT", RUNS$wy$label), edsm_title = paste("SKT", RUNS$full$label),
    show_facet_subtitles = FALSE, legend_position = "right",
    tps_z_stats = zs_wy, edsm_z_stats = zs_full, facet_spec = spec,
    tps_rug_data = NULL, edsm_rug_data = NULL)      # rug drawn by the plot_ce_effect override
  ce_fig <- do.call(combined_cond_effects_plot_cached, ce_args)
  n_rows <- length(unique(spec$row))
  # 2026-12-08 (user): main set, top two rows only (outflow + Secchi), same width and panel size
  if (set == "main") {
    top2 <- ce_args; top2$facet_spec <- filter(spec, row <= 2)
    top2$y_axis_label <- "Predicted CPUE (per 10,000 m³)"   # full label is longer than the figure is tall
    save_set(do.call(combined_cond_effects_plot_cached, top2),
             paste0(WY_CFG$stem, "_conditional_effects_origscale_shared2000_top2"),
             CE_WIDTH_IN, CE_ROW_IN * 2 + TOP2_EXTRA_IN)
    # 2026-12-09 (user): same, plus the distance downstream x outflow row (three rows)
    top3 <- ce_args; top3$facet_spec <- filter(spec, row <= 3)   # full y label fits at 3 rows
    save_set(do.call(combined_cond_effects_plot_cached, top3),
             paste0(WY_CFG$stem, "_conditional_effects_origscale_shared2000_top3"),
             CE_WIDTH_IN, CE_ROW_IN * 3 + TOP3_EXTRA_IN)
  }
  save_set(ce_fig, paste0(if (set == "main") "" else "sal_", WY_CFG$stem, "_conditional_effects_origscale_shared2000"),
           CE_WIDTH_IN, min(CE_ROW_IN * n_rows, 225 / 25.4))   # PNAS max height 22.5 cm
}
plot_ce_effect <- plot_ce_effect_orig
if (Sys.getenv("SKT_ONLY") == "ce") { cat("DONE (CE only)\n"); quit(save = "no") }

# =============================================================================
# 3. Model comparison, one figure per record and model set (template: *_lines style)
# =============================================================================
COV_LABELS <- c(COV_LABELS, salinity_z = "Salinity", temperature_z = "Temp.")
COV_ORDER  <- c(COV_ORDER, "Salinity", "Temp.")
assemble_skt <- function(cmp) {
  comp  <- tibble(fit = cmp$fit, elpd_diff = cmp$elpd_diff, se_diff = cmp$se_diff,
                  elpd = cmp$elpd_loo, se_elpd = cmp$se_elpd_loo)
  w     <- setNames(cmp$stacking_weight, cmp$fit)
  cores <- setNames(ifelse(is.na(cmp$fixef) | !nzchar(cmp$fixef), "1", cmp$fixef), cmp$fit)
  covs  <- build_cov_matrix(cores)
  df <- comp %>%
    mutate(weight = w[fit], model_num = as.integer(str_extract(fit, "\\d+$"))) %>%
    left_join(covs, by = "fit") %>%
    arrange(elpd_diff) %>%
    mutate(ylab = factor(model_num, levels = model_num))
  list(df = df, cov_cols = intersect(COV_ORDER, names(df)))
}
for (k in names(RUNS)) for (set in c("main", "appendix")) {
  g <- assemble_skt(RUNS[[k]]$cmp[[set]])
  ttl <- sprintf("SKT %s catch model comparison%s", RUNS[[k]]$label,
                 if (set == "appendix") " (salinity models included)" else "")
  fig <- make_comparison_figure(g, title = ttl, criterion_lab = "PSIS-LOO",
                                cell_aspect = 1.40, v_border = 0.06, style = "lines")
  stem <- sprintf("%smodel_comparison_%s_loo_lines", if (set == "appendix") "sal_" else "", RUNS[[k]]$tag)
  save_figure(fig, paste0(stem, ".png"), n_rows = nrow(g$df), n_cov = length(g$cov_cols))
  # PNG preview at the same size as save_figure() (the supplement .docx cannot embed TIFF)
  ggsave(file.path(PREVIEW, paste0(stem, "_preview.png")), fig, device = "png", dpi = 200, bg = "white",
         width  = PANEL_FOREST_IN + PANEL_WEIGHT_IN + PANEL_CELL_IN * length(g$cov_cols) + PANEL_DECOR_IN,
         height = 1.9 + 0.30 * nrow(g$df))
}

# =============================================================================
# 4. Secchi depth (water clarity) conditional effect, the two records side by side,
#    Estuaries & Coasts: 174 mm (two-column) wide, Helvetica, lettering >= 8 pt, 600 dpi
# =============================================================================
EC_PT <- 8
secchi_panel <- function(run, ylim) {
  d <- run$cache$ce$main$secchi_z
  ggplot(d, aes(x_orig, estimate)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2) +
    geom_line(linewidth = 0.6) +
    geom_rug(data = run$data, aes(x = Secchi), inherit.aes = FALSE, sides = "b",
             alpha = 0.3, linewidth = 0.25, length = unit(0.03, "npc")) +
    coord_cartesian(ylim = ylim) +
    labs(title = paste("SKT", run$label), x = "Secchi depth (cm)", y = NULL) +
    theme_minimal(base_size = EC_PT, base_family = "Helvetica") +
    theme(plot.title = element_text(size = EC_PT + 1, face = "bold", hjust = 0.5),
          axis.text = element_text(size = EC_PT), axis.title = element_text(size = EC_PT + 1),
          panel.grid.minor = element_blank())
}
ylim_s <- c(0, max(RUNS$wy$cache$ce$main$secchi_z$upper, RUNS$full$cache$ce$main$secchi_z$upper))
p_secchi <- (secchi_panel(RUNS$wy, ylim_s) | secchi_panel(RUNS$full, ylim_s))
y_grob <- grid::textGrob("Predicted CPUE (catch per 10,000 m³)", rot = 90,
                         gp = grid::gpar(fontsize = EC_PT + 1, fontfamily = "Helvetica"))
p_secchi <- wrap_elements(y_grob) + p_secchi + plot_layout(widths = c(0.04, 0.96))
save_set(p_secchi, paste0("skt_secchi_conditional_effects_EC", WY_CFG$secchi), 174 / 25.4, 75 / 25.4)

cat("DONE\n")
