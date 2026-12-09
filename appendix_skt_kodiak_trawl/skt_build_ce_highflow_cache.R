# =============================================================================
# skt_build_ce_highflow_cache.R  (2026-12-05)
# -----------------------------------------------------------------------------
# Re-streams the SKT ensemble conditional effects for the comparison figure
# (skt_comparison_figures.R, section 2) with the non-outflow main effects (Secchi,
# temperature, salinity, water-body type) conditioned at THAT record's 90th-percentile
# 30-day outflow instead of at its mean. Each record is conditioned on its OWN outflow
# distribution: the question is whether the WY2018-2021 covariate inference holds when the
# year set expands, not a match to TPS/EDSM. Everything else is as in the record's figure
# cache (skt_full_record_appendix.Rmd, chunk cache-fns): same fits, stacking weights,
# grids, station-marginal epred, 5/95% bands, catch per 10,000 m3. The outflow panel and the
# distance x outflow panels (10/50/90th-percentile levels) do not change and are copied from
# the figure cache.
#
# Writes <run>/cache/<tag>_ce_highflow_cache.rds (refuses to overwrite). Needs the fit .rds
# files, so it runs in the working project only (the submission repo carries the caches).
#
#   caffeinate -ims Rscript skt_analysis/skt_build_ce_highflow_cache.R
#
# SKT_CE_MODE=shared (2026-12-08, as the EDSM appendix; user: "match main text"): writes
# <run>/cache/<tag>_ce_shared2000_cache.rds instead, with the main-text WY2018-2021 TPS/EDSM
# conditioning shared by both records -- non-outflow main effects at 2,000 cms and the
# distance x outflow panels at 200 / 350 / 2,000 cms (WY_HIGH_CMS / WY_LEVELS_CMS in
# scripts/wy2018_2021/wy1821_notebook.R). The outflow panel is copied from the figure cache.
#   SKT_CE_MODE=shared caffeinate -ims Rscript skt_analysis/skt_build_ce_highflow_cache.R
# =============================================================================

suppressMessages({ library(dplyr); library(tibble); library(brms); library(posterior) })

IS_PNAS <- file.exists("05_figures/main_text_ensemble_figures.Rmd")
SKT_DIR <- if (IS_PNAS) "appendix_skt_kodiak_trawl" else "skt_analysis"
RMD     <- if (IS_PNAS) file.path(SKT_DIR, "skt_full_record_appendix.Rmd") else "skt_full_record_appendix.Rmd"
RESPONSE   <- "n_l_75"
CFS_TO_CMS <- 0.0283168
HIGH_PROB  <- 0.9                      # conditioning outflow = this percentile of the record
COND_EFFECTS <- c("secchi_z", "temperature_z", "salinity_z", "habitat2020")
MODE <- Sys.getenv("SKT_CE_MODE", "q90")
SHARED_HIGH_CMS   <- 2000                 # = WY_HIGH_CMS
SHARED_LEVELS_CMS <- c(200, 350, 2000)    # = WY_LEVELS_CMS
INT_EFFECTS <- c("distance_along_channel_z:out30_z", "distance_m_z:out30_z")
cms_to_z <- function(cms, d) { x <- d$OUT_Moving_Mean_30d; (cms / CFS_TO_CMS - mean(x)) / sd(x) }

# the notebook's cache functions (grids, z back-transform, marginal epred), evaluated verbatim
ln <- readLines(RMD, warn = FALSE)
st <- grep("^```\\{r cache-fns", ln); stopifnot(length(st) == 1)
en <- grep("^```\\s*$", ln); en <- en[en > st][1]
eval(parse(text = ln[(st + 1):(en - 1)]), envir = globalenv())

read_rds_icloud <- function(p) {
  for (i in 1:6) {
    r <- try(readRDS(p), silent = TRUE)
    if (!inherits(r, "try-error")) return(r)
    system2("brctl", c("download", shQuote(p))); Sys.sleep(15)
  }
  stop("cannot read ", p)
}

RUNS <- list(
  wy2018_2021 = list(dir = "wy2018_2021_db", tag = "skt_wy1821db"),
  full        = list(dir = "full_record",    tag = "skt_full"))

for (k in names(RUNS)) {
  r   <- RUNS[[k]]
  out <- file.path(SKT_DIR, r$dir, "cache", paste0(r$tag, if (MODE == "shared") "_ce_shared2000_cache.rds"
                                                     else "_ce_highflow_cache.rds"))
  if (file.exists(out)) { message(out, " exists -- skipped (refusing to overwrite)"); next }
  base <- read_rds_icloud(file.path(SKT_DIR, r$dir, "cache", paste0(r$tag, "_figure_cache.rds")))
  skt_dat <- read.csv(file.path(SKT_DIR, r$dir, "data", paste0(r$tag, "_tow_model_data.csv")))
  skt_dat$habitat2020 <- factor(skt_dat$habitat2020)
  stopifnot(identical(levels(skt_dat$habitat2020), levels(base$ce$main$habitat2020$habitat2020)))
  assign("skt_dat", skt_dat, envir = globalenv())    # default `data` of the notebook functions

  if (MODE == "shared") {
    stopifnot(max(abs(cms_to_z(skt_dat$OUT_Moving_Mean_30d * CFS_TO_CMS, skt_dat) - skt_dat$out30_z)) < 1e-8)
    z_high <- cms_to_z(SHARED_HIGH_CMS, skt_dat); cms_high <- SHARED_HIGH_CMS
    z_lev  <- cms_to_z(SHARED_LEVELS_CMS, skt_dat)
    message(sprintf("%s: out30_z at %s cms = %s", k, paste(SHARED_LEVELS_CMS, collapse = "/"),
                    paste(round(z_lev, 3), collapse = "/")))
  } else {
  z_high   <- unname(quantile(skt_dat$out30_z, HIGH_PROB))
  cms_high <- unname(quantile(skt_dat$OUT_Moving_Mean_30d, HIGH_PROB)) * CFS_TO_CMS
  # the interaction panels' top level is the same percentile (same quantile type)
  lv_int <- sort(unique(base$ce$main[["distance_m_z:out30_z"]]$level))
  stopifnot(abs(max(lv_int) - z_high) < 1e-9)
  message(sprintf("%s: conditioning outflow = %.1f cms (out30_z %.3f)", k, cms_high, z_high))
  }

  grids <- setNames(lapply(COND_EFFECTS, function(e) {
    g <- build_effect_grid(e, skt_dat); g$out30_z <- z_high; g }), COND_EFFECTS)
  if (MODE == "shared") {
    grids <- c(grids, setNames(lapply(INT_EFFECTS, function(e) {
      g <- build_effect_grid(e, skt_dat); n <- nrow(g) / 3
      g$out30_z <- rep(z_lev, each = n); g$level <- rep(z_lev, each = n); g }), INT_EFFECTS))
  }
  EFFS <- names(grids)

  weights <- base$weights
  acc <- setNames(vector("list", length(weights)), names(weights))
  for (nm in unique(unlist(lapply(weights, function(w) names(w)[w > 0])))) {
    fit <- read_rds_icloud(file.path(SKT_DIR, r$dir, "fits", paste0(nm, ".rds")))
    for (set in names(weights)) {
      w <- weights[[set]][nm]
      if (is.na(w) || w <= 0) next
      for (eff in EFFS) {
        pr <- w * epred_marginal(fit, grids[[eff]])
        acc[[set]][[eff]] <- if (is.null(acc[[set]][[eff]])) pr else acc[[set]][[eff]] + pr
      }
    }
    rm(fit); gc(verbose = FALSE); message("  ", nm)
  }
  ce <- base$ce
  for (set in names(acc)) for (eff in EFFS) {
    m <- acc[[set]][[eff]]; g <- grids[[eff]]
    g$estimate <- apply(m, 2, median)
    g$lower <- apply(m, 2, quantile, 0.05); g$upper <- apply(m, 2, quantile, 0.95)
    g$effect <- eff
    ce[[set]][[eff]] <- g
  }
  saveRDS(list(ce = ce, weights = weights, cond_out30_z = z_high, cond_cms = cms_high,
               cond_prob = if (MODE == "shared") NA else HIGH_PROB, cond_effects = EFFS,
               levels_cms = if (MODE == "shared") SHARED_LEVELS_CMS, mode = MODE, built = Sys.time(),
               base_cache_built = base$built, volume_ref = VOLUME_REF), out)
  message("wrote ", out)
}
