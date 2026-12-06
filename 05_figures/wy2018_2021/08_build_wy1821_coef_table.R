# =============================================================================
# 08_build_wy1821_coef_table.R
# -----------------------------------------------------------------------------
# Coefficient table for the stack-weighted WY2018-2021 catch ensembles (TPS, EDSM, SKT):
# one row per model with stacking weight >= MIN_WEIGHT (the forest plot's min_weight),
# rows sorted by weight within survey. Cells = posterior median [90% CrI] (5th-95th
# percentiles, the interval in the conditional-effects figures); "—" = term not in the model.
# Each row also carries the intercept, the NB shape, the station random-intercept SD and
# the water-year-day smooth SD, and the model's ELPD (+/- SE) from the criterion its
# weights came from (TPS, SKT: PSIS-LOO; EDSM: 5-fold cross-validation grouped by station).
#
# Fits are streamed one at a time; weights are read from (or, for TPS, recomputed exactly
# as the figure code does from) the figure caches. Takes ~1-2 min.
#
#   Rscript 05_figures/wy2018_2021/08_build_wy1821_coef_table.R
#
# Writes output_figs/table_stacked_model_coefficients_wy1821.csv (UTF-8 with BOM, opens
# cleanly in Excel) and, via 08b_coef_table_docx.R, the per-survey Word tables X.a-X.c
# (.docx). Caption/footnotes: output_figs_wy2018_2021/figure_captions.txt in the working repo.
# =============================================================================

suppressPackageStartupMessages({library(brms); library(posterior); library(loo)})

MIN_WEIGHT <- 0.01                 # same cutoff as the butterfly forest plot
PROBS      <- c(0.05, 0.95)        # 90% CrI, as in the conditional-effects figures
VOLUME_REF <- 10000                # intercept reported per 10,000 m3, as in the CE figures
OUT        <- "output_figs/table_stacked_model_coefficients_wy1821.csv"
DASH       <- "—"

figc <- readRDS("cache_wy2018_2021/fast_figure_cache_kfold_wy1821_per10k.rds")
sktc <- readRDS("appendix_skt_kodiak_trawl/wy2018_2021_db/cache/skt_wy1821db_figure_cache.rds")

## --- weights + ELPD per survey ----------------------------------------------
tps_crit <- figc$tps_criteria_cache                          # names fit_tps_catch0..13
tps_w    <- setNames(as.numeric(loo::loo_model_weights(tps_crit, method = "stacking")),
                     names(tps_crit))
edsm_crit <- readRDS("fits_edsm_wy2018_2021/kfold5_station_criteria_bundle.rds")
edsm_w    <- figc$meta$edsm_weights                          # names fit_edsm_catch0..21
skt_w     <- sktc$weights$main                               # names fit_skt_N (main set)

est <- function(k) { e <- k$estimates; e[grepl("^elpd", rownames(e)), ] }

surveys <- list(
  TPS  = list(w = tps_w, num = function(nm) sub("fit_tps_catch", "", nm),
              path = function(n) sprintf("fits_tps_wq_Vfix/fit_tps_wq%s.rds", n),
              crit = function(nm, n) tps_crit[[nm]], criterion = "PSIS-LOO"),
  EDSM = list(w = edsm_w, num = function(nm) sub("fit_edsm_catch", "", nm),
              path = function(n) sprintf("fits_edsm_wy2018_2021/fit_edsm_%s.rds", n),
              crit = function(nm, n) edsm_crit[[paste0("fit_edsm_", n)]],
              criterion = "5-fold CV by station"),
  SKT  = list(w = skt_w, num = function(nm) sub("fit_skt_", "", nm),
              path = function(n) sprintf("appendix_skt_kodiak_trawl/wy2018_2021_db/fits/fit_skt_%s.rds", n),
              crit = function(nm, n) readRDS(sprintf("appendix_skt_kodiak_trawl/wy2018_2021_db/fits/loo_skt_%s.rds", n)),
              criterion = "PSIS-LOO"))

## --- display names ------------------------------------------------------------
# interaction terms are normalised to "out30_z:<other>" so TPS/EDSM and SKT share a column
norm_term <- function(v) {
  v <- sub("^b_", "", v)
  ifelse(grepl(":", v), vapply(strsplit(v, ":"), function(p) paste(c(p[p == "out30_z"], sort(p[p != "out30_z"])),
                                                                  collapse = ":"), ""), v)
}
lab_main <- c(
  out30_z = "30-day outflow", distance_along_channel_z = "Distance downstream",
  distance_m_z = "Distance off mainstem", secchi_z = "Secchi depth",
  chlorophyll_z = "Chlorophyll-a", dox_z = "Dissolved oxygen", ph_z = "pH",
  "out30_z:distance_along_channel_z" = "30-day outflow × Distance downstream",
  "out30_z:distance_m_z" = "30-day outflow × Distance off mainstem",
  Edge_TypeEarthenLevee = "Edge: Earthen Levee", Edge_TypeEmergentVegitation = "Edge: Emergent Vegetation",
  Edge_TypeNaturalEdge = "Edge: Natural Edge", Edge_TypeOpenShoal = "Edge: Open Shoal",
  habitat2020Shoal = "Water body: Shoal", habitat2020Terminal = "Water body: Terminal Channel")

fmt_cell <- function(x) {
  q <- quantile(x, c(0.5, PROBS), names = FALSE)
  s <- sprintf("%.2f [%.2f, %.2f]", q[1], q[2], q[3])
  gsub("(^|[^0-9])-(0\\.00)(?![0-9])", "\\1\\2", s, perl = TRUE)   # no "-0.00"
}

## --- stream the kept fits ----------------------------------------------------
rows <- list(); refs <- list()
for (sv in names(surveys)) {
  S <- surveys[[sv]]
  keep <- sort(S$w[S$w >= MIN_WEIGHT], decreasing = TRUE)
  for (nm in names(keep)) {
    n   <- S$num(nm)
    fit <- readRDS(S$path(n))
    d   <- as_draws_df(fit)
    vb  <- grep("^b_", variables(fit), value = TRUE)
    vb  <- setdiff(vb, "b_Intercept")
    e   <- est(S$crit(nm, n))
    r <- list(Survey = sv, Model = n, `Stacking weight` = sprintf("%.3f", keep[[nm]]),
              `ELPD (± SE)` = sprintf("%.1f ± %.1f", e[["Estimate"]], e[["SE"]]),
              `ELPD criterion` = S$criterion,
              `Intercept (log catch per 10,000 m³)` = fmt_cell(d$b_Intercept + log(VOLUME_REF)))
    for (v in vb) r[[norm_term(v)]] <- fmt_cell(d[[v]])
    r[["NB shape"]] <- fmt_cell(d$shape)
    r[["SD station intercept"]] <- if ("sd_StationCode__Intercept" %in% names(d))
      fmt_cell(d$sd_StationCode__Intercept) else DASH
    sds <- grep("^sds_", names(d), value = TRUE)
    r[["SD water-year-day smooth"]] <- if (length(sds) == 1) fmt_cell(d[[sds]]) else DASH
    rows[[length(rows) + 1L]] <- r
    # reference levels of factor covariates, for the footnote
    for (fv in intersect(c("Edge_Type", "habitat2020"), names(fit$data)))
      refs[[paste(sv, fv)]] <- levels(factor(fit$data[[fv]]))[1]
    cat(sprintf("%-4s model %-2s weight %.3f  %d slopes\n", sv, n, keep[[nm]], length(vb)))
    rm(fit, d); gc(verbose = FALSE)
  }
  cat(sprintf("%s: dropped %d models with weight < %.2f (summed weight %.4f)\n", sv,
              sum(S$w < MIN_WEIGHT), MIN_WEIGHT, sum(S$w[S$w < MIN_WEIGHT])))
}

## --- assemble: fixed column order, "—" for absent terms --------------------------
lead  <- c("Survey", "Model", "Stacking weight", "ELPD (± SE)", "ELPD criterion",
           "Intercept (log catch per 10,000 m³)")
tail_ <- c("NB shape", "SD station intercept", "SD water-year-day smooth")
terms <- unique(unlist(lapply(rows, names)))
terms <- setdiff(terms, c(lead, tail_))
unk   <- setdiff(terms, names(lab_main))
if (length(unk)) stop("no display label for: ", paste(unk, collapse = ", "))
terms <- names(lab_main)[names(lab_main) %in% terms]          # label-list order
tab <- do.call(rbind, lapply(rows, function(r) {
  vals <- vapply(c(lead, terms, tail_), function(k) if (is.null(r[[k]])) DASH else as.character(r[[k]]), "")
  as.data.frame(as.list(vals), check.names = FALSE)
}))
names(tab)[match(terms, names(tab))] <- lab_main[terms]
readr::write_excel_csv(tab, OUT)
cat("\nreference levels:\n"); print(unlist(refs))
cat("wrote", OUT, "(", nrow(tab), "rows x", ncol(tab), "cols )\n")

## --- Word version: Tables X.a-X.c, one per survey, transposed --------------------------
source("05_figures/wy2018_2021/08b_coef_table_docx.R")
