# =============================================================================
# 02_run_edsm_wy1821_fits.R
# -----------------------------------------------------------------------------
# EDSM catch models refit on WY2018-2021 only (the TPS years), into a NEW folder,
# fits_edsm_wy2018_2021/. Nothing in fits_edsm_countfix/ (WY2017-2021) is written.
#
# Study season: each water year runs 1 Dec of the preceding calendar year to 30 Jun
# (the Dec-Jun filter is already applied in the v7.4 model frames; Kodiak has no
# Apr-May tows). WY2018-2021 = Dec 2017 - Jun 2021.
#
# Same model spec as 02_edsm_catch_models/edsm_catch_kfold_models.Rmd (formulas,
# priors, iter 3000 / warmup 2000, 4 chains, max_treedepth 12, adapt_delta 0.99,
# save_pars(all = FALSE), grouped 5-fold CV by station). Differences:
#   * rows: water_year %in% 2018:2021 of the corrected v7.4 frames (3,637 tows)
#   * every *_z covariate is re-standardised on THIS subset (mean 0, SD 1), as each
#     survey frame is standardised on its own rows (TPS on its 818 / 838 tows)
#   * folds: the cached station fold vector, subset to these rows (station -> fold
#     mapping unchanged)
#   * fit 27 (water-year factor diagnostic) is not defined here
#
# Usage (from the repo root)
#   EDSM_TAG=_A EDSM_FITS=0:10  EDSM_KFOLD_WORKERS=1 nohup Rscript 02_edsm_catch_models/wy2018_2021/02_run_edsm_wy1821_fits.R &
#   EDSM_TAG=_B EDSM_FITS=11:21 EDSM_KFOLD_WORKERS=1 nohup Rscript 02_edsm_catch_models/wy2018_2021/02_run_edsm_wy1821_fits.R &
#   EDSM_FITS="22:26" ...   appendix (salinity / temperature)
#   EDSM_DRYRUN=1 ...       build the data, list the work, fit nothing
# Resumable: a fit whose .rds is readable is skipped. Wait for the "COMPLETE" log
# line -- saveRDS creates the file at the START of its write.
# =============================================================================

suppressMessages({library(brms); library(dplyr); library(readr); library(future)})

options(future.globals.maxSize = 4 * 1024^3)
KFOLD_WORKERS <- as.integer(Sys.getenv("EDSM_KFOLD_WORKERS", "1"))
if (KFOLD_WORKERS >= 2L) plan(multisession, workers = KFOLD_WORKERS) else plan(sequential)

YEARS    <- 2018:2021
OUT_DIR  <- "fits_edsm_wy2018_2021"
DATA_DIR <- file.path(OUT_DIR, "data")
dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)
TAG   <- Sys.getenv("EDSM_TAG", "")
LOG   <- file.path(OUT_DIR, sprintf("run_log%s.txt", TAG))
PRINT <- file.path(OUT_DIR, sprintf("edsm_fits_wy1821_output%s.txt", TAG))

say <- function(...) {
  msg <- sprintf(...)
  message(msg)
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ", msg, "\n", sep = "", file = LOG, append = TRUE)
}

# --- which fits -------------------------------------------------------------
spec <- Sys.getenv("EDSM_FITS", "0:21")
nums <- if (grepl(":", spec)) {
  p <- as.integer(strsplit(spec, ":")[[1]]); seq(p[1], p[2])
} else as.integer(strsplit(spec, ",")[[1]])

# --- data -------------------------------------------------------------------
NONA   <- "data/tow_12_6_edsm_wq_nona_v7.4.csv"
SALFIX <- "data/tow_12_6_edsm_wq_salfix_v7.4.csv"
d_nona   <- read_csv(NONA,   show_col_types = FALSE) %>% select(-any_of("...1"))
d_salfix <- read_csv(SALFIX, show_col_types = FALSE) %>% select(-any_of("...1"))
stopifnot(nrow(d_nona) == 4241, nrow(d_salfix) == 4241,
          identical(d_nona$StationCode, d_salfix$StationCode),
          identical(d_nona$n_l_75, d_salfix$n_l_75), sum(d_nona$n_l_75) == 343)

folds_all <- readRDS("fits_edsm_countfix/kfold5_station_folds.rds")
stopifnot(length(folds_all) == nrow(d_nona))

keep <- d_nona$water_year %in% YEARS
stopifnot(identical(keep, d_salfix$water_year %in% YEARS))

# z-score source columns (verified 2026-12-03: scale(raw) reproduces every existing *_z
# column of both v7.4 frames to < 1e-13)
Z_SRC <- c(distance_m_z = "Distance_m", distance_along_channel_z = "DistanceAlongChannel",
           out30_z = "OUT_Moving_Mean_30d", secchi_z = "Secchi", dox_z = "Dissolved_Oxygen",
           salinity_z = "Salinity", temperature_z = "Temperature")
restandardise <- function(d) {
  d <- d[keep, , drop = FALSE] %>%
    select(-starts_with("total_natural_spawners"))       # never used (hard rule)
  for (z in intersect(names(Z_SRC), names(d))) d[[z]] <- as.vector(scale(d[[Z_SRC[[z]]]]))
  d
}
d_nona   <- restandardise(d_nona)
d_salfix <- restandardise(d_salfix)
folds    <- folds_all[keep]
stopifnot(nrow(d_nona) == 3637, sum(d_nona$n_l_75) == 84,
          all(tapply(folds, d_nona$StationCode, function(x) length(unique(x))) == 1),
          length(unique(folds)) == 5)

write_csv(d_nona,   file.path(DATA_DIR, "tow_12_6_edsm_wq_nona_v7.4_wy2018_2021.csv"))
write_csv(d_salfix, file.path(DATA_DIR, "tow_12_6_edsm_wq_salfix_v7.4_wy2018_2021.csv"))
saveRDS(folds, file.path(OUT_DIR, "kfold5_station_folds_wy2018_2021.rds"))
z_tab <- bind_rows(lapply(names(Z_SRC), function(z) {
  x <- d_salfix[[Z_SRC[[z]]]]; tibble(z = z, source = Z_SRC[[z]], mean = mean(x), sd = sd(x))
}))
write_csv(z_tab, file.path(DATA_DIR, "z_standardisation_wy2018_2021.csv"))
say("data: %d tows, %d stations, %d fish < 75 mm, %d positive tows; folds %s",
    nrow(d_nona), n_distinct(d_nona$StationCode), sum(d_nona$n_l_75), sum(d_nona$n_l_75 > 0),
    paste(table(folds), collapse = "/"))

catch_priors <- c(prior(normal(0, 2.5),   class = "b"),
                  prior(gamma(2, 0.1),   class = "shape"),
                  prior(normal(-5.5, 2), class = "Intercept"),
                  prior(normal(20, 5),   class = "sds"))

fit_defs <- tibble::tribble(~num, ~fixef,
 0L,"", 1L,"out30_z", 2L,"out30_z + distance_along_channel_z", 3L,"out30_z + distance_m_z",
 4L,"out30_z + distance_along_channel_z + distance_m_z", 5L,"out30_z * distance_along_channel_z",
 6L,"out30_z * distance_m_z", 7L,"out30_z * distance_along_channel_z + distance_m_z",
 8L,"out30_z * distance_m_z + distance_along_channel_z",
 9L,"out30_z * (distance_m_z + distance_along_channel_z)",
 10L,"out30_z * (distance_m_z + distance_along_channel_z) + secchi_z",
 11L,"out30_z * (distance_m_z + distance_along_channel_z) + habitat2020 + secchi_z",
 12L,"out30_z * (distance_m_z + distance_along_channel_z) + habitat2020 + dox_z",
 13L,"out30_z * (distance_m_z + distance_along_channel_z) + habitat2020 + secchi_z + dox_z",
 14L,"out30_z * (distance_m_z + distance_along_channel_z) + habitat2020",
 15L,"out30_z * (distance_m_z + distance_along_channel_z) + dox_z",
 16L,"out30_z * (distance_m_z + distance_along_channel_z) + secchi_z + dox_z",
 17L,"out30_z + secchi_z", 18L,"out30_z + distance_m_z + secchi_z",
 19L,"out30_z + distance_along_channel_z + secchi_z", 20L,"out30_z * distance_m_z + secchi_z",
 21L,"out30_z * distance_along_channel_z + secchi_z",
 22L,"out30_z * (distance_m_z + distance_along_channel_z) + salinity_z",
 23L,"out30_z * (distance_m_z + distance_along_channel_z) + temperature_z",
 24L,"out30_z + distance_along_channel_z + secchi_z + salinity_z",
 25L,"out30_z * distance_along_channel_z + secchi_z + salinity_z",
 26L,"out30_z * (distance_m_z + distance_along_channel_z) + secchi_z + salinity_z")

unknown <- setdiff(nums, fit_defs$num)
if (length(unknown)) stop("no definition for fit(s): ", paste(unknown, collapse = ", "))

build_formula <- function(fixef) {
  rhs <- c(fixef, "s(water_year_day)", "offset(log(Volume))", "(1|StationCode)")
  rhs <- rhs[nzchar(trimws(rhs))]
  as.formula(paste("n_l_75 ~", paste(rhs, collapse = " + ")))
}

is_done <- function(num) {
  f <- file.path(OUT_DIR, sprintf("fit_edsm_%d.rds", num))
  if (!file.exists(f)) return(FALSE)
  ok <- !inherits(try(suppressWarnings(readRDS(f)), silent = TRUE), "try-error")
  if (!ok) {
    bad <- paste0(f, ".corrupt"); file.rename(f, bad)
    say("WARNING: %s was unreadable; moved to %s and queued for refit", basename(f), basename(bad))
  }
  gc(); ok
}
todo <- nums[!vapply(nums, is_done, logical(1))]
skip <- setdiff(nums, todo)
say("requested: %s", paste(nums, collapse = ","))
if (length(skip)) say("already present, skipping: %s", paste(skip, collapse = ","))
say("to fit (%d): %s", length(todo), paste(todo, collapse = ","))
if (nzchar(Sys.getenv("EDSM_DRYRUN"))) { say("dry run -- stopping"); quit(save = "no") }

options(mc.cores = 4)
say("future plan: %s | fold-workers: %d", class(plan())[1], KFOLD_WORKERS)
t_all <- Sys.time()
for (num in todo) {
  fixef <- fit_defs$fixef[match(num, fit_defs$num)]
  dat   <- if (num >= 22) d_salfix else d_nona
  form  <- build_formula(fixef)
  say("=== fit_edsm_%d === %s", num, paste(deparse(form), collapse = " "))
  t0 <- Sys.time()

  fit <- brm(formula = form, family = negbinomial(link = "log"), data = dat,
             prior = catch_priors, iter = 3000, warmup = 2000, chains = 4,
             control = list(max_treedepth = 12, adapt_delta = 0.99),
             save_pars = save_pars(all = FALSE))
  t_fit <- difftime(Sys.time(), t0, units = "mins")
  say("    main fit done in %.1f min", as.numeric(t_fit))

  set.seed(123)
  kf <- brms::kfold(fit, folds = folds, compare = FALSE, save_fits = FALSE,
                    chains = 4, cores = 4, iter = 3000, warmup = 2000,
                    control = list(max_treedepth = 12, adapt_delta = 0.99))
  fit$criteria[["kfold5_StationCode"]] <- kf

  saveRDS(fit, file = file.path(OUT_DIR, sprintf("fit_edsm_%d.rds", num)))
  con <- file(PRINT, open = "a")
  cat(sprintf("\n\n\nSummary of fit_edsm_%d (WY2018-2021):\n\n", num), file = con)
  cat(capture.output(summary(fit)), file = con, sep = "\n")
  close(con)

  say("    fit_edsm_%d COMPLETE in %.1f min total (kfold %.1f min)", num,
      as.numeric(difftime(Sys.time(), t0, units = "mins")),
      as.numeric(difftime(Sys.time(), t0, units = "mins")) - as.numeric(t_fit))
  rm(fit, kf); gc()
}
say("ALL DONE: %d fits in %.1f min", length(todo),
    as.numeric(difftime(Sys.time(), t_all, units = "mins")))
