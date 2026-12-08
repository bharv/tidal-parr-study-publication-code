# =============================================================================
# 16_run_edsm_full_record_fits.R
# -----------------------------------------------------------------------------
# EDSM catch models fitted to the FULL Kodiak record, WY2017-2025 (Dec-Jun), into a NEW
# folder, fits_edsm_full_record/. Nothing in fits_edsm_countfix/ or fits_edsm_wy2018_2021/
# is read for fitting or written.
#
# Data: fits_edsm_full_record/data/ from scripts/edsm_full_record/15_build_edsm_full_record_model_frame.R
#   (7,985 complete-case tows, 612 fish < 75 mm; April 2023 and June 2025 tows kept and
#   WY2017 included, user decision 2026-12-06; *_z standardised on this frame).
#
# Same model spec as scripts/wy2018_2021/02_run_edsm_wy1821_fits.R (formulas, priors,
# iter 3000 / warmup 2000, 4 chains, max_treedepth 12, adapt_delta 0.99,
# save_pars(all = FALSE), grouped 5-fold CV by station). Difference: NEW station folds,
# loo::kfold_split_grouped(K = 5, x = StationCode) with set.seed(20261206), because the
# WY2022-2025 GRTS stations are new station codes. Written once to
# kfold5_station_folds_full_record.rds; a second runner checks it gets the identical vector.
#
# Usage (from the repo root; two runners, 4 chains each)
#   EDSM_TAG=_A EDSM_FITS=0:10  EDSM_KFOLD_WORKERS=1 nohup caffeinate -ims Rscript scripts/edsm_full_record/16_run_edsm_full_record_fits.R &
#   EDSM_TAG=_B EDSM_FITS=11:21 EDSM_KFOLD_WORKERS=1 nohup caffeinate -ims Rscript scripts/edsm_full_record/16_run_edsm_full_record_fits.R &
#   EDSM_FITS="22:26" ...   appendix (salinity / temperature; salfix frame)
#   EDSM_DRYRUN=1 ...       load the data, write the folds, list the work, fit nothing
# Resumable: a fit whose .rds is readable is skipped. Wait for the "COMPLETE" log
# line -- saveRDS creates the file at the START of its write.
# =============================================================================

suppressMessages({library(brms); library(dplyr); library(readr); library(future)})

options(future.globals.maxSize = 4 * 1024^3)
KFOLD_WORKERS <- as.integer(Sys.getenv("EDSM_KFOLD_WORKERS", "1"))
if (KFOLD_WORKERS >= 2L) plan(multisession, workers = KFOLD_WORKERS) else plan(sequential)

OUT_DIR  <- "fits_edsm_full_record"
DATA_DIR <- file.path(OUT_DIR, "data")
dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)
TAG   <- Sys.getenv("EDSM_TAG", "")
LOG   <- file.path(OUT_DIR, sprintf("run_log%s.txt", TAG))
PRINT <- file.path(OUT_DIR, sprintf("edsm_fits_full_record_output%s.txt", TAG))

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
d_nona   <- read_csv(file.path(DATA_DIR, "tow_12_6_edsm_wq_nona_full_record.csv"),   show_col_types = FALSE)
d_salfix <- read_csv(file.path(DATA_DIR, "tow_12_6_edsm_wq_salfix_full_record.csv"), show_col_types = FALSE)
stopifnot(nrow(d_nona) == 7985, nrow(d_salfix) == 7985, sum(d_nona$n_l_75) == 612,
          identical(d_nona$StationCode, d_salfix$StationCode),
          identical(d_nona$n_l_75, d_salfix$n_l_75),
          !any(grepl("natural_spawners", names(d_nona))))      # never used (hard rule)

FOLD_FILE <- file.path(OUT_DIR, "kfold5_station_folds_full_record.rds")
set.seed(20261206)
folds <- loo::kfold_split_grouped(K = 5, x = d_nona$StationCode)
if (file.exists(FOLD_FILE)) stopifnot(identical(readRDS(FOLD_FILE), folds)) else saveRDS(folds, FOLD_FILE)
stopifnot(all(tapply(folds, d_nona$StationCode, function(x) length(unique(x))) == 1),
          length(unique(folds)) == 5)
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
  cat(sprintf("\n\n\nSummary of fit_edsm_%d (full record WY2017-2025):\n\n", num), file = con)
  cat(capture.output(summary(fit)), file = con, sep = "\n")
  close(con)

  say("    fit_edsm_%d COMPLETE in %.1f min total (kfold %.1f min)", num,
      as.numeric(difftime(Sys.time(), t0, units = "mins")),
      as.numeric(difftime(Sys.time(), t0, units = "mins")) - as.numeric(t_fit))
  rm(fit, kf); gc()
}
say("ALL DONE: %d fits in %.1f min", length(todo),
    as.numeric(difftime(Sys.time(), t_all, units = "mins")))
