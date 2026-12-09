# =============================================================================
# 15_build_edsm_full_record_model_frame.R
# -----------------------------------------------------------------------------
# EDSM model frame for the FULL Kodiak record, WY2017-2025 (Dec-Jun), built from the
# settled tow table data/derived_edsm_full_record/EDSM_tows_WY2017_2025_Dec_Jun.csv.
#
# Follows tidal-parr-study-publication-code/00_data/01_build_model_datasets.Rmd sections 1 + 4 exactly:
#   * n_l_75 / CPUE_l_75 / Chinook_Salmon_CPUE: NA -> 0 (missing = no Chinook caught)
#   * Salinity filled from Specific_Conductivity with swSCTp(conductivityUnit = "mS/cm"),
#     exactly as there (i.e. physically wrong; no main-text model uses it)
#   * complete cases on the same selected columns
#   * water_year / water_year_day as EflowStats defines them (local helpers below)
#   * every *_z column standardised on THIS frame
# Plus a salfix frame (corrected PSS-78 salinity, winsorised > 35 psu, + temperature_z),
# as appendix_salinity_temperature_wateryear/A02 does, for appendix fits 22-26 if wanted.
#
# Decisions (user, 2026-12-06): keep April 2023 and June 2025 tows; span WY2017-2025.
#
# Validation: the WY2018-2021 rows of the new frame, re-standardised on that subset, must
# reproduce fits_edsm_wy2018_2021/data/ (3,637 tows) column for column.
#
# Output: fits_edsm_full_record/data/  (refuses to overwrite)
# =============================================================================

suppressMessages({library(dplyr); library(readr); library(tidyr); library(oce)})

# EflowStats is not installed on this Mac (R 4.6). These two helpers reproduce
# EflowStats::get_waterYear / get_waterYearDay (US water year, 1 Oct = day 1); verified
# against every water_year / water_year_day of the WY2018-2021 frame (incl. leap year 2020)
# by the validation block below.
get_waterYear    <- function(x) as.integer(format(x, "%Y")) + (as.integer(format(x, "%m")) >= 10)
get_waterYearDay <- function(x) as.integer(x - as.Date(paste0(get_waterYear(x) - 1L, "-10-01"))) + 1L

SRC     <- "data/derived_edsm_full_record/EDSM_tows_WY2017_2025_Dec_Jun.csv"
OUT_DIR <- "fits_edsm_full_record/data"
F_NONA  <- file.path(OUT_DIR, "tow_12_6_edsm_wq_nona_full_record.csv")
F_SAL   <- file.path(OUT_DIR, "tow_12_6_edsm_wq_salfix_full_record.csv")
F_Z     <- file.path(OUT_DIR, "z_standardisation_full_record.csv")
if (any(file.exists(c(F_NONA, F_SAL)))) stop("full-record frames already exist; refusing to overwrite")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

tow <- read_csv(SRC, show_col_types = FALSE, guess_max = 1e5)
stopifnot(nrow(tow) == 8730, all(tow$Survey == "EDSM"), all(tow$Gear == "Kodiak"))
dt <- as.Date(tow$SampleDate, format = "%m/%d/%Y")
stopifnot(!any(is.na(dt)), all(as.integer(format(dt, "%m")) %in% c(12, 1:6)))

tow <- tow %>% mutate(
  CPUE_l_75 = as.numeric(CPUE_l_75),
  chinook_present_u75     = ifelse(is.na(CPUE_l_75) | CPUE_l_75 <= 0, 0, 1),
  chinook_present_allsize = ifelse(is.na(Chinook_Salmon_CPUE) | Chinook_Salmon_CPUE <= 0, 0, 1),
  CPUE_l_75           = ifelse(is.na(CPUE_l_75), 0, CPUE_l_75),
  Chinook_Salmon_CPUE = ifelse(is.na(Chinook_Salmon_CPUE), 0, Chinook_Salmon_CPUE),
  n_l_75              = ifelse(is.na(n_l_75), 0, n_l_75),
  Salinity = ifelse(is.na(Salinity) & !is.na(Specific_Conductivity) & !is.na(Temperature),
                    swSCTp(c = Specific_Conductivity, t = Temperature, p = rep(0, n()),
                           conductivityUnit = "mS/cm", eos = "unesco"),
                    Salinity),
  habitat2020 = Habitat2020,
  water_year  = get_waterYear(dt))
stopifnot(identical(as.integer(tow$water_year), as.integer(tow$Water_Year)))

SEL <- c("SampleDate", "Month", "StationCode", "Station_Latitude", "Station_Longitude", "TowNumber",
         "Volume", "water_year", "Chinook_Salmon_Catch", "n_l_75", "CPUE_l_75", "Chinook_Salmon_CPUE",
         "chinook_present_u75", "chinook_present_allsize", "Distance_m", "DistanceAlongChannel",
         "OUT_Moving_Mean_30d", "Temperature", "Dissolved_Oxygen", "Secchi", "Salinity",
         "habitat2020", "Gear")
nona <- tow %>% select(all_of(SEL), Specific_Conductivity, distance_source) %>%
  drop_na(all_of(SEL))

# what complete cases removed, and why (TowNumber is one of the selected columns)
lost <- tow %>% select(all_of(SEL)) %>% filter(!complete.cases(.))
message(sprintf("complete cases: %d of %d tows kept; dropped %d (%d fish < 75 mm); dropped ONLY for missing TowNumber: %d",
                nrow(nona), nrow(tow), nrow(lost), sum(lost$n_l_75),
                sum(is.na(lost$TowNumber) & complete.cases(select(lost, -TowNumber)))))

Z_SRC <- c(distance_m_z = "Distance_m", distance_along_channel_z = "DistanceAlongChannel",
           out30_z = "OUT_Moving_Mean_30d", temperature_z = "Temperature",
           dox_z = "Dissolved_Oxygen", secchi_z = "Secchi", salinity_z = "Salinity")
zstd <- function(d) { for (z in names(Z_SRC)) d[[z]] <- as.vector(scale(d[[Z_SRC[[z]]]])); d }

nona <- nona %>% mutate(water_year_day = get_waterYearDay(as.Date(SampleDate, format = "%m/%d/%Y"))) %>%
  zstd()

by_wy <- nona %>% group_by(water_year) %>%
  summarise(tows = n(), stations = n_distinct(StationCode), fish_l75 = sum(n_l_75),
            pos_tows = sum(n_l_75 > 0), .groups = "drop")
print(as.data.frame(by_wy))
stopifnot(sum(nona$n_l_75[nona$water_year <= 2021]) == 343,
          sum(nona$n_l_75[nona$water_year >= 2022]) == 269)

# --- validation against the WY2018-2021 frame the existing fits used ---------------
ref <- read_csv("fits_edsm_wy2018_2021/data/tow_12_6_edsm_wq_nona_v7.4_wy2018_2021.csv",
                show_col_types = FALSE)
sub <- nona %>% filter(water_year %in% 2018:2021)
for (z in setdiff(names(Z_SRC), "temperature_z")) sub[[z]] <- as.vector(scale(sub[[Z_SRC[[z]]]]))
stopifnot(nrow(sub) == nrow(ref), nrow(ref) == 3637)
key <- function(d) paste(d$SampleDate, d$StationCode, d$TowNumber, sep = "|")
stopifnot(identical(key(sub), key(ref)))
chk <- c("Volume", "n_l_75", "Distance_m", "DistanceAlongChannel", "OUT_Moving_Mean_30d",
         "Temperature", "Dissolved_Oxygen", "Secchi", "Salinity", "habitat2020", "water_year",
         "water_year_day", "distance_m_z", "distance_along_channel_z", "out30_z", "secchi_z",
         "dox_z", "salinity_z")
for (cc in chk) {
  ok <- if (is.numeric(ref[[cc]])) isTRUE(all.equal(as.numeric(sub[[cc]]), as.numeric(ref[[cc]]), tolerance = 1e-10))
        else identical(as.character(sub[[cc]]), as.character(ref[[cc]]))
  if (!ok) stop("WY2018-2021 subset does not reproduce column ", cc)
}
message("VALIDATED: WY2018-2021 subset reproduces fits_edsm_wy2018_2021/data/ on ", length(chk), " columns (", nrow(ref), " tows)")

# --- salfix frame: corrected salinity (uS/cm -> mS/cm), as A02 -----------------------
sal <- nona %>% mutate(
  Salinity_broken = Salinity,
  Salinity_raw    = swSCTp(c = Specific_Conductivity / 1000, t = Temperature, p = rep(0, n()),
                           conductivityUnit = "mS/cm", eos = "unesco"))
stopifnot(!any(is.na(sal$Salinity_raw)))
BAD <- sal$Salinity_raw > 35
CAP <- max(sal$Salinity_raw[!BAD])
message("salfix: winsorizing ", sum(BAD), " values > 35 psu to ", round(CAP, 4))
sal <- sal %>% mutate(Salinity = pmin(Salinity_raw, CAP), salinity_winsorized = BAD,
                      salinity_z_broken = salinity_z,
                      salinity_z = as.numeric(scale(Salinity)))

write_csv(nona %>% select(-Specific_Conductivity), F_NONA)
write_csv(sal, F_SAL)
z_tab <- bind_rows(lapply(names(Z_SRC), function(z) {
  x <- sal[[Z_SRC[[z]]]]; tibble(z = z, source = Z_SRC[[z]], mean = mean(x), sd = sd(x))
}))
z_tab$note <- ifelse(z_tab$z == "salinity_z", "salfix (corrected) salinity; nona frame uses the uncorrected column", "")
write_csv(z_tab, F_Z)
write_csv(by_wy, file.path(OUT_DIR, "counts_by_water_year_full_record.csv"))
message("wrote ", F_NONA, " and ", F_SAL, " (", nrow(nona), " tows)")
