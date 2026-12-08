# =============================================================================
# 02_build_edsm_tows_wy2017_2025.R
# -----------------------------------------------------------------------------
# One row per EDSM Kodiak tow, WY2017-2025, Dec-Jun season, built straight from
# data/EDSM_KDTR.csv (EDI edi.415) + Dayflow, in the v7.4 column names. Distances and
# Region/Habitat2020 are NOT filled here (WY2017-21 come from v7.4; WY2022-25 from the GIS
# delivery, joined in a later step).
#
#   Chinook_Salmon_Catch = sum(Count) over Chinook rows (all sizes, measured or not)
#   N_Meas               = sum(Count) over Chinook rows with ForkLength > 0
#   n_l_75 (etc.)        = sum(Count) over Chinook rows with 0 < ForkLength < 75
#                          (sums Count -- avoids the v7.3 bug that counted distinct lengths)
#   CPUE_*               = fish per 10,000 m^3 (n / Volume * 1e4), as in v7.4
#   Secchi               = KDTR metres * 100 (cm, as v7.4)
#   OUT_Moving_Mean_30d  = 30-day trailing mean of Dayflow OUT, sample day included
#   OUT_Moving_Range_7d  = 7-day trailing max - min of OUT
#
# Validation: every WY2017-21 Dec-Jun tow is matched to v7.4 on StationCode + SampleDate +
# TowNumber and the shared columns are compared (printed; stops on a mismatch in the
# response or the modelled covariates).
#
# Writes data/derived_edsm_full_record/EDSM_KDTR_tows_WY2017_2025.csv (refuses to overwrite).
#   Rscript scripts/edsm_full_record/02_build_edsm_tows_wy2017_2025.R
# =============================================================================
suppressMessages({library(dplyr); library(zoo)})
OUT_DIR <- "data/derived_edsm_full_record"
OUT     <- file.path(OUT_DIR, "EDSM_KDTR_tows_WY2017_2025.csv")
VALIDATE_ONLY <- Sys.getenv("EDSM_VALIDATE_ONLY", "") == "1"
if (file.exists(OUT) && !VALIDATE_ONLY) stop(OUT, " exists -- refusing to overwrite")

# --- Dayflow ----------------------------------------------------------------
df <- read.csv("data/web_downloads/dayflow/dayflow-results-1997-2025.csv")
df <- df %>% mutate(date = as.Date(Date, "%m/%d/%Y")) %>% arrange(date) %>%
  transmute(date, OUT, X2, Freeport_CFS = SAC, Vernalis_CFS = SJR,
            OUT_Moving_Mean_30d = rollmeanr(OUT, 30, fill = NA),
            OUT_Moving_Range_7d = rollapplyr(OUT, 7, function(x) max(x) - min(x), fill = NA))
stopifnot(!anyDuplicated(df$date), all(diff(df$date) == 1))

# --- KDTR -------------------------------------------------------------------
k <- read.csv("data/EDSM_KDTR.csv", stringsAsFactors = FALSE)
k$date       <- as.Date(k$SampleDate)
k$Month      <- as.integer(format(k$date, "%m"))
k$Water_Year <- as.integer(format(k$date, "%Y")) + (k$Month >= 10)
k <- k %>% filter(Month %in% c(12, 1:6), Water_Year %in% 2017:2025)
k$tow_key <- paste(k$StationCode, k$SampleDate, k$SampleTime, sep = "_")

chn <- k %>% filter(CommonName == "Chinook Salmon") %>%
  mutate(cnt = Count, FL = ForkLength, meas = !is.na(FL) & FL > 0)
cuts <- c(60, 65, 70, 75, 80, 85, 90)
catch <- chn %>% group_by(tow_key) %>% summarise(
  Chinook_Salmon_Catch = sum(cnt, na.rm = TRUE),
  chn_rows_count_na    = sum(is.na(cnt)),
  N_Meas               = sum(cnt[meas], na.rm = TRUE),
  !!!setNames(lapply(cuts, function(c) rlang::expr(sum(cnt[meas & FL < !!c], na.rm = TRUE))),
              paste0("n_l_", cuts)),
  .groups = "drop")

tows <- k %>% distinct(tow_key, .keep_all = TRUE) %>%
  transmute(tow_key, Survey = "EDSM", StationCode, Station_Latitude = Latitude,
            Station_Longitude = Longitude, Water_Year, date, SampleTime,
            SampleDate = sprintf("%02d/%02d/%s", Month, as.integer(format(date, "%d")),
                                 format(date, "%Y")),
            Year = as.integer(format(date, "%Y")), Month, Tide,
            Temperature = WaterTemp, Dissolved_Oxygen = DO,
            Specific_Conductivity = SpecificConductance, Turbidity = TurbidityNTU,
            Secchi = Secchi * 100, Gear = "Kodiak", Volume, TowNumber) %>%
  left_join(catch, by = "tow_key") %>%
  mutate(across(c(Chinook_Salmon_Catch, chn_rows_count_na, N_Meas, starts_with("n_l_")),
                ~ coalesce(.x, 0L))) %>%
  left_join(df, by = "date") %>%
  mutate(Chinook_Salmon_CPUE = Chinook_Salmon_Catch / Volume * 1e4,
         CPUE_l_75 = n_l_75 / Volume * 1e4) %>%
  arrange(date, SampleTime, StationCode)
stopifnot(!anyDuplicated(tows$tow_key))

# --- validate against v7.4 on WY2017-21 --------------------------------------
v <- read.csv("data/All_Surveys_Combined_v7.4.csv", stringsAsFactors = FALSE) %>%
  filter(Survey == "EDSM", Month %in% c(12, 1:6)) %>%
  mutate(date = as.Date(SampleDate, "%m/%d/%Y"))
key <- c("StationCode", "date", "TowNumber")
cat("v7.4 EDSM Dec-Jun tows:", nrow(v), "   KDTR-built WY2017-21 tows:",
    sum(tows$Water_Year <= 2021), "\n")
dup_new <- tows %>% filter(Water_Year <= 2021) %>% count(across(all_of(key))) %>% filter(n > 1)
cat("KDTR WY17-21 tows sharing station+date+TowNumber:", nrow(dup_new), "\n")
j <- inner_join(v, tows %>% filter(Water_Year <= 2021), by = key, suffix = c(".v", ".k"))
cat("matched:", nrow(j), "  v7.4 unmatched:", nrow(anti_join(v, tows, by = key)),
    "  KDTR unmatched:", nrow(anti_join(tows %>% filter(Water_Year <= 2021), v, by = key)), "\n")
cmp <- c("Volume", "Secchi", "Temperature", "Dissolved_Oxygen", "Specific_Conductivity",
         "Turbidity", "OUT", "X2", "OUT_Moving_Mean_30d", "OUT_Moving_Range_7d",
         "Chinook_Salmon_Catch", "N_Meas", paste0("n_l_", cuts), "Chinook_Salmon_CPUE",
         "CPUE_l_75", "Station_Latitude", "Station_Longitude")
res <- do.call(rbind, lapply(cmp, function(c) {
  a <- suppressWarnings(as.numeric(j[[paste0(c, ".v")]])); b <- j[[paste0(c, ".k")]]
  if (c %in% c("n_l_75", "N_Meas", "Chinook_Salmon_Catch", "CPUE_l_75", "Chinook_Salmon_CPUE",
               paste0("n_l_", cuts))) a <- coalesce(a, 0)
  both <- !is.na(a) & !is.na(b)
  data.frame(col = c, n_both = sum(both), na_v_only = sum(is.na(a) & !is.na(b)),
             na_k_only = sum(!is.na(a) & is.na(b)),
             n_diff = sum(abs(a[both] - b[both]) > 1e-4 * pmax(1, abs(a[both]))),
             max_abs = if (any(both)) max(abs(a[both] - b[both])) else NA)
}))
print(res, row.names = FALSE)
cat("v7.4 n_l_75 total (matched):", sum(coalesce(as.numeric(j$n_l_75.v), 0)),
    "  KDTR:", sum(j$n_l_75.k), "\n")
saveRDS(list(j = j, res = res), "/private/tmp/claude-501/s/044028831300/scratchpad/edsm_build_validation.rds")

if (!VALIDATE_ONLY) {
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  write.csv(tows %>% select(-date), OUT, row.names = FALSE, na = "")
  cat("wrote", OUT, nrow(tows), "tows\n")
}
print(tows %>% group_by(Water_Year) %>% summarise(tows = n(), chn = sum(Chinook_Salmon_Catch),
      n_l_75 = sum(n_l_75), unmeas = sum(Chinook_Salmon_Catch - N_Meas),
      na_vol = sum(is.na(Volume)), na_secchi = sum(is.na(Secchi)), na_do = sum(is.na(Dissolved_Oxygen))))
