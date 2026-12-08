# =============================================================================
# 14_build_edsm_full_record_dataset.R
# -----------------------------------------------------------------------------
# FINAL EDSM full-record (WY2017-2025, Dec-Jun, Kodiak trawl) analysis dataset.
#
# 1. Station table for the 1,073 WY2022-25 study-area stations
#    (from gis_handoff_edsm/superseded_20261206/EDSM_WY2022_2025_station_distances_20261206_v2.csv:
#    GIS delivery 2026-12-06 + water-constrained interpolation + 5 user-set stations),
#    with the user's 2026-12-06 Habitat2020 corrections applied here:
#      -> Terminal:     25-23-SM01, 25-49-SM03, 25-48-SM08, 24-24-SM03
#      -> Distributary: 25-20-SM01
#    Region2020 = region of the nearest WY2017-21 v7.4 station (same three regions).
#    -> data/derived_edsm_full_record/EDSM_WY2022_2025_station_distances.csv   (CANONICAL)
#
# 2. Tow table: v7.4 EDSM Dec-Jun rows for WY2017-21 (4,291 tows, values exactly as in v7.4 --
#    reproduced from EDSM_KDTR by script 02) + WY2022-25 Dec-Jun KDTR tows at the study-area
#    stations (script 02 build: n_l_* sum Count of measured fish, Secchi cm, Dayflow 30-d
#    trailing mean outflow), in the v7.4 column layout, + `distance_source`.
#    -> data/derived_edsm_full_record/EDSM_tows_WY2017_2025_Dec_Jun.csv           (CANONICAL)
#
# These two files are the values used in the analyses. The EDI package must publish these
# values; provenance columns (distance_source) are internal and are NOT published.
# Refuses to overwrite.
# =============================================================================
suppressMessages(library(dplyr))
DIR <- "data/derived_edsm_full_record"
OUT_ST  <- file.path(DIR, "EDSM_WY2022_2025_station_distances.csv")
OUT_TOW <- file.path(DIR, "EDSM_tows_WY2017_2025_Dec_Jun.csv")
if (any(file.exists(c(OUT_ST, OUT_TOW)))) stop("outputs exist -- refusing to overwrite")
SRC <- "gis_handoff_edsm/superseded_20261206/EDSM_WY2022_2025_station_distances_20261206_v2.csv"

# --- 1. stations ---------------------------------------------------------------
st <- read.csv(SRC, stringsAsFactors = FALSE)
stopifnot(nrow(st) == 1073, !anyDuplicated(st$StationCode))
TO_TERM <- c("25-23-SM01", "25-49-SM03", "25-48-SM08", "24-24-SM03")
TO_DIST <- c("25-20-SM01")
stopifnot(all(c(TO_TERM, TO_DIST) %in% st$StationCode))
st$Habitat2020[st$StationCode %in% TO_TERM] <- "Terminal"
st$Habitat2020[st$StationCode %in% TO_DIST] <- "Distributary"
st$distance_source[st$StationCode %in% c(TO_TERM, TO_DIST)] <- paste0(
  st$distance_source[st$StationCode %in% c(TO_TERM, TO_DIST)], "+habitat_user_20261206")

v  <- read.csv("data/All_Surveys_Combined_v7.4.csv", stringsAsFactors = FALSE)
ve <- v %>% filter(Survey == "EDSM")
op <- ve %>% distinct(Station_Latitude, Station_Longitude, Region2020)
hav <- function(la1, lo1, la2, lo2) { r <- pi / 180
  a <- sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2
  2 * 6371000 * asin(sqrt(a)) }
st$Region2020 <- op$Region2020[mapply(function(a, b) which.min(hav(a, b, op$Station_Latitude, op$Station_Longitude)),
                                      st$Station_Latitude, st$Station_Longitude)]
st <- st %>% select(StationCode, Station_Latitude, Station_Longitude, Region2020, Habitat2020,
                    DistanceAlongChannel, Distance_m, distance_source) %>% arrange(StationCode)
stopifnot(!anyNA(st), all(st$Habitat2020 %in% c("Shoal", "Distributary", "Terminal")))

# --- 2. tows ---------------------------------------------------------------------
old <- ve %>% filter(Month %in% c(12, 1:6)) %>% mutate(distance_source = "v7.4")
stopifnot(nrow(old) == 4291)
k <- read.csv(file.path(DIR, "EDSM_KDTR_tows_WY2017_2025.csv"), stringsAsFactors = FALSE) %>%
  filter(Water_Year >= 2022, StationCode %in% st$StationCode)
new <- as.data.frame(setNames(replicate(ncol(v), rep(NA, nrow(k)), simplify = FALSE), names(v)))
same <- intersect(names(k), names(v))
new[same] <- k[same]
new <- new %>% select(-c(Region2020, Habitat2020, DistanceAlongChannel, Distance_m)) %>%
  left_join(st %>% select(StationCode, Region2020, Habitat2020, DistanceAlongChannel, Distance_m, distance_source),
            by = "StationCode") %>% select(all_of(names(v)), distance_source)
cuts <- c(60, 65, 70, 75, 80, 85, 90)
for (c in cuts) {
  nl <- new[[paste0("n_l_", c)]]
  new[[paste0("CPUE_l_", c)]]  <- nl / new$Volume * 1e4
  new[[paste0("CPUE_ge_", c)]] <- (new$N_Meas - nl) / new$Volume * 1e4
  new[[paste0("p_l_", c)]]     <- ifelse(new$N_Meas > 0, nl / new$N_Meas, NA)
}
new$P_Meas       <- ifelse(new$Chinook_Salmon_Catch > 0, new$N_Meas / new$Chinook_Salmon_Catch, NA)
new$SecchiSource <- ifelse(is.na(new$Secchi), NA, "Field Measurement")
new$Source       <- "EDSM_KDTR (EDI edi.415), built 2026-12-06"
new$eDNA_Sampled <- NA
tows <- bind_rows(old %>% mutate(across(everything(), as.character)),
                  new %>% mutate(across(everything(), as.character))) %>% type.convert(as.is = TRUE)
stopifnot(!anyNA(tows$DistanceAlongChannel), !anyNA(tows$Distance_m), !anyNA(tows$Habitat2020))

write.csv(st, OUT_ST, row.names = FALSE, na = "")
write.csv(tows, OUT_TOW, row.names = FALSE, na = "")
cat("wrote", OUT_ST, nrow(st), "stations\nwrote", OUT_TOW, nrow(tows), "tows\n")
print(table(st$Habitat2020, st$distance_source))
cc <- with(tows, !is.na(Volume) & !is.na(Secchi) & !is.na(Dissolved_Oxygen) & !is.na(Temperature) & !is.na(OUT_Moving_Mean_30d))
print(tows %>% mutate(cc = cc, n75 = coalesce(n_l_75, 0L)) %>% group_by(Water_Year) %>%
        summarise(tows = n(), complete = sum(cc), n_l_75_complete = sum(n75[cc]), .groups = "drop"))
