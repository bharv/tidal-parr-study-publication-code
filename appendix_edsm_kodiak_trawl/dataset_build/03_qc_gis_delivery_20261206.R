# =============================================================================
# 03_qc_gis_delivery_20261206.R
# QC of the GIS distance/waterbody delivery (EDSM_Dist_waterbody20261206.csv, copied
# unchanged to gis_handoff_edsm/) against the WY2017-21 v7.4 values at the NEAREST modelled
# WY2017-21 station. Writes gis_handoff_edsm/qc_20261206/ (refuses to overwrite):
#   duplicates_with_nn_reference.csv  -- 56 codes with >1 row; `nn_pick` = row closest to the
#                                        nearest WY2017-21 station (|dDAC|/5000 + |dlog Dm|)
#   single_row_route_outliers.csv     -- single-row codes whose DAC/Dm disagree with a
#                                        WY2017-21 station < 250 m away
#   missing_near_modelled_stations.csv -- WY2022-25 stations with no GIS row but < 250 m
#                                        from a modelled WY2017-21 station
# =============================================================================
suppressMessages(library(dplyr))
SRC <- "gis_handoff_edsm/EDSM_Dist_waterbody20261206.csv"
QC  <- "gis_handoff_edsm/qc_20261206"
if (dir.exists(QC)) stop(QC, " exists -- refusing to overwrite")
g <- read.csv(SRC, check.names = FALSE)
names(g) <- c("OBJECTID", "DistanceAlongChannel", "Distance_m", "StationCode", "Habitat2020")
pts  <- read.csv("gis_handoff_edsm/EDSM_WY2022_2025_unique_points_for_GIS.csv")
tows <- read.csv("gis_handoff_edsm/EDSM_WY2022_2025_tows_for_GIS.csv")
o  <- read.csv("data/All_Surveys_Combined_v7.4.csv") %>% filter(Survey == "EDSM")
op <- o %>% distinct(nn_code = StationCode, lat = Station_Latitude, lon = Station_Longitude,
                     nn_DAC = DistanceAlongChannel, nn_Dm = Distance_m, nn_hab = Habitat2020,
                     nn_region = Region2020)
hav <- function(la1, lo1, la2, lo2) { r <- pi / 180
  a <- sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2
  2 * 6371000 * asin(sqrt(a)) }
nn <- function(d) { i <- mapply(function(a, b) which.min(hav(a, b, op$lat, op$lon)),
                                d$Station_Latitude, d$Station_Longitude)
  cbind(d, op[i, -(2:3)], nn_dist_m = hav(d$Station_Latitude, d$Station_Longitude, op$lat[i], op$lon[i])) }
pts <- nn(pts)
gp  <- g %>% left_join(pts, by = "StationCode") %>% group_by(StationCode) %>% mutate(n_rows = n()) %>%
  ungroup() %>% mutate(err = abs(DistanceAlongChannel - nn_DAC) / 5000 + abs(log1p(Distance_m) - log1p(nn_Dm)))
dups <- gp %>% filter(n_rows > 1) %>% group_by(StationCode) %>%
  mutate(nn_pick = OBJECTID == OBJECTID[which.min(err)]) %>% ungroup() %>% arrange(StationCode, err)
single_bad <- gp %>% filter(n_rows == 1, nn_dist_m < 250,
                            abs(DistanceAlongChannel - nn_DAC) > 3000 | abs(Distance_m - nn_Dm) > pmax(1000, .5 * nn_Dm))
ntow <- tows %>% count(StationCode, Water_Year) %>% tidyr::pivot_wider(names_from = Water_Year, values_from = n,
                                                                     names_prefix = "tows_WY", values_fill = 0)
missing <- pts %>% filter(!StationCode %in% g$StationCode, nn_dist_m < 250) %>% left_join(ntow, by = "StationCode") %>%
  arrange(nn_dist_m)
dir.create(QC)
keep <- function(d) d %>% select(any_of(c("OBJECTID", "StationCode", "Station_Latitude", "Station_Longitude",
  "DistanceAlongChannel", "Distance_m", "Habitat2020", "nn_pick", "nn_code", "nn_dist_m", "nn_DAC", "nn_Dm",
  "nn_hab", "nn_region")), starts_with("tows_WY"))
write.csv(keep(dups), file.path(QC, "duplicates_with_nn_reference.csv"), row.names = FALSE)
write.csv(keep(single_bad), file.path(QC, "single_row_route_outliers.csv"), row.names = FALSE)
write.csv(keep(missing), file.path(QC, "missing_near_modelled_stations.csv"), row.names = FALSE)
cat("dup codes:", n_distinct(dups$StationCode), " single-row outliers:", nrow(single_bad),
    " missing near-modelled stations:", nrow(missing), " (tows:", sum(select(missing, starts_with("tows_WY"))), ")\n")
# fish < 75 mm in WY2022-25 tows currently covered by the delivery
k <- read.csv("data/derived_edsm_full_record/EDSM_KDTR_tows_WY2017_2025.csv")
k <- k %>% filter(Water_Year >= 2022) %>% mutate(gis = StationCode %in% g$StationCode,
                                                 near_missing = StationCode %in% missing$StationCode)
print(k %>% group_by(Water_Year) %>% summarise(tows_gis = sum(gis), n_l_75_gis = sum(n_l_75[gis]),
  tows_near_missing = sum(near_missing), n_l_75_near_missing = sum(n_l_75[near_missing]),
  complete_gis = sum(gis & !is.na(Volume) & !is.na(Secchi) & !is.na(Dissolved_Oxygen) & !is.na(Temperature))))
