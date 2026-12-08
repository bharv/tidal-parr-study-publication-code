# =============================================================================
# 05_list_missing_stations_for_gis_20261206.R
# Stations to send back to the GIS person as missing from the 2026-12-06 delivery:
# WY2022-25 points inside the WY2017-21 box (in_wy1721_extent) with no row in the delivery,
# EXCLUDING the "no GIS row, >=250 m from a modelled station" points east of -121.83
# (Sherman Island end; user agreed 2026-12-06 they are outside the study area).
# Stations that already have a row (incl. the 11 wrong-route ones) are not listed here.
# Writes gis_handoff_edsm/EDSM_WY2022_2025_missing_points_for_GIS_20261206.csv
# =============================================================================
suppressMessages(library(dplyr))
OUT <- "gis_handoff_edsm/EDSM_WY2022_2025_missing_points_for_GIS_20261206.csv"
if (file.exists(OUT)) stop(OUT, " exists -- refusing to overwrite")
g    <- read.csv("gis_handoff_edsm/EDSM_Dist_waterbody20261206.csv")
pts  <- read.csv("gis_handoff_edsm/EDSM_WY2022_2025_unique_points_for_GIS.csv")
near <- read.csv("gis_handoff_edsm/qc_20261206/missing_near_modelled_stations.csv")$StationCode
EAST_CUT <- -121.83
cand <- pts %>% filter(in_wy1721_extent, !StationCode %in% g$Station_Code) %>%
  mutate(near_modelled = StationCode %in% near)
out <- cand %>% filter(near_modelled | Station_Longitude <= EAST_CUT) %>%
  select(StationCode, Station_Latitude, Station_Longitude) %>% arrange(StationCode)
write.csv(out, OUT, row.names = FALSE)
cat("no-GIS in-box points:", nrow(cand), "| near modelled:", sum(cand$near_modelled),
    "| other, west of cut (kept):", sum(!cand$near_modelled & cand$Station_Longitude <= EAST_CUT),
    "| other, east of cut (dropped):", sum(!cand$near_modelled & cand$Station_Longitude > EAST_CUT),
    "| near-modelled east of cut (kept):", sum(cand$near_modelled & cand$Station_Longitude > EAST_CUT), "\n")
cat("wrote", OUT, nrow(out), "stations\n")
tows <- read.csv("gis_handoff_edsm/EDSM_WY2022_2025_tows_for_GIS.csv")
print(table(Water_Year = tows$Water_Year[tows$StationCode %in% out$StationCode]))
