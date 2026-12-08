# =============================================================================
# 07_list_distance_mismatch_for_gis_20261206.R
# The 11 single-row stations whose delivered DistanceAlongChannel / Distance_m disagree with
# the WY2017-21 stations next to them (see 03_qc_gis_delivery_20261206.R for the rule),
# in a clean file to send back to the GIS person, with the nearest WY2017-21 values for context.
# Also checks they do not overlap the 205-station missing list.
# Writes gis_handoff_edsm/EDSM_WY2022_2025_distance_mismatch_points_for_GIS_20261206.csv
# =============================================================================
suppressMessages(library(dplyr))
OUT <- "gis_handoff_edsm/EDSM_WY2022_2025_distance_mismatch_points_for_GIS_20261206.csv"
if (file.exists(OUT)) stop(OUT, " exists -- refusing to overwrite")
r    <- read.csv("gis_handoff_edsm/qc_20261206/single_row_route_outliers.csv")
miss <- read.csv("gis_handoff_edsm/EDSM_WY2022_2025_missing_points_for_GIS_20261206.csv")
stopifnot(nrow(r) == 11, !any(r$StationCode %in% miss$StationCode))
out <- r %>% transmute(StationCode, Station_Latitude, Station_Longitude,
                       delivered_DistanceAlongChannel = DistanceAlongChannel,
                       delivered_Distance_m = round(Distance_m, 2), delivered_Habitat2020 = Habitat2020,
                       nearest_WY2017_21_station = nn_code, nearest_dist_m = round(nn_dist_m),
                       nearest_DistanceAlongChannel = round(nn_DAC, 1), nearest_Distance_m = round(nn_Dm, 1),
                       nearest_Habitat2020 = nn_hab) %>% arrange(StationCode)
write.csv(out, OUT, row.names = FALSE)
cat("wrote", OUT, nrow(out), "stations; missing list still", nrow(miss), "stations\n")
print(out, row.names = FALSE)
