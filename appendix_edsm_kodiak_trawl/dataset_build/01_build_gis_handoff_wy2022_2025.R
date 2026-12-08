# =============================================================================
# 01_build_gis_handoff_wy2022_2025.R
# -----------------------------------------------------------------------------
# data/All_Surveys_Combined_v7.4.csv only holds EDSM through WY2021. This builds the
# WY2022-2025 EDSM Kodiak tows (Dec-Jun season) from data/EDSM_KDTR.csv, one row per tow,
# in the SAME 81-column layout as All_Surveys_Combined_v7.4.csv, so the GIS person can fill
# Region2020, Habitat2020, DistanceAlongChannel, Distance_m (and fid / DistanceToSource /
# shoreline fields if they come from the same layers) straight into it.
#
#   Filled from EDSM_KDTR : Survey, StationCode, Station_Latitude/Longitude (the KDTR
#                           Latitude/Longitude, the point the WY2017-21 distances were
#                           computed at), Water_Year, SampleDate (m/d/Y like the old table),
#                           Year, Month, Tide, Temperature, Dissolved_Oxygen,
#                           Specific_Conductivity, Turbidity (NTU), Secchi (m -> cm, as in
#                           the old table), SecchiSource, Gear, Volume, TowNumber
#   Left blank (GIS)      : Region2020, Habitat2020, DistanceAlongChannel, Distance_m, fid,
#                           DistanceToSource, shoreline_Class, Primary_Map_Source,
#                           distance_to_shoreline_m, Edge_Type
#   Left blank (filled later by us): flows/outflow, X2, catch and length columns, TowID
#   Appended helper columns: SampleTime, tow_key, volume_missing, in_wy1721_extent
#     (inside the lat/long box of the WY2017-21 modelled EDSM stations, +/- 0.01 deg)
#
# Writes gis_handoff_edsm/ (new folder). Refuses to overwrite.
#   Rscript scripts/edsm_full_record/01_build_gis_handoff_wy2022_2025.R
# =============================================================================
suppressMessages(library(dplyr))
OUT_DIR <- "gis_handoff_edsm"
OUT     <- file.path(OUT_DIR, "EDSM_WY2022_2025_tows_for_GIS.csv")
if (file.exists(OUT)) stop(OUT, " exists -- refusing to overwrite")

ref <- read.csv("data/All_Surveys_Combined_v7.4.csv", stringsAsFactors = FALSE)
old <- ref[ref$Survey == "EDSM", ]
box <- with(old, c(min(Station_Latitude), max(Station_Latitude),
                   min(Station_Longitude), max(Station_Longitude))) + c(-.01, .01, -.01, .01)

k <- read.csv("data/EDSM_KDTR.csv", stringsAsFactors = FALSE)
d <- as.Date(k$SampleDate)
k$Water_Year <- as.integer(format(d, "%Y")) + (as.integer(format(d, "%m")) >= 10)
k$Month      <- as.integer(format(d, "%m"))
k <- k[k$Water_Year >= 2022 & k$Month %in% c(12, 1:6) & k$MethodCode == "KDTR", ]

tows <- k %>% distinct(StationCode, SampleDate, SampleTime, .keep_all = TRUE) %>%
  arrange(SampleDate, SampleTime, StationCode)
stopifnot(!anyNA(tows$Latitude), !anyNA(tows$Longitude))

new <- as.data.frame(setNames(replicate(ncol(ref), rep(NA, nrow(tows)), simplify = FALSE), names(ref)))
dd <- as.Date(tows$SampleDate)
new$Survey                <- "EDSM"
new$StationCode           <- tows$StationCode
new$Station_Latitude      <- tows$Latitude
new$Station_Longitude     <- tows$Longitude
new$Water_Year            <- tows$Water_Year
new$SampleDate            <- sprintf("%d/%d/%s", as.integer(format(dd, "%m")), as.integer(format(dd, "%d")), format(dd, "%Y"))
new$Year                  <- as.integer(format(dd, "%Y"))
new$Month                 <- tows$Month
new$Tide                  <- tows$Tide
new$Temperature           <- tows$WaterTemp
new$Dissolved_Oxygen      <- tows$DO
new$Specific_Conductivity <- tows$SpecificConductance
new$Turbidity             <- tows$TurbidityNTU
new$Secchi                <- tows$Secchi * 100            # metres -> cm, as in the old table
new$SecchiSource          <- ifelse(is.na(tows$Secchi), NA, "Field Measurement")
new$Gear                  <- "Kodiak"
new$Volume                <- tows$Volume
new$TowNumber             <- tows$TowNumber
new$SampleTime       <- tows$SampleTime
new$tow_key          <- paste(tows$StationCode, tows$SampleDate, tows$SampleTime, sep = "_")
new$volume_missing   <- is.na(tows$Volume)
new$in_wy1721_extent <- with(tows, Latitude >= box[1] & Latitude <= box[2] &
                                   Longitude >= box[3] & Longitude <= box[4])
stopifnot(identical(names(new)[1:ncol(ref)], names(ref)), !anyDuplicated(new$tow_key))

dir.create(OUT_DIR, showWarnings = FALSE)
write.csv(new, OUT, row.names = FALSE, na = "")
pts <- new %>% distinct(StationCode, Station_Latitude, Station_Longitude, in_wy1721_extent)
write.csv(pts, file.path(OUT_DIR, "EDSM_WY2022_2025_unique_points_for_GIS.csv"), row.names = FALSE, na = "")

cat("tows:", nrow(new), " unique points:", nrow(pts), "\n")
print(table(Water_Year = new$Water_Year, in_extent = new$in_wy1721_extent))
cat("volume missing:", sum(new$volume_missing), "\n")
