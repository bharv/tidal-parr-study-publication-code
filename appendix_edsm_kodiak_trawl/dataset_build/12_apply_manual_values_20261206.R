# =============================================================================
# 12_apply_manual_values_20261206.R
# User-chosen values (2026-12-06) for the 2 pending + 3 weak stations, using the lettered
# neighbours of gis_handoff_edsm/qc_20261206/pending_sites_neighbours.csv:
#   22-23-CF04  Shoal; DAC = A (24-25-SB03); Dm = A's Dm + straight-line distance CF04-A
#   24-22-SM02  Terminal; DAC, Dm = distance-weighted average of A (18-49-SM03) and I (20-10-SM04)
#   25-28-LSR06 Shoal; DAC, Dm = A (22-34-LSR01)
#   25-35-SM03  Distributary; DAC, Dm = distance-weighted average of A (23-26-SM01) and J (19-18-SM06)
#   24-22-SB04  Shoal; DAC = the interpolated estimate; Dm = A's (20-04-SBM01) Dm + north-south
#               distance (latitude difference, m) between SB04 and A
# "Distance-weighted average" between two points = linear interpolation: each point weighted by
# the straight-line distance from the station to the OTHER point (= inverse-distance weights);
# the user judged channel distance to be in about the same ratio as straight-line distance.
# Writes gis_handoff_edsm/superseded_20261206/EDSM_WY2022_2025_station_distances_20261206_v2.csv (v1 unchanged).
# =============================================================================
suppressMessages(library(dplyr))
IN  <- "gis_handoff_edsm/superseded_20261206/EDSM_WY2022_2025_station_distances_20261206.csv"
OUT <- "gis_handoff_edsm/superseded_20261206/EDSM_WY2022_2025_station_distances_20261206_v2.csv"
if (file.exists(OUT)) stop(OUT, " exists -- refusing to overwrite")
st <- read.csv(IN, stringsAsFactors = FALSE)
nb <- read.csv("gis_handoff_edsm/qc_20261206/pending_sites_neighbours.csv", stringsAsFactors = FALSE)
hav <- function(la1, lo1, la2, lo2) { r <- pi / 180
  a <- sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2
  2 * 6371000 * asin(sqrt(a)) }
M_PER_DEG_LAT <- 111132.954 - 559.822 * cos(2 * 38.1 * pi / 180)   # at 38.1 N
tg <- function(code) st[st$StationCode == code, ]
n  <- function(code, L) { x <- nb[nb$target == code & nb$letter == L, ]; stopifnot(nrow(x) == 1); x }
d  <- function(t, x) hav(t$Station_Latitude, t$Station_Longitude, x$Station_Latitude, x$Station_Longitude)
pair <- function(code, L1, L2) {
  t <- tg(code); a <- n(code, L1); b <- n(code, L2); da <- d(t, a); db <- d(t, b)
  wa <- db / (da + db); wb <- da / (da + db)
  list(DAC = wa * a$DistanceAlongChannel + wb * b$DistanceAlongChannel, Dm = wa * a$Distance_m + wb * b$Distance_m,
       note = sprintf("weighted avg of %s %s (%.0f m, w=%.3f) and %s %s (%.0f m, w=%.3f)",
                      L1, a$StationCode, da, wa, L2, b$StationCode, db, wb))
}
v <- list()
t <- tg("22-23-CF04"); a <- n("22-23-CF04", "A")
v[["22-23-CF04"]] <- list(DAC = a$DistanceAlongChannel, Dm = a$Distance_m + d(t, a), Hab = "Shoal",
  note = sprintf("DAC of A %s; Dm = A's %.1f + %.1f m straight-line to A", a$StationCode, a$Distance_m, d(t, a)))
v[["24-22-SM02"]] <- c(pair("24-22-SM02", "A", "I"), Hab = "Terminal")
a <- n("25-28-LSR06", "A")
v[["25-28-LSR06"]] <- list(DAC = a$DistanceAlongChannel, Dm = a$Distance_m, Hab = "Shoal", note = sprintf("same as A %s", a$StationCode))
v[["25-35-SM03"]] <- c(pair("25-35-SM03", "A", "J"), Hab = "Distributary")
t <- tg("24-22-SB04"); a <- n("24-22-SB04", "A"); dl <- abs(t$Station_Latitude - a$Station_Latitude) * M_PER_DEG_LAT
v[["24-22-SB04"]] <- list(DAC = t$DistanceAlongChannel, Dm = a$Distance_m + dl, Hab = "Shoal",
  note = sprintf("DAC = interpolated estimate; Dm = A %s's %.1f + %.1f m latitude difference", a$StationCode, a$Distance_m, dl))

st$manual_note <- NA_character_
for (code in names(v)) {
  i <- which(st$StationCode == code); stopifnot(length(i) == 1)
  cat(sprintf("%-12s %-18s -> DAC %9.1f  Dm %8.1f  %-12s | %s\n", code, st$distance_source[i], v[[code]]$DAC, v[[code]]$Dm, v[[code]]$Hab, v[[code]]$note))
  st$DistanceAlongChannel[i] <- round(v[[code]]$DAC, 2); st$Distance_m[i] <- round(v[[code]]$Dm, 2)
  st$Habitat2020[i] <- v[[code]]$Hab; st$distance_source[i] <- "manual_user_20261206"; st$manual_note[i] <- v[[code]]$note
}
stopifnot(!anyNA(st$DistanceAlongChannel), !anyNA(st$Distance_m), all(st$Habitat2020 != ""))
write.csv(st, OUT, row.names = FALSE, na = "")
cat("wrote", OUT, nrow(st), "stations\n"); print(table(st$distance_source))
