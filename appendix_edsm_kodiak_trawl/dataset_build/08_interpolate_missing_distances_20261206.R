# =============================================================================
# 08_interpolate_missing_distances_20261206.R
# -----------------------------------------------------------------------------
# Fills DistanceAlongChannel / Distance_m / Habitat2020 for the WY2022-25 EDSM stations the
# 2026-12-06 GIS delivery left out (205, the list sent back) or got on the wrong channel route
# (11), by water-constrained interpolation from stations whose values are known. User's idea,
# 2026-12-06; the GIS re-delivery is still requested and will be compared with / replace these.
#
# Known stations ("references", 3,042):
#   * the 2,185 WY2017-21 EDSM stations of All_Surveys_Combined_v7.4.csv
#   * the 857 delivered WY2022-25 stations (single rows + the `nn_pick` row of the 56
#     duplicated codes), excluding the 11 wrong-route stations
# Rule for each target station:
#   1. candidate neighbours = the 12 nearest references within 600 m
#   2. keep those whose straight segment to the target lies over water: TIGER areal
#      hydrography (data/spatial/delta_hydro_tiger.rds) buffered by 10 m for narrow sloughs
#   3. take the 6 nearest water-connected neighbours; group them by junction
#      (|DAC difference| < 1,000 m; tested 300/500/1000, 1000 had the lowest LOO error) and keep the group with the largest summed weight
#      (weight = 1 / max(d, 5 m)^2) -- so branches are never averaged together
#   4. DAC and Dm = weighted means within that group; Habitat2020 = weighted vote
# Flags (distance_source):
#   interpolated       >= 2 neighbours used and nearest <= 350 m
#   interpolated_weak  1 neighbour used or nearest > 350 m -- check by eye
#   pending_gis        no water-connected neighbour, or neighbours split across junctions
#                      (chosen junction group < 60% of the summed weight): left NA
# A leave-one-out check on the references is printed (each predicted without itself).
#
# Writes gis_handoff_edsm/superseded_20261206/EDSM_WY2022_2025_station_distances_20261206.csv: every WY2022-25
# study-area station (delivered + interpolated + pending), one row each. Refuses to overwrite.
#   Rscript scripts/edsm_full_record/08_interpolate_missing_distances_20261206.R
# =============================================================================
suppressMessages({library(dplyr); library(sf)})
sf_use_s2(FALSE)
OUT <- "gis_handoff_edsm/superseded_20261206/EDSM_WY2022_2025_station_distances_20261206.csv"
if (file.exists(OUT) && Sys.getenv("DRY", "") != "1") stop(OUT, " exists -- refusing to overwrite")
R_MAX <- 600; K_CAND <- 12; K_USE <- 6; WBUF <- 10; WEAK_D <- 350
JUNC  <- as.numeric(Sys.getenv("JUNC", "1000"))     # same junction if |DAC difference| < JUNC
SPLIT <- as.numeric(Sys.getenv("SPLIT", "0.6"))    # pending if chosen junction holds < SPLIT of the weight
DRY   <- Sys.getenv("DRY", "") == "1"
UTM <- 32610

# --- inputs ------------------------------------------------------------------
g    <- read.csv("gis_handoff_edsm/EDSM_Dist_waterbody20261206.csv")
names(g) <- c("OBJECTID", "DAC", "Dm", "StationCode", "Hab")
pts  <- read.csv("gis_handoff_edsm/EDSM_WY2022_2025_unique_points_for_GIS.csv")
dups <- read.csv("gis_handoff_edsm/qc_20261206/duplicates_with_nn_reference.csv")
rte  <- read.csv("gis_handoff_edsm/EDSM_WY2022_2025_distance_mismatch_points_for_GIS_20261206.csv")
miss <- read.csv("gis_handoff_edsm/EDSM_WY2022_2025_missing_points_for_GIS_20261206.csv")
stopifnot(nrow(rte) == 11, nrow(miss) == 205)

old <- read.csv("data/All_Surveys_Combined_v7.4.csv") %>% filter(Survey == "EDSM") %>%
  distinct(StationCode, lat = Station_Latitude, lon = Station_Longitude,
           DAC = DistanceAlongChannel, Dm = Distance_m, Hab = Habitat2020) %>%
  mutate(src = "v7.4_WY2017_2021")
single <- g %>% group_by(StationCode) %>% filter(n() == 1) %>% ungroup() %>% select(StationCode, DAC, Dm, Hab)
dpick  <- dups %>% filter(nn_pick) %>% group_by(StationCode) %>% slice(1) %>% ungroup() %>%
  transmute(StationCode, DAC = DistanceAlongChannel, Dm = Distance_m, Hab = Habitat2020)
deliv  <- bind_rows(single, dpick) %>% filter(!StationCode %in% rte$StationCode) %>%
  left_join(pts, by = "StationCode") %>%
  transmute(StationCode, lat = Station_Latitude, lon = Station_Longitude, DAC, Dm, Hab,
            src = ifelse(StationCode %in% dpick$StationCode, "gis_20261206_duplicate_resolved", "gis_20261206"))
ref <- bind_rows(old, deliv)
stopifnot(nrow(ref) == 3042, !anyNA(ref[, c("lat", "lon", "DAC", "Dm", "Hab")]))

tgt <- bind_rows(miss %>% transmute(StationCode, lat = Station_Latitude, lon = Station_Longitude, reason = "missing_from_delivery"),
                 rte  %>% transmute(StationCode, lat = Station_Latitude, lon = Station_Longitude, reason = "wrong_route_in_delivery"))

to_xy <- function(d) st_coordinates(st_transform(st_as_sf(d, coords = c("lon", "lat"), crs = 4326), UTM))
xy_r <- to_xy(ref); xy_t <- to_xy(tgt)
water <- readRDS("data/spatial/delta_hydro_tiger.rds") %>% st_transform(UTM) %>% st_make_valid() %>%
  st_union() %>% st_buffer(WBUF)

# --- neighbour pairs with the over-water test --------------------------------
pairs <- function(xy_q, self = FALSE) {
  p <- bind_rows(lapply(seq_len(nrow(xy_q)), function(i) {
    d <- sqrt((xy_r[, 1] - xy_q[i, 1])^2 + (xy_r[, 2] - xy_q[i, 2])^2)
    if (self) d[i] <- Inf
    j <- which(d <= R_MAX); j <- j[order(d[j])][seq_len(min(K_CAND, length(j)))]
    if (length(j)) data.frame(q = i, j = j, d = d[j]) else NULL
  }))
  segs <- st_sfc(lapply(seq_len(nrow(p)), function(r) st_linestring(rbind(xy_q[p$q[r], ], xy_r[p$j[r], ]))), crs = UTM)
  p$wet <- as.vector(st_covered_by(segs, water, sparse = FALSE))
  p
}

# --- interpolator --------------------------------------------------------------
interp <- function(p) {
  p %>% filter(wet) %>% arrange(q, d) %>% group_by(q) %>% slice_head(n = K_USE) %>%
    group_modify(function(x, key) {
      w <- 1 / pmax(x$d, 5)^2; dac <- ref$DAC[x$j]
      score <- sapply(dac, function(a) sum(w[abs(dac - a) < JUNC]))
      a <- dac[which.max(score)]; k <- abs(dac - a) < JUNC
      tibble(nn_dist_m = x$d[1], n_wet = nrow(x), n_used = sum(k), max_used_dist_m = max(x$d[k]),
             share_other_junction = mean(!k), weight_share = sum(w[k]) / sum(w),
             DAC = sum(w[k] * dac[k]) / sum(w[k]), Dm = sum(w[k] * ref$Dm[x$j[k]]) / sum(w[k]),
             Hab = names(which.max(tapply(w[k], ref$Hab[x$j[k]], sum))),
             neighbours = paste(ref$StationCode[x$j[k]], collapse = ";"))
    }) %>% ungroup()
}

# --- leave-one-out check -------------------------------------------------------
pr  <- pairs(xy_r, self = TRUE)
loo <- interp(pr) %>% mutate(eD = abs(DAC - ref$DAC[q]), eM = abs(Dm - ref$Dm[q]), eH = Hab != ref$Hab[q])
xe  <- interp(pr %>% filter(ref$src[q] != "v7.4_WY2017_2021", ref$src[j] == "v7.4_WY2017_2021")) %>%
  mutate(eD = abs(DAC - ref$DAC[q]), eM = abs(Dm - ref$Dm[q]), eH = Hab != ref$Hab[q])
rep <- function(e, lab) cat(sprintf("%-38s n=%4d  |eDAC| med %4.0f p90 %4.0f  junction miss %.1f%%  |eDm| med %4.0f p90 %4.0f  habitat miss %.1f%%\n",
  lab, nrow(e), median(e$eD), quantile(e$eD, .9), 100 * mean(e$eD > 1000), median(e$eM), quantile(e$eM, .9), 100 * mean(e$eH)))
rep(loo, "leave-one-out, all references")
rep(xe,  "delivered 2026 from WY2017-21 only")

# --- targets -----------------------------------------------------------------
it  <- interp(pairs(xy_t))
res <- tgt %>% mutate(q = row_number()) %>% left_join(it, by = "q") %>% select(-q) %>%
  mutate(distance_source = case_when(
    is.na(DAC) | weight_share < SPLIT        ~ "pending_gis",
    n_used == 1 | nn_dist_m > WEAK_D         ~ "interpolated_weak",
    TRUE                                     ~ "interpolated"),
    across(c(DAC, Dm), ~ ifelse(distance_source == "pending_gis", NA, .x)),
    Hab = ifelse(distance_source == "pending_gis", NA, Hab))
cat("\ntargets:\n"); print(table(res$reason, res$distance_source))
print(res %>% filter(distance_source != "interpolated") %>%
        select(StationCode, reason, distance_source, nn_dist_m, n_wet, n_used, weight_share), row.names = FALSE)

# --- one table of every WY2022-25 study-area station ---------------------------
out <- bind_rows(
  deliv %>% transmute(StationCode, Station_Latitude = lat, Station_Longitude = lon,
                      DistanceAlongChannel = DAC, Distance_m = Dm, Habitat2020 = Hab,
                      distance_source = src),
  res %>% transmute(StationCode, Station_Latitude = lat, Station_Longitude = lon,
                    DistanceAlongChannel = round(DAC, 2), Distance_m = round(Dm, 2), Habitat2020 = Hab,
                    distance_source, gis_issue = reason, nn_dist_m = round(nn_dist_m, 1), n_used,
                    max_used_dist_m = round(max_used_dist_m, 1), neighbours_used = neighbours)) %>%
  arrange(StationCode)
stopifnot(!anyDuplicated(out$StationCode), nrow(out) == 857 + 216)
if (DRY) { cat("DRY run: nothing written\n"); quit(save = "no") }
write.csv(out, OUT, row.names = FALSE, na = "")
cat("\nwrote", OUT, nrow(out), "stations\n"); print(table(out$distance_source))
