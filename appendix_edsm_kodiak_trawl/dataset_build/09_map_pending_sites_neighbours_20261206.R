# =============================================================================
# 09_map_pending_sites_neighbours_20261206.R
# One panel per station the interpolation could not resolve (pending_gis) or resolved weakly
# (interpolated_weak), showing its 10 nearest known stations within 900 m, each labelled with a
# letter + StationCode + DistanceAlongChannel / Distance_m / Habitat2020. Lines from the target:
# solid = straight line lies over water (TIGER + 10 m), dashed = crosses land.
# For the user to pick neighbours to interpolate between by hand.
# Writes gis_handoff_edsm/qc_20261206/pending_sites_neighbours_map.png and
#        gis_handoff_edsm/qc_20261206/pending_sites_neighbours.csv (the lettered neighbours).
# =============================================================================
suppressMessages({library(dplyr); library(sf); library(ggplot2); library(ggrepel); library(patchwork)})
sf_use_s2(FALSE)
PNG <- "gis_handoff_edsm/qc_20261206/pending_sites_neighbours_map.png"
CSV <- "gis_handoff_edsm/qc_20261206/pending_sites_neighbours.csv"
if (file.exists(PNG) || file.exists(CSV)) stop("outputs exist -- refusing to overwrite")
UTM <- 32610; RAD <- 900; KN <- 10
st <- read.csv("gis_handoff_edsm/superseded_20261206/EDSM_WY2022_2025_station_distances_20261206.csv")
old <- read.csv("data/All_Surveys_Combined_v7.4.csv") %>% filter(Survey == "EDSM") %>%
  distinct(StationCode, Station_Latitude, Station_Longitude, DistanceAlongChannel, Distance_m, Habitat2020) %>%
  mutate(distance_source = "v7.4_WY2017_2021")
ref <- bind_rows(old, st %>% filter(grepl("^gis_", distance_source)) %>%
                   select(StationCode, Station_Latitude, Station_Longitude, DistanceAlongChannel, Distance_m, Habitat2020, distance_source))
tg  <- st %>% filter(distance_source %in% c("pending_gis", "interpolated_weak")) %>%
  mutate(o = ifelse(distance_source == "pending_gis", 1, 2)) %>% arrange(o, StationCode)
to_sf <- function(d) st_transform(st_as_sf(d, coords = c("Station_Longitude", "Station_Latitude"), crs = 4326, remove = FALSE), UTM)
rs <- to_sf(ref); ts <- to_sf(tg)
water <- readRDS("data/spatial/delta_hydro_tiger.rds") %>% st_transform(UTM) %>% st_make_valid() %>% st_union()
wbuf  <- st_buffer(water, 10)
xr <- unname(st_coordinates(rs)); xt <- unname(st_coordinates(ts))

nb_all <- list(); panels <- list()
for (i in seq_len(nrow(tg))) {
  d <- sqrt((xr[, 1] - xt[i, 1])^2 + (xr[, 2] - xt[i, 2])^2)
  j <- order(d)[seq_len(KN)]; j <- j[d[j] <= RAD]
  segs <- st_sfc(lapply(j, function(k) st_linestring(rbind(xt[i, ], xr[k, ]))), crs = UTM)
  nb <- ref[j, ] %>% mutate(target = tg$StationCode[i], letter = LETTERS[seq_along(j)], dist_m = round(d[j]),
                            over_water = as.vector(st_covered_by(segs, wbuf, sparse = FALSE)),
                            x = xr[j, 1], y = xr[j, 2])
  nb_all[[i]] <- nb
  win <- st_as_sfc(st_bbox(c(xmin = xt[i, 1] - RAD, ymin = xt[i, 2] - RAD, xmax = xt[i, 1] + RAD, ymax = xt[i, 2] + RAD), crs = st_crs(UTM)))
  wclip <- suppressWarnings(st_intersection(water, win))
  lines <- st_sf(over_water = ifelse(nb$over_water, "over water", "crosses land"), geometry = segs)
  sub <- if (tg$distance_source[i] == "pending_gis") "PENDING (not interpolated)" else
    sprintf("WEAK: interpolated %.0f / %.0f / %s", tg$DistanceAlongChannel[i], tg$Distance_m[i], tg$Habitat2020[i])
  panels[[i]] <- ggplot() +
    geom_sf(data = wclip, fill = "white", colour = NA) +
    geom_sf(data = lines, aes(linetype = over_water), colour = "grey40", linewidth = .3) +
    geom_point(data = nb, aes(x, y), colour = "#0072B2", size = 1.8) +
    geom_point(data = data.frame(x = xt[i, 1], y = xt[i, 2]), aes(x, y), colour = "#D55E00", size = 4, shape = 18) +
    geom_label_repel(data = nb, aes(x, y, label = sprintf("%s %s\n%.0f / %.0f / %s", letter, StationCode,
                     DistanceAlongChannel, Distance_m, substr(Habitat2020, 1, 4))),
                     size = 2.1, label.padding = .12, min.segment.length = 0, max.overlaps = Inf, seed = 1,
                     fill = alpha("white", .85)) +
    scale_linetype_manual(NULL, values = c("over water" = "solid", "crosses land" = "22"), guide = "none") +
    coord_sf(crs = UTM, datum = NA, xlim = xt[i, 1] + c(-RAD, RAD), ylim = xt[i, 2] + c(-RAD, RAD), expand = FALSE) +
    labs(x = NULL, y = NULL, title = sprintf("%s  (%s)", tg$StationCode[i], ifelse(tg$gis_issue[i] == "missing_from_delivery", "missing from delivery", "wrong route in delivery")), subtitle = sub) +
    theme_bw(base_size = 8) +
    theme(panel.background = element_rect(fill = "#dcdcdc"), panel.grid = element_blank(), legend.position = "bottom",
          plot.title = element_text(face = "bold"))
}
p <- wrap_plots(panels, ncol = 3, guides = "collect") +
  plot_annotation(title = "Unresolved and weak WY2022-25 stations (red diamond) and their 10 nearest known stations (blue, within 900 m)",
                  subtitle = "Labels: letter, station code, DistanceAlongChannel / Distance_m / Habitat2020 (m). Panels are 1.8 x 1.8 km. Solid line = straight line over water; dashed = crosses land.") &
  theme(legend.position = "bottom")
ggsave(PNG, p, width = 14, height = 10, dpi = 200)
write.csv(bind_rows(nb_all) %>% select(target, letter, StationCode, dist_m, over_water, DistanceAlongChannel, Distance_m,
                                       Habitat2020, distance_source, Station_Latitude, Station_Longitude), CSV, row.names = FALSE)
cat("wrote", PNG, "and", CSV, "\n")
