# =============================================================================
# 04_map_gis_delivery_gaps_20261206.R
# QC map of the 2026-12-06 GIS delivery: which WY2022-25 EDSM stations got distances, which
# did not, against the WY2017-21 modelled stations. Basemap = cached TIGER hydrography
# (data/spatial/delta_hydro_tiger.rds, same as habitat_edge_maps.Rmd).
# Writes gis_handoff_edsm/qc_20261206/map_gis_delivery_gaps.png (QC preview, not a paper figure).
# =============================================================================
suppressMessages({library(dplyr); library(ggplot2); library(sf)})
OUT <- "gis_handoff_edsm/qc_20261206/map_gis_delivery_gaps.png"
if (file.exists(OUT)) stop(OUT, " exists -- refusing to overwrite")
hydro <- readRDS("data/spatial/delta_hydro_tiger.rds")
g    <- read.csv("gis_handoff_edsm/EDSM_Dist_waterbody20261206.csv")
pts  <- read.csv("gis_handoff_edsm/EDSM_WY2022_2025_unique_points_for_GIS.csv")
miss <- read.csv("gis_handoff_edsm/qc_20261206/missing_near_modelled_stations.csv")
rte  <- read.csv("gis_handoff_edsm/qc_20261206/single_row_route_outliers.csv")
old  <- read.csv("data/tow_12_6_edsm_wq_nona_v7.4.csv") %>%
  distinct(lon = Station_Longitude, lat = Station_Latitude)

pts <- pts %>% mutate(class = case_when(
  StationCode %in% rte$StationCode       ~ "4 GIS value, wrong route (11)",
  StationCode %in% g$Station_Code        ~ "1 GIS values delivered",
  StationCode %in% miss$StationCode      ~ "3 MISSING, <250 m from a modelled station",
  in_wy1721_extent                       ~ "2 no GIS row, inside box (likely outside study area)",
  TRUE                                   ~ "0 outside box (not requested)"))
n <- table(pts$class)
lab <- setNames(sprintf("%s (n = %d)", sub("^\\d ", "", names(n)), as.integer(n)), names(n))
lab["4 GIS value, wrong route (11)"] <- "GIS value, wrong channel route (n = 11)"
cols <- c("0 outside box (not requested)" = "grey60",
          "1 GIS values delivered" = "#0072B2",
          "2 no GIS row, inside box (likely outside study area)" = "#E69F00",
          "3 MISSING, <250 m from a modelled station" = "#D55E00",
          "4 GIS value, wrong channel route (11)" = "#CC79A7")
names(cols)[5] <- "4 GIS value, wrong route (11)"
pts <- pts %>% arrange(class)
bb <- st_bbox(hydro)

p <- ggplot() +
  geom_sf(data = hydro, fill = "white", colour = NA) +
  geom_point(data = old, aes(lon, lat, shape = "WY2017-21 modelled station"),
             colour = "black", size = 2.2, stroke = .3) +
  geom_point(data = pts, aes(Station_Longitude, Station_Latitude, colour = class),
             size = ifelse(pts$class %in% names(cols)[c(4, 5)], 1.6, 1.0), alpha = .9) +
  scale_shape_manual(NULL, values = c("WY2017-21 modelled station" = 1)) +
  scale_colour_manual("WY2022-25 stations", values = cols, labels = lab) +
  coord_sf(xlim = c(bb["xmin"], -121.55), ylim = c(bb["ymin"], bb["ymax"]), expand = FALSE) +
  labs(x = NULL, y = NULL,
       title = "GIS delivery 2026-12-06: WY2022-25 EDSM stations with and without distance values",
       subtitle = "Open black circles = WY2017-21 stations in the EDSM model frame. Basemap covers the study area only (east of -121.68 is blank).") +
  guides(colour = guide_legend(override.aes = list(size = 3), order = 1, ncol = 2), shape = guide_legend(order = 2)) +
  theme_bw(base_size = 10) +
  theme(panel.background = element_rect(fill = "#dcdcdc"), panel.grid = element_blank(),
        legend.position = "bottom", legend.box = "vertical", legend.text = element_text(size = 8))
ggsave(OUT, p, width = 12, height = 7.5, dpi = 200)
cat("wrote", OUT, "\n"); print(table(pts$class))
cat("pts east of basemap among classes 2-4:", sum(pts$Station_Longitude > -121.68 & substr(pts$class,1,1) %in% 2:4), "\n")
