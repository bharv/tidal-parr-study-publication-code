# =============================================================================
# 06_map_missing_for_gis_20261206.R
# Map to send to the GIS person with EDSM_WY2022_2025_missing_points_for_GIS_20261206.csv:
# red = the 205 stations in that list, blue = stations already delivered, pink = delivered
# but on the wrong channel route.
# Writes gis_handoff_edsm/EDSM_WY2022_2025_missing_points_map_20261206.png
# =============================================================================
suppressMessages({library(dplyr); library(ggplot2); library(sf)})
OUT <- "gis_handoff_edsm/EDSM_WY2022_2025_missing_points_map_20261206.png"
if (file.exists(OUT)) stop(OUT, " exists -- refusing to overwrite")
hydro <- readRDS("data/spatial/delta_hydro_tiger.rds")
g    <- read.csv("gis_handoff_edsm/EDSM_Dist_waterbody20261206.csv")
pts  <- read.csv("gis_handoff_edsm/EDSM_WY2022_2025_unique_points_for_GIS.csv")
miss <- read.csv("gis_handoff_edsm/EDSM_WY2022_2025_missing_points_for_GIS_20261206.csv")
rte  <- read.csv("gis_handoff_edsm/qc_20261206/single_row_route_outliers.csv")
k <- c(del = "Distances delivered", rte = "Delivered, wrong channel route", mis = "MISSING: please add (list sent)")
pts <- pts %>% mutate(class = case_when(StationCode %in% miss$StationCode ~ k[["mis"]],
                                        StationCode %in% rte$StationCode  ~ k[["rte"]],
                                        StationCode %in% g$Station_Code   ~ k[["del"]])) %>%
  filter(!is.na(class)) %>% mutate(class = factor(class, k)) %>% arrange(class)
n <- table(pts$class)
cols <- setNames(c("#0072B2", "#CC79A7", "#D55E00"), k)
p <- ggplot() +
  geom_sf(data = hydro, fill = "white", colour = NA) +
  geom_point(data = pts, aes(Station_Longitude, Station_Latitude, colour = class),
             size = ifelse(pts$class == k[["mis"]], 1.8, 1.0)) +
  scale_colour_manual("WY2022-25 EDSM stations", values = cols,
                      labels = sprintf("%s (n = %d)", names(n), as.integer(n))) +
  coord_sf(xlim = c(-122.40, -121.70), ylim = c(37.99, 38.23), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "EDSM WY2022-25 stations missing distance / waterbody values",
       subtitle = "Red points = rows in EDSM_WY2022_2025_missing_points_for_GIS_20261206.csv") +
  guides(colour = guide_legend(override.aes = list(size = 3), order = 1)) +
  theme_bw(base_size = 11) +
  theme(panel.background = element_rect(fill = "#dcdcdc"), panel.grid = element_blank(),
        legend.position = "bottom", legend.box = "vertical")
ggsave(OUT, p, width = 11, height = 6.5, dpi = 200)
cat("wrote", OUT, "\n"); print(n)
cat("red points outside the map frame:", sum(miss$Station_Longitude < -122.40 | miss$Station_Longitude > -121.70 |
                                             miss$Station_Latitude < 37.99 | miss$Station_Latitude > 38.23), "\n")
