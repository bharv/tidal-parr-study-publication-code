# =============================================================================
# 11_map_weak_sites_overview_20261206.R
# Whole-study-area map with only the 2 pending + 3 weak-interpolation stations, labelled,
# so their locations can be seen in context.
# Writes gis_handoff_edsm/EDSM_weak_sites_overview_map_20261206.png
# =============================================================================
suppressMessages({library(dplyr); library(ggplot2); library(sf); library(ggrepel)})
OUT <- "gis_handoff_edsm/EDSM_weak_sites_overview_map_20261206.png"
if (file.exists(OUT)) stop(OUT, " exists -- refusing to overwrite")
hydro <- readRDS("data/spatial/delta_hydro_tiger.rds")
st <- read.csv("gis_handoff_edsm/superseded_20261206/EDSM_WY2022_2025_station_distances_20261206.csv") %>%
  filter(distance_source %in% c("pending_gis", "interpolated_weak")) %>%
  mutate(status = ifelse(distance_source == "pending_gis", "Pending (not interpolated)", "Weak interpolation"),
         lab = sprintf("%s\n%s", StationCode, ifelse(distance_source == "pending_gis", "pending",
                       sprintf("%.0f / %.0f / %s", DistanceAlongChannel, Distance_m, Habitat2020))))
p <- ggplot() +
  geom_sf(data = hydro, fill = "white", colour = NA) +
  geom_point(data = st, aes(Station_Longitude, Station_Latitude, fill = status), shape = 23, size = 4, colour = "black") +
  geom_label_repel(data = st, aes(Station_Longitude, Station_Latitude, label = lab), size = 3.2, box.padding = 1.2,
                   min.segment.length = 0, seed = 2, fill = alpha("white", .9)) +
  scale_fill_manual(NULL, values = c("Pending (not interpolated)" = "#D55E00", "Weak interpolation" = "#CC79A7")) +
  coord_sf(xlim = c(-122.36, -121.72), ylim = c(38.00, 38.23), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "WY2022-25 EDSM stations with pending or weak distance values",
       subtitle = "Label: station code, then DistanceAlongChannel / Distance_m / Habitat2020 where interpolated") +
  theme_bw(base_size = 11) +
  theme(panel.background = element_rect(fill = "#dcdcdc"), panel.grid = element_blank(), legend.position = "bottom")
ggsave(OUT, p, width = 13, height = 7, dpi = 220)
cat("wrote", OUT, "\n")
