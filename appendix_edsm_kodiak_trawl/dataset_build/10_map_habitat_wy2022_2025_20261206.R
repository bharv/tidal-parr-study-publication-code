# =============================================================================
# 10_map_habitat_wy2022_2025_20261206.R
# Habitat2020 (waterbody type) of every WY2022-25 study-area EDSM station, for an eyeball
# check by the user: colour = waterbody type, shape = where the value came from
# (GIS delivery / interpolated / pending). Interpolated stations drawn larger with a black edge.
# Writes gis_handoff_edsm/qc_20261206/habitat_wy2022_2025_map.png
# =============================================================================
suppressMessages({library(dplyr); library(ggplot2); library(sf)})
OUT <- "gis_handoff_edsm/qc_20261206/habitat_wy2022_2025_map.png"
if (file.exists(OUT)) stop(OUT, " exists -- refusing to overwrite")
hydro <- readRDS("data/spatial/delta_hydro_tiger.rds")
st <- read.csv("gis_handoff_edsm/superseded_20261206/EDSM_WY2022_2025_station_distances_20261206.csv") %>%
  mutate(src = case_when(grepl("^gis_", distance_source) ~ "GIS delivery",
                         distance_source == "interpolated" ~ "Interpolated",
                         distance_source == "interpolated_weak" ~ "Interpolated (weak)",
                         TRUE ~ "Pending (no value)"),
         Habitat2020 = ifelse(is.na(Habitat2020) | Habitat2020 == "", "none", Habitat2020),
         src = factor(src, c("GIS delivery", "Interpolated", "Interpolated (weak)", "Pending (no value)"))) %>%
  arrange(src)
n <- table(st$src); h <- table(st$Habitat2020[st$src != "Pending (no value)"], st$src[st$src != "Pending (no value)"])
print(h)
cols <- c(Shoal = "#56B4E9", Distributary = "#E69F00", Terminal = "#009E73", none = "black")
p <- ggplot() +
  geom_sf(data = hydro, fill = "white", colour = NA) +
  geom_point(data = filter(st, src == "GIS delivery"), aes(Station_Longitude, Station_Latitude, colour = Habitat2020, shape = src), size = 1.3) +
  geom_point(data = filter(st, src != "GIS delivery"), aes(Station_Longitude, Station_Latitude, fill = Habitat2020, shape = src),
             size = 2.6, colour = "black", stroke = .5) +
  scale_colour_manual("Waterbody type", values = cols, aesthetics = c("colour", "fill"), breaks = c("Shoal", "Distributary", "Terminal")) +
  scale_shape_manual("Source", values = c("GIS delivery" = 16, "Interpolated" = 24, "Interpolated (weak)" = 25, "Pending (no value)" = 4),
                     labels = sprintf("%s (n = %d)", names(n), as.integer(n)), drop = FALSE) +
  coord_sf(xlim = c(-122.36, -121.72), ylim = c(38.00, 38.23), expand = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 3, shape = 16)), fill = "none",
         shape = guide_legend(override.aes = list(size = 3, fill = "grey60"))) +
  labs(x = NULL, y = NULL, title = "Waterbody type (Habitat2020) of WY2022-25 EDSM stations",
       subtitle = "Small dots = GIS delivery; outlined triangles = interpolated from neighbours (weighted vote of neighbours' type); X = pending") +
  theme_bw(base_size = 11) +
  theme(panel.background = element_rect(fill = "#dcdcdc"), panel.grid = element_blank(), legend.position = "bottom", legend.box = "vertical")
ggsave(OUT, p, width = 13, height = 7.5, dpi = 220)
cat("wrote", OUT, "\n")
