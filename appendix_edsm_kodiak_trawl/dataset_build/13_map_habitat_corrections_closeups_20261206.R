# =============================================================================
# 13_map_habitat_corrections_closeups_20261206.R
# Close-up maps of the two areas the user boxed on the habitat map (2026-12-06), showing the
# PROPOSED Habitat2020 corrections (not yet written to any table) so the user can confirm them:
#   east box: 25-23-SM01, 25-49-SM03, 25-48-SM08, 24-24-SM03 Distributary -> Terminal
#             (25-19-SM05 already Terminal); delivered 25-29-SM03, 23-30-SM03 (Distributary) flagged
#   west box: 25-20-SM01 Terminal -> Distributary (25-31-SM02, 24-21-SM04 stay Terminal)
# Every station in view is drawn, coloured by (proposed) type; labelled ones are the subject.
# Writes gis_handoff_edsm/EDSM_habitat_closeup_east_20261206.png and ..._west_20261206.png
# =============================================================================
suppressMessages({library(dplyr); library(ggplot2); library(sf); library(ggrepel)})
OUTS <- c(east = "gis_handoff_edsm/EDSM_habitat_closeup_east_20261206.png",
          west = "gis_handoff_edsm/EDSM_habitat_closeup_west_20261206.png")
if (any(file.exists(OUTS))) stop("outputs exist -- refusing to overwrite")
hydro <- readRDS("data/spatial/delta_hydro_tiger.rds")
st <- read.csv("gis_handoff_edsm/superseded_20261206/EDSM_WY2022_2025_station_distances_20261206_v2.csv", stringsAsFactors = FALSE)
to_term <- c("25-23-SM01", "25-49-SM03", "25-48-SM08", "24-24-SM03")
to_dist <- c("25-20-SM01")
keep    <- c("25-19-SM05", "25-31-SM02", "24-21-SM04")
query   <- c("25-29-SM03", "23-30-SM03")
st <- st %>% mutate(
  old_hab = Habitat2020,
  Habitat2020 = case_when(StationCode %in% to_term ~ "Terminal", StationCode %in% to_dist ~ "Distributary", TRUE ~ Habitat2020),
  role = case_when(StationCode %in% c(to_term, to_dist) ~ "Interpolated: proposed change",
                   StationCode %in% keep  ~ "Interpolated: unchanged",
                   StationCode %in% query ~ "Delivered: questionable",
                   TRUE ~ "Other stations"),
  lab = case_when(role == "Interpolated: proposed change" ~ sprintf("%s\n%s -> %s", StationCode, old_hab, Habitat2020),
                  role %in% c("Interpolated: unchanged", "Delivered: questionable") ~ sprintf("%s\n%s", StationCode, Habitat2020),
                  TRUE ~ NA_character_))
cols   <- c(Shoal = "#56B4E9", Distributary = "#E69F00", Terminal = "#009E73")
shapes <- c("Interpolated: proposed change" = 24, "Interpolated: unchanged" = 25, "Delivered: questionable" = 22, "Other stations" = 21)
sizes  <- c("Interpolated: proposed change" = 4, "Interpolated: unchanged" = 3.5, "Delivered: questionable" = 4, "Other stations" = 1.8)
win <- list(east = list(x = c(-121.955, -121.905), y = c(38.160, 38.205), t = "East box: slough north of Montezuma Slough"),
            west = list(x = c(-122.060, -122.028), y = c(38.183, 38.201), t = "West box: upper Suisun Slough"))
for (w in names(win)) {
  z <- win[[w]]
  d <- st %>% filter(between(Station_Longitude, z$x[1], z$x[2]), between(Station_Latitude, z$y[1], z$y[2])) %>%
    mutate(role = factor(role, names(shapes))) %>% arrange(desc(role))
  p <- ggplot() +
    geom_sf(data = hydro, fill = "white", colour = NA) +
    geom_point(data = d, aes(Station_Longitude, Station_Latitude, fill = Habitat2020, shape = role, size = role), colour = "black", stroke = .5) +
    geom_label_repel(data = filter(d, !is.na(lab)), aes(Station_Longitude, Station_Latitude, label = lab), size = 3, box.padding = .9,
                     min.segment.length = 0, max.overlaps = Inf, seed = 3, fill = alpha("white", .9)) +
    scale_fill_manual("Waterbody type\n(proposed)", values = cols) +
    scale_shape_manual(NULL, values = shapes, drop = FALSE) + scale_size_manual(NULL, values = sizes, drop = FALSE) +
    coord_sf(xlim = z$x, ylim = z$y, expand = FALSE) +
    guides(fill = guide_legend(override.aes = list(shape = 21, size = 4)), shape = guide_legend(override.aes = list(fill = "grey70"))) +
    labs(x = NULL, y = NULL, title = z$t, subtitle = "Triangles up = interpolated, type changed (old -> new); triangles down = interpolated, unchanged; squares = delivered, questioned; circles = other stations") +
    theme_bw(base_size = 11) +
    theme(panel.background = element_rect(fill = "#dcdcdc"), panel.grid = element_blank(), legend.position = "right",
          plot.subtitle = element_text(size = 8.5))
  ggsave(OUTS[[w]], p, width = 10, height = 9, dpi = 200)
  cat("wrote", OUTS[[w]], "-", nrow(d), "stations in view\n")
}
