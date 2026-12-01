# =============================================================================
# skt_00_download_turbidity.R
# -----------------------------------------------------------------------------
# Downloads continuous turbidity at every CDEC and USGS station in the Spring
# Kodiak Trawl (SKT) footprint (Suisun Bay / Grizzly Bay / Honker Bay /
# Carquinez-Martinez / lower Sacramento-San Joaquin), Nov 2016 - Jun 2021, and
# reduces each series to one value per station per day:
#   appendix_skt_kodiak_trawl/data/skt_turbidity_daily_stations.csv
#   appendix_skt_kodiak_trawl/data/skt_turbidity_station_meta.csv
#
# SKT turbidity is missing (NA) for every WY2017-2021 tow in
# All_Surveys_Combined_v7.3.csv; skt_catch_models.Rmd fills it from this table.
#
# Sources (station searches run 2026-11-29 on a box around the 16 SKT stations):
#   * CDEC sensor 27  (TURB W, NTU, event data, DWR):  15 stations
#   * CDEC sensor 221 (TURB WF, FNU, event data):       BDL, GZM, C31, C24 with data
#     (MIT/MIB/PCS/MEI/GZS/M13/MLX returned no values for this window)
#   * USGS sensor 63680 (FNU, instantaneous):           Mallard Is 11185185,
#     Van Sickle Is 11455508, Benicia Br 11455780, Grizzly Bay at Suisun Sl
#     380631122032201 -- via the USGS Water Data OGC API (the legacy NWIS
#     waterservices endpoints return 503; NWIS is being retired).
#   No turbidity station operated west of Benicia/Martinez (Carquinez Strait,
#   Napa River mouth, San Pablo Bay) in WY2017-2021: Carquinez Br 11455820
#   starts Aug 2021.
#
# Daily value = MEDIAN of the day's readings (PST, the CDEC clock), which is
# robust to the single-reading fouling spikes these sondes produce. Readings < 0
# or > 2000 are dropped as sensor errors (same screen as appendix A08). Days with
# < 12 readings are dropped.
#
# Cost: ~5-10 min (network). Raw downloads (~120 MB) are deleted at the end
# unless keep_raw = TRUE; the daily table is the only thing the notebook reads.
# Run from the repository root:  Rscript appendix_skt_kodiak_trawl/skt_00_download_turbidity.R
# =============================================================================

suppressMessages({library(tidyverse); library(lubridate)})

keep_raw <- FALSE
RAW_CDEC <- "appendix_skt_kodiak_trawl/web_downloads/cdec_turbidity"
RAW_USGS <- "appendix_skt_kodiak_trawl/web_downloads/usgs_turbidity"
OUT_DIR  <- "appendix_skt_kodiak_trawl/data"
for (d in c(RAW_CDEC, RAW_USGS, OUT_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

START <- as.Date("2016-11-01"); END <- as.Date("2021-06-30")

# ---- station metadata (coordinates from the CDEC / USGS station searches) ----
meta <- tribble(
  ~station,            ~source, ~sensor, ~unit, ~lon,         ~lat,       ~name,
  "HUN",               "CDEC",  27,  "NTU", -122.052700, 38.156000, "Hunter Cut at Montezuma Slough",
  "MAL",               "CDEC",  27,  "NTU", -121.920090, 38.042805, "Sacramento R at Mallard Island",
  "CSE",               "CDEC",  27,  "NTU", -121.850100, 38.074000, "Collinsville on Sacramento R",
  "SSI",               "CDEC",  27,  "NTU", -121.761736, 38.074097, "Sacramento R nr Sherman Island",
  "RYC",               "CDEC",  27,  "NTU", -121.995878, 38.083971, "Suisun Bay - Cutoff near Ryer",
  "GZL",               "CDEC",  27,  "NTU", -122.038117, 38.124250, "Grizzly Bay",
  "HSL",               "CDEC",  27,  "NTU", -122.024000, 38.222200, "Hill Slough",
  "GZB",               "CDEC",  27,  "NTU", -122.007582, 38.123145, "Grizzly Bay Buoy",
  "MSL",               "CDEC",  27,  "NTU", -121.887200, 38.093400, "Montezuma Slough at Roaring R",
  "HON",               "CDEC",  27,  "NTU", -121.939200, 38.072400, "Honker Bay",
  "MRZ",               "CDEC",  27,  "NTU", -122.140488, 38.027637, "Martinez",
  "ANH",               "CDEC",  27,  "NTU", -121.802963, 38.017830, "San Joaquin R at Antioch",
  "VOL",               "CDEC",  27,  "NTU", -122.046000, 38.181000, "Volanti (Suisun Marsh)",
  "GOD",               "CDEC",  27,  "NTU", -122.081200, 38.123800, "Godfather II on Suisun Slough",
  "NSL",               "CDEC",  27,  "NTU", -121.888100, 38.122100, "National Steel (Montezuma Sl)",
  "BDL",               "CDEC",  221, "FNU", -121.970800, 38.186900, "Beldon Landing",
  "GZM",               "CDEC",  221, "FNU", -122.060196, 38.141304, "Grizzly Bay at head of Montezuma Sl buoy",
  "C31",               "CDEC",  221, "FNU", -121.887550, 38.049530, "Suisun Bay at Van Sickle Island (CDEC)",
  "C24",               "CDEC",  221, "FNU", -121.954292, 38.055096, "Suisun Bay at Channel Marker 24A (CDEC)",
  "USGS-11185185",     "USGS",  63680, "FNU", -121.9202374, 38.04269787, "Suisun Bay at Mallard Island",
  "USGS-11455508",     "USGS",  63680, "FNU", -121.88755,   38.04953056, "Suisun Bay at Van Sickle Island",
  "USGS-11455780",     "USGS",  63680, "FNU", -122.1266323, 38.04492057, "Suisun Bay at Benicia Bridge",
  "USGS-380631122032201","USGS", 63680, "FNU", -122.0559806, 38.10853056, "Grizzly Bay at Suisun Slough nr Avon"
)

# ---- CDEC -----------------------------------------------------------------------
cdec_url <- function(st, sensor)
  sprintf(paste0("https://cdec.water.ca.gov/dynamicapp/req/CSVDataServlet?",
                 "Stations=%s&SensorNums=%d&dur_code=E&Start=%s&End=%s"),
          st, sensor, START, END)

read_cdec <- function(f) {
  read_csv(f, col_types = cols(.default = col_character())) %>%
    transmute(dt    = as.POSIXct(`DATE TIME`, format = "%Y%m%d %H%M", tz = "Etc/GMT+8"),
              value = suppressWarnings(as.numeric(VALUE)))
}

cdec_daily <- meta %>% filter(source == "CDEC") %>% pmap_dfr(function(station, sensor, ...) {
  f <- file.path(RAW_CDEC, sprintf("%s_%d_E.csv", station, sensor))
  if (!file.exists(f) || file.size(f) < 200) {
    message("downloading CDEC ", station, " sensor ", sensor)
    download.file(cdec_url(station, sensor), f, quiet = TRUE, mode = "wb")
  }
  read_cdec(f) %>% mutate(station = station)
})

# ---- USGS (OGC API, paged by month) ----------------------------------------------
usgs_month <- function(site, m_start) {
  m_end <- m_start %m+% months(1)
  f <- file.path(RAW_USGS, sprintf("%s_%s.csv", site, format(m_start, "%Y%m")))
  if (!file.exists(f) || file.size(f) < 100) {
    url <- sprintf(paste0("https://api.waterdata.usgs.gov/ogcapi/v0/collections/continuous/items?",
                          "f=csv&monitoring_location_id=%s&parameter_code=63680&",
                          "datetime=%sT00:00:00Z/%sT00:00:00Z&limit=50000"),
                   site, m_start, m_end)
    ok <- tryCatch({download.file(url, f, quiet = TRUE, mode = "wb"); TRUE},
                   error = function(e) FALSE)
    if (!ok) return(NULL)
  }
  x <- tryCatch(read_csv(f, col_types = cols(.default = col_character())),
                error = function(e) NULL)
  if (is.null(x) || !nrow(x)) return(NULL)
  x
}

usgs_sites  <- meta$station[meta$source == "USGS"]
month_seq   <- seq(floor_date(START, "month"), floor_date(END, "month"), by = "month")
usgs_raw <- map_dfr(usgs_sites, function(s) {
  message("downloading USGS ", s)
  map_dfr(month_seq, ~ usgs_month(s, .x))
})

# Several USGS sites carry an upper and a lower sonde (separate time_series_id). Use
# the series with the most readings per site (the near-surface "primary" series for
# Benicia; the only series elsewhere) so one sonde depth is used throughout.
usgs_primary <- usgs_raw %>% count(monitoring_location_id, time_series_id) %>%
  group_by(monitoring_location_id) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup()
usgs_daily <- usgs_raw %>%
  semi_join(usgs_primary, by = c("monitoring_location_id", "time_series_id")) %>%
  transmute(station = monitoring_location_id,
            dt      = with_tz(ymd_hms(time, quiet = TRUE), "Etc/GMT+8"),
            value   = suppressWarnings(as.numeric(value)))

# ---- daily reduction -------------------------------------------------------------
daily <- bind_rows(cdec_daily, usgs_daily) %>%
  filter(!is.na(dt), !is.na(value), value >= 0, value <= 2000) %>%
  mutate(date = as.Date(dt, tz = "Etc/GMT+8")) %>%
  filter(date >= START, date <= END) %>%
  group_by(station, date) %>%
  summarise(turbidity = median(value), n_readings = n(), .groups = "drop") %>%
  filter(n_readings >= 12) %>%
  left_join(meta %>% select(station, source, unit), by = "station")

write_csv(daily, file.path(OUT_DIR, "skt_turbidity_daily_stations.csv"))
write_csv(meta %>% semi_join(daily, by = "station"),
          file.path(OUT_DIR, "skt_turbidity_station_meta.csv"))

cat("\nDays with data, by station and water year:\n")
print(daily %>% mutate(wy = year(date) + (month(date) >= 10)) %>%
        count(station, wy) %>% pivot_wider(names_from = wy, values_from = n, values_fill = 0),
      n = 40)

if (!keep_raw) unlink(c(RAW_CDEC, RAW_USGS), recursive = TRUE)
cat("DONE\n")
