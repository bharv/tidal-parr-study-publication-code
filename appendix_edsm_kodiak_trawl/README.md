# Appendix: EDSM Kodiak trawl, TPS years (WY2018–2021) vs full record (WY2017–2025)

The main-text EDSM catch models (fits 0–21) are fitted to WY2018–2021, the TPS sampling years.
This appendix refits the same model set, priors and sampler settings to every EDSM Kodiak-trawl tow
from WY2017 to WY2025 (December–June; 7,985 tows, 612 measured Chinook < 75 mm) and compares the
two. Kodiak trawl only; EDSM's 20-mm net is never used. Salinity/temperature fits (22–26) are
defined in the runner but were not fitted for this appendix.

Run everything from the **repository root**. Existing fits and caches are never overwritten.

## Files

| file | what it does |
|---|---|
| `edsm_appendix_writeup_full_record.Rmd` | **the appendix text** (knits to Word): suggested main-text wording, data, Tables S1–S3, Figs. S1–S5, interpretation, diagnostics. Reads only the tables in `data/`, `fits/`, `cache/` and the previews in `comparison_figs/png_previews/`; no fits |
| `15_build_edsm_full_record_model_frame.R` | builds the full-record model dataset from the GIS-completed tow table (`data/derived_edsm_full_record/EDSM_tows_WY2017_2025_Dec_Jun.csv`, working project) and checks that its WY2018–2021 rows, re-standardised on themselves, reproduce the main-text EDSM dataset exactly → `data/tow_12_6_edsm_wq_{nona,salfix}_full_record.csv`, `z_standardisation_full_record.csv` |
| `16_run_edsm_full_record_fits.R` | fits models 0–21 with grouped 5-fold CV by station (folds drawn with a fixed seed). Env vars `EDSM_FITS` (e.g. `0:10`), `EDSM_TAG`, `EDSM_KFOLD_WORKERS=1` |
| `17_build_edsm_full_record_weights.R` | convergence table, k-fold comparison and stacking weights → `fits/edsm_full/` |
| `edsm_build_comparison_caches.R` | stacked coefficient draws and ensemble conditional effects (non-outflow effects at each record's own 90th-percentile outflow) for `wy1821` and `full` → `cache/`. Loads the fits, so it runs in the working project |
| `edsm_comparison_figures.R` | Figs. S1–S5 from the caches with the main-text plotting functions (`05_figures/`) → `comparison_figs/` (TIFF/EPS) + `comparison_figs/png_previews/` |

```bash
# working project (fits are ~2 h each; two runners on 8 cores took ~21 h)
EDSM_TAG=_A EDSM_FITS=0:10  EDSM_KFOLD_WORKERS=1 caffeinate -ims Rscript scripts/edsm_full_record/16_run_edsm_full_record_fits.R
EDSM_TAG=_B EDSM_FITS=11:21 EDSM_KFOLD_WORKERS=1 caffeinate -ims Rscript scripts/edsm_full_record/16_run_edsm_full_record_fits.R
Rscript scripts/edsm_full_record/17_build_edsm_full_record_weights.R
Rscript edsm_full_record_appendix/edsm_build_comparison_caches.R full      # and: wy1821
# either repository
Rscript appendix_edsm_kodiak_trawl/edsm_comparison_figures.R
```

Data, fit tables, caches and figures in this folder are copies for knitting; like all data they are
not committed (the repository is code-only).

## Dataset build (`dataset_build/`)

Scripts 01–14 build the WY2017–2025 tow table that script 15 reads (`data/derived_edsm_full_record/EDSM_tows_WY2017_2025_Dec_Jun.csv`). They run in the working project, which holds the EDI downloads and GIS deliveries, in order:

- `01`: station list sent to GIS for the WY2022–2025 stations
- `02`: EDSM Kodiak tows WY2017–2025 from EDI edi.415, checked against the v7.4 WY2017–2021 tows
- `03`–`07`, `09`–`11`, `13`: QC tables and maps of the GIS distance and water-body delivery
- `08`: interpolation of missing distances from neighbouring stations along water
- `12`: manual values for the stations interpolation could not resolve
- `14`: the final full-record dataset (`distance_source` records how each station's distances were set)

## Data sources

- WY2017–2021: the main-text EDSM dataset (`All_Surveys_Combined_v7.4.csv`).
- WY2022–2025: EDSM Kodiak trawl catch and length table, EDI package edi.415 (`EDSM_KDTR.csv`),
  built with the same rules; the same build reproduces every WY2017–2021 tow of v7.4 exactly.
- Station distances and water-body type for the new GRTS stations: GIS, with interpolation along
  water (21% of WY2022–2025 tows) or manual values (1%) where GIS could not resolve a station.
- 30-day outflow: Dayflow Net Delta Outflow Index, trailing 30-day mean, sample day included.
