# Appendix: Spring Kodiak Trawl (SKT) catch models

These are the SKT counterparts of the EDSM and TPS catch models: the same response, model set, priors
and figures, fitted to the CDFW Spring Kodiak Trawl. They support the manuscript appendix only.

Run everything from the **repository root**. The notebooks find the root themselves, so knitting
from this folder also works. The fitting chunks are `eval = FALSE`; fit with the runners below.
Existing fits are never overwritten (a fit is skipped when its LOO sidecar exists).

## Files

| file | what it does |
|---|---|
| `skt_appendix_writeup_wy1821.Rmd` | **the appendix text** (knits to Word): the TPS years (WY2018–2021) and the full record side by side, full-record summary table, model comparison, ensemble coefficients, diagnostics, cod-end and salinity notes. Reads only the saved tables and figures (`comparison_figs/png_previews/`), no fits. (The WY2017–2021 write-up was retired 2026-12-05.) |
| `skt_catch_models.Rmd` | WY2017–2021 (the TPS/EDSM years), counts from `data/All_Surveys_Combined_v7.4.csv` (**superseded** by the database run; see note 1) |
| `skt_run_fits.R` | command-line runner for that notebook: `[nums\|post]` |
| `skt_00_download_turbidity.R` | CDEC + USGS sonde turbidity → daily station table (documentation only; turbidity is not in the models) |
| `skt_full_record_appendix.Rmd` | the SKT database analysis. Runs chosen by `SKT_RUN`: `full` (WY2002–2023), `wy2018_2021` (the TPS years). The `wy2017_2021` run (WY2017–2021 database refit) was retired 2026-12-05 |
| `skt_full_run_fits.R` | runner for that notebook: `[nums\|data\|post\|codend]` |
| `skt_comparison_figures.R` | figures that set WY2018–2021 and the full record side by side (appendix Figs. S1–S7): butterfly coefficient forest, conditional effects with observed-tow rugs, model comparison per run, and the Secchi-depth effect at Estuaries & Coasts size. Draws from the figure caches with the main-text plotting functions (`05_figures/`); no fits loaded. Output `comparison_figs/` (TIFF/EPS) + `comparison_figs/png_previews/` |
| `skt_build_ce_highflow_cache.R` | conditional effects for the comparison figure with Secchi, salinity, temperature and water-body type at each record's own 90th-percentile 30-day outflow → `<run>/cache/<tag>_ce_highflow_cache.rds`. Loads the fits, so it runs in the working project; the caches are copied here |

```bash
Rscript appendix_skt_kodiak_trawl/skt_full_run_fits.R data          # build the dataset only
Rscript appendix_skt_kodiak_trawl/skt_full_run_fits.R               # all 23 fits (or e.g. 0,1,2)
Rscript appendix_skt_kodiak_trawl/skt_full_run_fits.R post          # comparison, DHARMa, cache, figures
Rscript appendix_skt_kodiak_trawl/skt_full_run_fits.R codend        # cod-end mesh sensitivity (top 2)
SKT_RUN=wy2018_2021 Rscript appendix_skt_kodiak_trawl/skt_full_run_fits.R [nums|post]
Rscript appendix_skt_kodiak_trawl/skt_build_ce_highflow_cache.R     # working project only (needs fits)
Rscript appendix_skt_kodiak_trawl/skt_comparison_figures.R          # side-by-side figures (after both posts)
```

Outputs go to `full_record/`, `wy2018_2021_db/` (database runs) and `data/`, `fits/`, `cache/`,
`figs/` (the combined-file WY2017–2021 run, superseded; its figures are not kept), each with
`data/ fits/ cache/ figs/` inside. The appendix figures are in `comparison_figs/` (copied from the
working project), which the write-up needs in order to knit.

## Data sources

| source | file | used for |
|---|---|---|
| CDFW Spring Kodiak Trawl database (Oct 2024 release) | `data/SKT.accdb` + `data/SKT_Metadata.pdf`, `data/SKT Data File Format.pdf` | every tow, catch and fork length, WY2002–2023. Read with `mdbtools` and exported to `data/csv_export/` (tblSample, tblCatch, tblFishInfo, StationsSKT, tblOrganismCodes) |
| CA DWR Dayflow (1997–2025) | `data/web_downloads/dayflow/dayflow-results-1997-2025.csv` (repo `data/`) | 30-day outflow: trailing 30-day mean of Net Delta Outflow Index `OUT`, sample day included |
| combined survey file | `data/All_Surveys_Combined_v7.4.csv` (repo `data/`) | station constants (coordinates, distances downstream / off main stem, habitat); WY2017–2021 counts for `skt_catch_models.Rmd` (from `_countfix`) |
| CDEC + USGS sondes | `data/skt_turbidity_*.csv` (from `skt_00_download_turbidity.R`) | turbidity fill, documentation only |

The SKT source files live in this folder's `data/` and, like all data, are not committed (the
repository is code-only).

## How the dataset is built

- 16 fixed stations (340, 405, 411, 418, 501, 504, 508, 513, 519, 520, 602, 606, 609, 610, 801,
  804), Dec–Jun. Distances and habitat are station constants because SKT samples fixed sites.
- Chinook = OrganismCode 9. Response `n_l_75` = **measured** fish with 0 < FL < 75 mm (the EDSM
  rule). Plus-counted fish have no length row and are not assigned lengths.
- Volume = 7.62 × 1.83 m mouth × 0.026873027 × flowmeter counts (+1e6 on meter rollover). This
  reproduces the combined file's SKT volumes exactly.
- Salinity from specific conductance with `oce::swSCTp`; Secchi in cm as recorded.
- Model set: brms negative binomial, `y ~ fixef + s(water_year_day) + offset(log(Volume)) +
  (1 | StationCode)`, PSIS-LOO with moment matching, stacking. Main fits 0–11, 14, 17–21;
  appendix fits 22–26 (salinity / temperature). DO fits are impossible (SKT records no DO).

## Things a reader needs to know

1. **The combined file undercounts SKT fish.** In `All_Surveys_Combined_v7.3.csv` the SKT
   `N_Meas` and `n_l_75` equal the number of *distinct* fork lengths per tow (matches 485 of 490
   tows), so fish of the same length in one tow are dropped. The database has 2,826 measured
   Chinook vs 1,928, and 583 < 75 mm vs 390 (16 stations, WY2002–2021). For WY2017–2021 the
   database gives 139 fish < 75 mm vs 78. The `wy2017_2021` run refits those years from the
   database; conclusions are unchanged and effects slightly stronger (outflow +0.94 vs +0.81,
   Secchi −1.78 vs −1.68). That database run (`wy2017_2021_db/`) was retired
   2026-12-05; the reported SKT runs are the full record and WY2018–2021 (`wy2018_2021_db/`). On the 416 tows both sources share, the expanded count
   `round(catch × n_l_75 / N_Meas)` reproduces the database count exactly on all 416 tows, and the
   raw combined-file count differs on 4 tows that hold the whole 61-fish shortfall; the database
   adds 14 tows missing from the combined file (15 Chinook, none < 75 mm). The project's
   `All_Surveys_Combined_v7.4.csv` (the corrected release) carries corrected
   SKT columns, so `skt_catch_models.Rmd` reads it.
2. **Cod-end mesh.** The cod end was 1/8-inch from midway through survey 3 of WY2004 to WY2006
   (1/4-inch otherwise; SKT metadata). The flag `codend_eighth` is in the dataset. In the top two
   full-record models it is +1.24 / +1.34, but the mesh period is three consecutive years
   including the very large WY2004 year class, so the flag cannot separate gear from year class.
   **Decision:** WY2004–2006 stay in, with no flag in the main fits; the refit is a sensitivity
   check only.
3. **Turbidity is not modelled.** Secchi is measured on every SKT tow, so turbidity is redundant.

## Results (2026-11-30)

| run | tows | fish < 75 mm | top stacking weights | out30 | Secchi |
|---|---|---|---|---|---|
| WY2017–2021, combined-file counts (**superseded**) | 416 | 78 | 19, 20, 11 | +0.81 [0.39, 1.38] | −1.68 [−2.50, −0.99] |
| WY2017–2021, database counts (retired 2026-12-05) | 430 | 139 | 19 (0.30), 14 (0.25), 20 (0.22), 11 (0.18) | +0.94 [0.57, 1.36] | −1.78 [−2.50, −1.15] |
| full record WY2002–2023 | 1,794 | 662 | 19 (0.41), 11 (0.34), 18 (0.14) | +0.62 [0.44, 0.81] | −0.80 [−1.01, −0.61] |

Full record also: distance downstream −0.90 [−1.18, −0.54]; distance off main stem × outflow
+0.25 [0.10, 0.42]; shoal −2.05 [−2.87, −1.19]. DHARMa tests pass; the by-date Durbin–Watson test
flags a between-year residual pattern in the full record (1.4, p < 1e-5).

Covariates are z-scored within each run, and WY2017–2021 spans a wider outflow range (outflow SD
1.45× the full record's; Secchi 1.17×), so the z-score coefficients above are not directly
comparable. Per SD of the full record, WY2017–2021 outflow is +0.65 [0.35, 1.00] vs +0.62 (about
0.54 vs 0.52 log-catch per 1,000 m³ s⁻¹: the same response), while the Secchi effect stays about
twice as strong in WY2017–2021 (−1.52 vs −0.80). `skt_comparison_figures.R` draws the butterfly
(now WY2018–2021 vs the full record) on that common scale.

Fitted models (`.rds`, ~450 MB) are kept in the working project
(`tidal-parr-trawl-analysis/skt_analysis/`), not here. The comparison, coefficient and diagnostic
tables and all figures are copied into the run folders.
