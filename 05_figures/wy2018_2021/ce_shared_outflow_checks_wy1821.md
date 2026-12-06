# Shared-outflow CE figure (WY2018–2021): support checks (2026-12-05)

Adopted 2026-12-05; the figure is `output_figs/combined_TPS_EDSM_conditional_effects_origscale_kfold_wy1821`. Kept here (moved from `output_figs_wy2018_2021/`) as the record behind the knobs in `wy1821_notebook.R` that cite "Check 1/2". Code: `scripts/wy2018_2021/wy1821_notebook.R` (knobs + substitutions), `06b_build_wy1821_ce_cache.R` (CE cache), `07_render_wy1821_figures.R` (ce / alt4 / alt5).

## Check 1: support at candidate shared high outflow (out30 ≥ X cms)

| X (cms) | TPS tows (catch>0, fish, dates) | EDSM tows (catch>0, fish, dates) |
|---|---|---|
| 1,000 | 268 (34, 72, 30) | 444 (48, 74, 32) |
| 1,300 | 240 (31, 68, 26) | 360 (47, 73, 26) |
| 1,500 | 192 (28, 65, 20) | 360 (47, 73, 26) |
| **2,000** | **135 (26, 63, 13)** | **273 (35, 59, 19)** |
| 2,500 | 103 (25, 62, 9) | 245 (35, 59, 16) |
| 2,700 | 82 (23, 58, 7) | 245 (35, 59, 16) |
| 3,000 | 72 (19, 53, 6) | 201 (31, 54, 14) |

**Chosen: 2,000 cms.** At 2,500 cms, TPS drops to 9 sampling dates.
**Caveat:** every tow at ≥ 1,500 cms is from WY2019, in both surveys (TPS adds 14–28 WY2018 tows only below about 1,300). Any shared "high" value is therefore WY2019 conditions in this data window.
For comparison, the catch-weighted median out30 is about 3,100 cms in both surveys.

## Check 2: shared interaction levels = 200 / 350 / 2,000 cms

The old levels were TPS 210/380/2,710 and EDSM 200/336/1,291. The table counts tows within ±25% of each level, with catch>0 in brackets:

| level | TPS | EDSM |
|---|---|---|
| 200 | 113 (0) | 652 (0) |
| 350 | 306 (1) | 1,844 (0) |
| 2,000 (≥ 1,500) | 192 (28) | 360 (47) |

Both surveys have plenty of tows near the low and mid levels, but almost none with catch. The low and mid curves are therefore driven by the outflow term.

## Check 3: covariate range near the high level (out30 ≥ 1,500 cms) vs all tows

| covariate | TPS all | TPS ≥1,500 | EDSM all | EDSM ≥1,500 |
|---|---|---|---|---|
| Secchi (cm) | 5–205 | 5–103 | 6–150 | 6–88 |
| Chlorophyll-a (µg/L) | 0.1–74 | 0.7–21 | — | — |
| Dissolved oxygen (mg/L) | — | — | 5.5–14.9 | 6.6–11.7 |
| Distance downstream (m) | 1–56,960 | 3–56,960 | 3–50,557 | 3–50,557 |
| Distance off mainstem (m) | 45–26,854 | 345–26,831 | 0.6–21,741 | 3–21,382 |

Clear water (Secchi > ~100 cm TPS, > ~90 cm EDSM) was never sampled at high flow. That part of each curve is drawn dashed.

## Check 4: how the curves are computed

They are **full stacked-ensemble predictions**. Every model with non-zero stacking weight is predicted on each panel's grid, and the predictions are combined by stacking weight. A model without the covariate contributes a flat line, which dilutes the curve relative to the forest plot.
Stacking-weight share of models that contain each covariate:

| covariate | TPS | EDSM |
|---|---|---|
| Secchi | 0.42 | 0.84 |
| Chlorophyll-a | 0.02 | — |
| Dissolved oxygen | — | 0.33 |
| Distance downstream | 1.00 | 0.86 |
| Distance off mainstem | 0.44 | 0.36 |
| Edge type | 0.58 | — |
| Water body type | — | 0.19 |

Every TPS model contains outflow. EDSM fit 0 (intercept-only, weight 0.029) has no outflow term, so about 3% of the EDSM weight is not shifted by the outflow conditioning. The method is unchanged from the current figure.

## Display choices (as adopted; the first bullet was superseded, see Sizes)

- The non-outflow y-axis runs 0–3. That is the smallest round top that clears every in-support 90% band; the TPS Natural Edge band reaches 2.72. Excluding Natural Edge, 0–2 would do.
- Solid line and ribbon cover the covariate range observed in tows near the conditioning outflow (≥ 1,500 cms for the 2,000 level; ±25% for 200 and 350). Outside that range the curve is dashed with a faint ribbon. The y-limit ignores the out-of-support bands.
- Rug: tows with out30 ≥ 1,500 cms are black and all other tows are light grey. The outflow panels keep the original rug.
- x breaks are round values on the original scale, never negative (this removes the TPS Secchi "-3").
- The Chlorophyll-a (TPS) and Dissolved oxygen (EDSM) row is dropped. At 2,000 cms both are flat lines: median 0.142–0.145 (Chl-a) and 0.138–0.154 (DO) catch per 10,000 m³, with the upper 90% bound ≤ 0.25 (Chl-a) and ≤ 0.40 (DO, mostly outside the high-flow range). Figure height is 9.25 in (was 11 in), and panel heights are unchanged.
- Interaction curves are recomputed at 200/350/2,000 cms; the legend was not just relabelled. Old vs new grid medians: TPS off-mainstem at the high level 0.41 (at 2,711 cms) → 0.12 (at 2,000); EDSM off-mainstem 0.041 (at 1,291) → 0.146.
- Butterfly (alt4): 13 mm of empty space left of the angled labels is trimmed (negative left plot margin) and goes to the forest panel, which is about 33% wider. The number(weight) labels are spaced 0.45 apart (was 0.35), the EDSM labels start at 1.75 (was 2.0) so the last one clears the right edge, and the bottom margin is 0.75 of the axis spacing (was 0.55) so the bottom label is no longer cut off.
- Labels: Emergent Vegetation (was "Vegitation"), Terminal Channel; the butterfly now uses Cut Bank, Open Shoal, Distributary, and Title Case edge levels.

## Caption

The caption lives in `output_figs/figure_captions.txt` under `combined_TPS_EDSM_conditional_effects_origscale_kfold_wy1821`.

## Sizes (2026-12-05)

- Conditional-effects figure: 165.1 × 188.0 mm (6.5 × 7.4 in). It was 235 mm (9.25 in) before the 20% cut; 279 mm (11 in) with the Chl-a/DO row. Height knob: `WY_CE_HEIGHT_IN`.
- Butterfly alt4: 84.0 × 234.0 mm (E&C one-column max), so no cropping is needed.
- Outflow-row y-axis: 0–6 (`WY_WIDE_YLIM`); interaction legends at the top right.
- Non-outflow y-axis: 0–2 (`WY_NARROW_YLIM_FIXED`). The TPS Natural Edge bar is truncated with an arrowhead and labelled 2.7. This replaces the earlier automatic 0–3.
