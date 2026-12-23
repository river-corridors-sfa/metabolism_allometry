# PaperBot v0.1

This is the canonical public record of figure generation. Keep private drafts, interpretation and confidential material outside this repository.

## Figure 3 — CONUS HUC8 maps and distributions

Run `Rscript scripts/261222_figure_3.R` from the repository root. The script writes [PNG](../figures/figure_3_huc8_maps_densities.png) and [PDF](../figures/figure_3_huc8_maps_densities.pdf) versions of one composite. Earlier exports remain separate.

The three rows show breakpoint area (km²), below-breakpoint slope and above-breakpoint slope. Each row places ER and GPP maps on a shared scale beside overlaid densities with process-specific medians. Dashed lines mark slope 1.

- Read saved pooled-month HUC8 fits from `figures/figure_3_no_uparea_huc8_breakpoint_fits.csv`. Use one successful fit per HUC8 and process. No model fitting occurs.
- Match to `data/processed/04c_huc08_boundaries.gpkg` in EPSG 5070 with a Natural Earth outline. Verify identical map and density IDs separately for ER (1,857) and GPP (1,865). Gray indicates no successful fit.
- Follow `261202_no_uparea_huc8_three_row_maps.R` for map scales. Breakpoint colors span the observed range on a log10 scale. Slope colors saturate at the pooled 5th and 95th percentiles within each row.
- Follow `261206_conus_huc8_fit_densities.R` for densities, including log10 breakpoint area and bandwidth adjustment 1.05. The slope panels zoom after density estimation. All successful fits contribute to densities and medians. The monthly ecoregion fits in `261202_no_uparea_six_panel.R` describe a different population.

## H2 — Variation in allometric exponents across watershed scales

Run [261222_h2.R](../scripts/261222_h2.R) from the project root after step 07 with the six-predictor no-uparea inputs. Outputs are one composite ([PNG](../figures/h2.png), [PDF](../figures/h2.pdf)) and [fit diagnostics](../figures/h2_fits.csv). Read IDs as text.

Pool months for one OLS slope of log10 cumulative daily flux against log10 cumulative drainage area per process and HUC. Regroup focal reaches by code prefix and refit from observations at each level. Preserve step 07 upstream paths across boundaries, positive values and under 10% missing area and metabolism each. Require 20 distinct drainage areas spanning at least one decade. Use step 04c WBD areas and USGS WBD MapServer layers 2 and 1 for full parent areas. Legacy 0415 lacks a current HUC4 area and is omitted only at HUC4.

| Process | HUC8 IQR (n) | HUC4 IQR (n) | HUC2 IQR (n) | HUC8 minus HUC2 IQR (95% interval) |
|---|---|---|---|---|
| GPP | 0.184 (1871) | 0.113 (196) | 0.083 (18) | 0.101 (0.067–0.140) |
| ER | 0.188 (1861) | 0.114 (196) | 0.089 (18) | 0.099 (0.073–0.150) |

Resample 18 HUC2 blocks with descendants in 2,000 paired draws. Both endpoint differences remain positive after omitting any one region. Panel C fits descriptive linear quantiles against log10 WBD area with equal weight per fit.

Median reach counts rise from 74 to 8,470 for GPP and 71 to 8,292 for ER. Median reach-clustered slope SE falls from 0.047 and 0.051 to about 0.006. Shared upstream reaches can still induce dependence. Restricting SE to 0.05 or less reduces HUC8 IQR to 0.154 and 0.134. The decline also persists with at least 100 reaches, equal reach weighting, or at least 85% retained reach-month coverage and 75% area representation. Area representation is summed available local catchment area divided by WBD area, an approximate ratio that can exceed one. The two percentage columns summarize median upstream coverage among included observations.

Median represented routing components increase from 1 to 3 to 44. Allowing separate intercepts by connected component yields endpoint IQRs of 0.185 to 0.081 for GPP and 0.188 to 0.084 for ER. The comparison measures spatial aggregation across sampled networks. It cannot isolate hydrologic integration or remove differences in estimation precision.
