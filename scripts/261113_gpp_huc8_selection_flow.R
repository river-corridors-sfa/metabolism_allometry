# Sequential July GPP HUC8 selection with 10% area thresholds.
library(tidyverse)
library(sf)
library(data.table)

polygons <- st_read("data/processed/04c_huc08_boundaries.gpkg", quiet = TRUE) |>
  st_drop_geometry() |> transmute(huc = as.character(huc8))
coverage <- read_csv("figures/figure_3_huc8_coverage.csv",
                     col_types = cols(huc = col_character()), show_col_types = FALSE) |>
  filter(period == "July", process == "GPP")
topology <- read_csv("figures/figure_3_huc8_topology.csv",
                     col_types = cols(huc = col_character()), show_col_types = FALSE)
existing <- read_csv("figures/figure_3_huc8_five_percent_sensitivity.csv",
                     col_types = cols(huc = col_character()), show_col_types = FALSE) |>
  filter(process == "GPP") |>
  select(huc, max_upstream_missing_pct, n_upstream_unchecked, status)

# Reconstruct the upstream screen for HUC8s newly admitted by 90% internal
# coverage. The saved 5% audit already checks all previously admitted HUC8s.
new_hucs <- setdiff(coverage$huc[coverage$completeness_pct >= 90], existing$huc)
new_upstream <- tibble(huc = character(), max_upstream_missing_pct = double(),
                       n_upstream_unchecked = integer())
if (length(new_hucs)) {
  riv <- st_read("data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp", quiet = TRUE) |>
    st_drop_geometry() |>
    transmute(comid = as.character(comid), huc = as.character(huc), uparea = as.numeric(uparea)) |>
    filter(huc %in% new_hucs)
  old_routes <- readRDS("data/processed/07_no_uparea_huc08_allometry_input.rds") |>
    as_tibble() |> filter(month == 7) |>
    distinct(downstream_comid, pct_area_missing) |>
    transmute(comid = as.character(downstream_comid), pct_area_missing)
  local <- riv |> left_join(old_routes, by = "comid")
  missing_ids <- local$comid[!is.finite(local$pct_area_missing)]
  if (length(missing_ids)) {
    lookup <- as.data.table(readRDS("data/processed/merit_data/05_upstream_lookup.rds"))
    lookup[, downstream_comid := as.character(downstream_comid)]
    lookup[, upstream_comid := as.character(upstream_comid)]
    lookup <- lookup[downstream_comid %in% missing_ids]
    cat_area <- st_read("data/processed/merit_data/03_cat_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp", quiet = TRUE) |>
      st_drop_geometry() |>
      transmute(upstream_comid = as.character(comid), unitarea = as.numeric(unitarea))
    lookup <- merge(lookup, as.data.table(cat_area), by = "upstream_comid", all.x = TRUE)
    rebuilt <- lookup[, .(cumulative_area_km2 = sum(unitarea, na.rm = TRUE)), by = downstream_comid] |>
      as_tibble() |>
      transmute(comid = downstream_comid, cumulative_area_km2) |>
      left_join(riv |> select(comid, uparea), by = "comid") |>
      mutate(pct_area_missing = pmax(0, 1 - cumulative_area_km2 / uparea) * 100) |>
      select(comid, pct_area_missing)
    local <- local |> select(-pct_area_missing) |>
      left_join(bind_rows(rebuilt, old_routes) |> distinct(comid, .keep_all = TRUE), by = "comid")
  }
  new_upstream <- local |> group_by(huc) |>
    summarise(max_upstream_missing_pct = if (all(!is.finite(pct_area_missing))) NA_real_
                else max(pct_area_missing, na.rm = TRUE),
              n_upstream_unchecked = sum(!is.finite(pct_area_missing)), .groups = "drop")
}
upstream <- bind_rows(existing |> select(huc, max_upstream_missing_pct, n_upstream_unchecked), new_upstream)
stopifnot(!anyDuplicated(upstream$huc))

flow <- polygons |>
  left_join(coverage, by = "huc") |>
  left_join(upstream, by = "huc") |>
  left_join(topology |> select(huc, topology), by = "huc") |>
  mutate(mapped = is.finite(total_area_km2),
         internal = mapped & completeness_pct >= 90,
         upstream = internal & n_upstream_unchecked == 0 &
           is.finite(max_upstream_missing_pct) & max_upstream_missing_pct <= 10,
         routed = upstream & topology == "valid",
         complete_predictions = routed & n_reaches_positive == n_reaches_total)
stages <- tibble(stage = c("All mapped HUC8 polygons", "Mapped local catchments",
                           "≥90% local catchment area with positive July GPP",
                           "≤10% upstream catchment area missing at every reach",
                           "Intact single-outlet routed network",
                           "Positive GPP at every reach", "Fitted GPP networks"),
                 n_huc8 = c(nrow(flow), sum(flow$mapped, na.rm = TRUE),
                            sum(flow$internal, na.rm = TRUE), sum(flow$upstream, na.rm = TRUE),
                            sum(flow$routed, na.rm = TRUE), sum(flow$complete_predictions, na.rm = TRUE),
                            sum(existing$status == "fit" &
                                  existing$max_upstream_missing_pct <= 10 &
                                  existing$n_upstream_unchecked == 0, na.rm = TRUE)))
print(stages, n = Inf)
stopifnot(all(diff(stages$n_huc8) <= 0), tail(stages$n_huc8, 1) == 453)
write_csv(stages, "figures/figure_3_gpp_huc8_selection_flow.csv")
write_csv(flow, "figures/figure_3_gpp_huc8_selection_flow_audit.csv")
