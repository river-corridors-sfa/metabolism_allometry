# Read-only sensitivity of the selected July HUC8 network fits.
library(tidyverse)
library(sf)
fits <- read_csv("figures/figure_3_huc8_network_allometry.csv", show_col_types = FALSE)
routes <- readRDS("data/processed/07_no_uparea_huc08_allometry_input.rds") |>
  as_tibble() |>
  filter(month == 7) |>
  distinct(downstream_comid, huc, cumulative_area_km2, uparea, pct_area_missing) |>
  mutate(comid = as.character(downstream_comid), huc = as.character(huc)) |>
  select(comid, huc, cumulative_area_km2, uparea, pct_area_missing)
riv <- st_read("data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp", quiet = TRUE) |>
  st_drop_geometry() |> as_tibble() |>
  transmute(comid = as.character(comid), huc = as.character(huc), uparea = as.numeric(uparea))
stopifnot(!anyDuplicated(routes$comid), !anyDuplicated(riv$comid))
# Script 07's input is screened, so fill absent reach checks from the full
# retained-upstream lookup before deciding whether upstream area is missing.
missing_ids <- setdiff(riv$comid[riv$huc %in% fits$huc], routes$comid)
if (length(missing_ids)) {
  library(data.table)
  lookup <- as.data.table(readRDS("data/processed/merit_data/05_upstream_lookup.rds"))
  lookup[, downstream_comid := as.character(downstream_comid)]
  lookup[, upstream_comid := as.character(upstream_comid)]
  lookup <- lookup[downstream_comid %in% missing_ids]
  catchments <- st_read("data/processed/merit_data/03_cat_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp", quiet = TRUE) |>
    st_drop_geometry() |> as_tibble() |>
    transmute(upstream_comid = as.character(comid), unitarea = as.numeric(unitarea))
  lookup <- merge(lookup, as.data.table(catchments), by = "upstream_comid", all.x = TRUE)
  rebuilt <- lookup[, .(cumulative_area_km2 = sum(unitarea, na.rm = TRUE)), by = downstream_comid] |>
    as_tibble() |>
    transmute(comid = downstream_comid, cumulative_area_km2) |>
    left_join(riv |> select(comid, huc, uparea), by = "comid") |>
    mutate(pct_area_missing = pmax(0, 1 - cumulative_area_km2 / uparea) * 100)
  routes <- bind_rows(routes, rebuilt |> select(names(routes)))
}
upstream <- riv |>
  left_join(routes |> select(comid, cumulative_area_km2, uparea, pct_area_missing), by = "comid") |>
  group_by(huc) |>
  summarise(n_reaches = n(), n_upstream_unchecked = sum(!is.finite(pct_area_missing)),
            max_upstream_missing_pct = if (all(!is.finite(pct_area_missing))) NA_real_
              else max(pct_area_missing, na.rm = TRUE),
            median_upstream_missing_pct = if (all(!is.finite(pct_area_missing))) NA_real_
              else median(pct_area_missing, na.rm = TRUE), .groups = "drop")
audit <- fits |>
  left_join(upstream, by = "huc") |>
  mutate(internal_pass = completeness_pct >= 95,
         upstream_pass = n_upstream_unchecked == 0 &
           is.finite(max_upstream_missing_pct) & max_upstream_missing_pct <= 5,
         five_pct_pass = internal_pass & upstream_pass)
stopifnot(nrow(audit) == nrow(fits), all(audit$internal_pass),
          all(audit$completeness_pct >= 95))
write_csv(audit, "figures/figure_3_huc8_five_percent_sensitivity.csv")
cat("Current script: >=95% internal local-catchment coverage, plus intact topology and all-positive fitted reaches.\n")
cat("Additional screen: every mapped reach in HUC8 must have <=5% missing retained upstream catchment area; unchecked reaches fail.\n")
print(audit |> filter(status == "fit") |> group_by(process) |>
  summarise(current_fits = n(), internal_95_pass = sum(internal_pass),
            upstream_95_pass = sum(upstream_pass), both_pass = sum(five_pct_pass),
            removed = n() - sum(five_pct_pass),
            beta_current = median(beta), beta_after = median(beta[five_pct_pass]),
            r2_current = median(r2), r2_after = median(r2[five_pct_pass]),
            .groups = "drop"))
cat("All >=95% HUC8 x process combinations, by status and 5% upstream screen:\n")
print(audit |> count(process, status, upstream_pass), n = Inf)
