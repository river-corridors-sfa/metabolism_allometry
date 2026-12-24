## 04c_build_huc08_index.R
##
## B1 uses only the spatial fields. Monthly coverage columns are historical.
## PURPOSE
## Build small, durable HUC8 resources for downstream filtering and mapping.
## Preserve the 03 network. Assign each intact reach by length in detailed WBD polygons.


# 0. Setup ---------------------------------------------------------------------

rm(list = ls())

source("scripts/00_setup.R")


tic("run 04c")

boundary_simplification_m <- 500

dir_processed <- "data/processed"
dir_merit <- file.path(dir_processed, "merit_data")

path_flowlines <- file.path(
  dir_merit,
  "03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"
)
path_catchments <- file.path(
  dir_merit,
  "03_cat_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"
)
path_metabolism <- file.path(
  dir_processed,
  "03_filtered_no_uparea_monthly_metabolism.rds"
)
path_ecoregions <- file.path(
  dir_processed,
  "04b_huc08_l1_ecoregion_lookup.csv"
)
path_spatial_coverage <- file.path(
  dir_processed,
  "03_no_uparea_huc_spatial_coverage.rds"
)

path_boundaries <- file.path(dir_processed, "04c_huc08_boundaries.gpkg")
path_comid_key <- file.path(dir_processed, "04c_no_uparea_comid_huc08_key.rds")
path_summary <- file.path(dir_processed, "04c_no_uparea_huc08_summary.csv")


# 1. Read the retained network -------------------------------------------------

flowlines <- read_sf(path_flowlines) %>%
  clean_names() %>%
  mutate(
    comid = as.character(comid),
    huc8 = str_pad(as.character(huc), 8, pad = "0")
  )

catchments <- read_sf(path_catchments) |>
  st_drop_geometry() |>
  transmute(comid = as.character(comid), unitarea, catchment_huc8 = as.character(huc))
original_hucs <- unique(flowlines$huc8)
stopifnot(!anyDuplicated(flowlines$comid), !anyDuplicated(catchments$comid))

# 2. Compare lengths in CONUS Albers. Intersect only lines crossing a boundary.
wbd <- readRDS(file.path(dir_processed, "03_wbd_huc8.rds")) |>
  transmute(huc8 = as.character(huc8), huc8_name = name, states,
            wbd_area_km2 = as.numeric(areasqkm)) |>
  st_transform(5070)
bad <- !st_is_valid(wbd)
if (any(bad)) st_geometry(wbd)[bad] <- st_make_valid(st_geometry(wbd)[bad])
stopifnot(!anyDuplicated(wbd$huc8), all(original_hucs %in% wbd$huc8))
lines <- st_transform(select(flowlines, comid), 5070)
length_m <- as.numeric(st_length(lines))
inside <- st_contains(wbd, lines)
idx <- unlist(inside)
stopifnot(!anyDuplicated(idx), all(length_m > 0))
whole <- tibble(comid = lines$comid[idx], huc8 = rep(wbd$huc8, lengths(inside)),
                metres = length_m[idx])
pieces <- st_intersection(lines[setdiff(seq_len(nrow(lines)), idx), ], select(wbd, huc8)) |>
  mutate(metres = as.numeric(st_length(geometry))) |>
  st_drop_geometry() |>
  filter(metres > 0) |>
  summarise(metres = sum(metres), .by = c(comid, huc8))

# Exact ties go to the lowest eight-digit code. A plurality is retained and flagged.
winner <- bind_rows(whole, pieces) |>
  arrange(comid, desc(metres), huc8) |>
  summarise(huc8 = first(huc8), best = first(metres), runner_up = nth(metres, 2, default = 0),
            total = sum(metres), n_hucs = n(), .by = comid)
winner <- winner[match(lines$comid, winner$comid), ]
stopifnot(all(winner$comid == lines$comid), all(abs(winner$total / length_m - 1) < 1e-6))

# Check same-COMID contact against step 02, including the 66 missing step 03 polygons.
# Batches avoid building an all-pairs distance matrix. Repair only suspect copies.
raw_cat <- read_sf(file.path(dir_merit, "cat_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS.shp"))
stopifnot(!anyDuplicated(raw_cat$comid), all(lines$comid %in% raw_cat$comid))
polygons <- st_geometry(raw_cat)[match(lines$comid, raw_cat$comid)]
rm(raw_cat)
gap_m <- numeric(nrow(lines))
rows <- seq_len(nrow(lines))
for (i in split(rows, ceiling(rows / 2000))) {
  poly <- st_transform(polygons[i], 5070)
  hits <- st_intersects(st_geometry(lines)[i], poly, prepared = FALSE)
  miss <- which(!mapply(function(j, h) j %in% h, seq_along(hits), hits))
  if (length(miss)) {
    gap_m[i[miss]] <- as.numeric(st_distance(st_geometry(lines)[i[miss]],
                                             st_make_valid(poly[miss]), by_element = TRUE))
  }
}
stopifnot(all(is.finite(gap_m)))
rm(polygons)
flowlines <- flowlines |>
  mutate(point_huc8 = huc8, huc8 = winner$huc8, huc8_changed = point_huc8 != huc8,
         n_hucs = winner$n_hucs, length_share = winner$best / length_m,
         length_tie = winner$best == winner$runner_up,
         ambiguous = length_tie | length_share <= 0.5,
         outside_retained = !huc8 %in% original_hucs,
         catchment_gap_m = gap_m, disjoint = gap_m > 0)

# Simplification is for display only. Include all destinations, even partial HUCs.
huc08_boundaries <- wbd |>
  filter(huc8 %in% flowlines$huc8) |>
  arrange(huc8) |>
  st_simplify(dTolerance = boundary_simplification_m, preserveTopology = TRUE) |>
  st_transform(st_crs(flowlines))

# 3. Summarize reach-level metabolism availability ----------------------------

metabolism_coverage <- readRDS(path_metabolism) %>%
  clean_names() %>%
  mutate(comid = as.character(comid)) %>%
  group_by(comid) %>%
  summarise(
    n_months_present = n_distinct(month),
    n_good_gpp_months = sum(
      is.finite(gpp_g_o2_m2_d) & gpp_g_o2_m2_d > 0
    ),
    n_good_er_months = sum(
      is.finite(er_g_o2_m2_d) & er_g_o2_m2_d > 0
    ),
    n_good_both_months = sum(
      is.finite(gpp_g_o2_m2_d) & gpp_g_o2_m2_d > 0 &
        is.finite(er_g_o2_m2_d) & er_g_o2_m2_d > 0
    ),
    .groups = "drop"
  )


# 4. Build the compact COMID key ----------------------------------------------
##
## `is_headwater_retained` answers the analysis-specific question: does this
## reach have another reach upstream within the retained, filtered network?
## `is_headwater_merit` preserves the source-network indicator for comparison.

# Same retained-edge rule as 05, computed from 03 flowlines so 04c runs before 05.
edges_downstream <- flowlines %>%
  st_drop_geometry() %>%
  transmute(from_comid = as.character(comid), to_comid = as.character(nxt_dw)) %>%
  filter(!is.na(to_comid), to_comid != "0", to_comid %in% flowlines$comid)

ecoregions <- read_csv(path_ecoregions, show_col_types = FALSE) %>%
  transmute(
    huc8 = str_pad(as.character(huc), 8, pad = "0"),
    l1_code,
    l1_ecoregion
  )

huc08_attributes <- huc08_boundaries %>%
  st_drop_geometry() %>%
  select(huc8, huc8_name, states)

comid_huc08_key <- flowlines %>%
  st_drop_geometry() %>%
  transmute(
    comid,
    huc8,
    point_huc8, huc8_changed, n_hucs, length_share, length_tie,
    ambiguous, outside_retained, catchment_gap_m, disjoint,
    uparea_km2 = uparea,
    stream_order = order,
    is_headwater_merit = maxup == 0,
    is_headwater_retained = !comid %in% edges_downstream$to_comid
  ) %>%
  left_join(
    rename(catchments, unitarea_km2 = unitarea),
    by = "comid"
  ) %>%
  left_join(metabolism_coverage, by = "comid") %>%
  left_join(huc08_attributes, by = "huc8") %>%
  left_join(ecoregions, by = "huc8") %>%
  mutate(
    across(
      c(n_months_present, n_good_gpp_months, n_good_er_months,
        n_good_both_months),
      ~ replace_na(.x, 0L)
    ),
    headwater_agreement = is_headwater_merit == is_headwater_retained
  ) %>%
  arrange(huc8, comid)


# 5. Build a HUC8 screening summary ------------------------------------------

spatial_coverage <- readRDS(path_spatial_coverage) %>%
  transmute(
    huc8 = str_pad(as.character(huc), 8, pad = "0"),
    huc8_area_km2 = huc_area_km2,
    retained_catchment_area_km2 = catchment_area_km2,
    pct_area_covered = pct_huc_covered_by_catchments,
    n_catchments
  )

huc08_centroids <- huc08_boundaries %>%
  select(huc8) %>%
  st_transform(5070) %>%
  st_point_on_surface() %>%
  st_transform(4326) %>%
  mutate(
    centroid_longitude = st_coordinates(.)[, 1],
    centroid_latitude = st_coordinates(.)[, 2]
  ) %>%
  st_drop_geometry() %>%
  select(huc8, centroid_longitude, centroid_latitude)

huc08_summary <- comid_huc08_key %>%
  filter(!is.na(huc8)) %>%
  group_by(huc8) %>%
  summarise(
    n_flowlines = n(),
    outside_retained = first(outside_retained),
    n_changed = sum(huc8_changed), n_ambiguous = sum(ambiguous), n_disjoint = sum(disjoint),
    n_flowlines_any_metabolism = sum(n_good_both_months > 0),
    n_complete_flowlines = sum(n_good_both_months == 12),
    n_headwaters = sum(is_headwater_retained),
    has_headwater = any(is_headwater_retained),
    n_headwater_disagreements = sum(!headwater_agreement, na.rm = TRUE),
    min_uparea_km2 = min(uparea_km2, na.rm = TRUE),
    max_uparea_km2 = max(uparea_km2, na.rm = TRUE),
    log10_uparea_range = log10(max_uparea_km2 / min_uparea_km2),
    .groups = "drop"
  ) %>%
  left_join(huc08_attributes, by = "huc8") %>%
  left_join(ecoregions, by = "huc8") %>%
  left_join(spatial_coverage, by = "huc8") %>%
  left_join(huc08_centroids, by = "huc8") %>%
  select(
    huc8,
    huc8_name,
    states,
    l1_code,
    l1_ecoregion,
    centroid_longitude,
    centroid_latitude,
    huc8_area_km2,
    retained_catchment_area_km2,
    pct_area_covered,
    n_catchments,
    n_flowlines, outside_retained, n_changed, n_ambiguous, n_disjoint,
    n_flowlines_any_metabolism,
    n_complete_flowlines,
    n_headwaters,
    has_headwater,
    n_headwater_disagreements,
    min_uparea_km2,
    max_uparea_km2,
    log10_uparea_range
  ) %>%
  arrange(huc8)


# 6. Checks and outputs --------------------------------------------------------

stopifnot(
  nrow(comid_huc08_key) == nrow(flowlines),
  n_distinct(comid_huc08_key$comid) == nrow(comid_huc08_key),
  n_distinct(huc08_summary$huc8) == nrow(huc08_summary)
)

# Keep diagnostic labels separate from the original point-based selection domain.
print(summarise(comid_huc08_key, changed = sum(huc8_changed), ambiguous = sum(ambiguous),
                ties = sum(length_tie), outside = sum(outside_retained), disjoint = sum(disjoint)))
st_write(huc08_boundaries, path_boundaries, layer = "04c_huc08_boundaries_simplified",
         delete_layer = TRUE, quiet = TRUE)
saveRDS(comid_huc08_key, path_comid_key)
write_csv(huc08_summary, path_summary)

tibble(
  n_flowlines = nrow(comid_huc08_key),
  n_huc8 = nrow(huc08_summary),
  n_missing_huc8 = sum(is.na(comid_huc08_key$huc8)),
  n_missing_ecoregion = sum(is.na(huc08_summary$l1_ecoregion)),
  n_huc8_with_20_complete_reaches = sum(
    huc08_summary$n_complete_flowlines >= 20
  ),
  n_huc8_with_headwater = sum(huc08_summary$has_headwater)
) %>%
  print()

message("HUC8 boundaries saved: ", path_boundaries)
message("COMID-HUC8 key saved: ", path_comid_key)
message("HUC8 summary saved: ", path_summary)

toc()
