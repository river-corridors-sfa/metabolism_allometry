# 04c. Assign whole reaches to HUC8 by greatest length. Keep point labels for audit.
library(dplyr)
library(sf)
library(readr)
boundary_simplification_m <- 500

dir_processed <- "data/processed"
dir_merit <- file.path(dir_processed, "merit_data")

suffix <- "_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"
path_flowlines <- file.path(dir_merit, paste0("03_riv", suffix))
path_catchments <- file.path(dir_merit, paste0("03_cat", suffix))
path_ecoregions <- file.path(dir_processed, "04b_huc08_l1_ecoregion_lookup.csv")
path_spatial_coverage <- file.path(dir_processed, "03_no_uparea_huc_spatial_coverage.rds")
path_boundaries <- file.path(dir_processed, "04c_huc08_boundaries.gpkg")
path_comid_key <- file.path(dir_processed, "04c_no_uparea_comid_huc08_key.rds")
path_summary <- file.path(dir_processed, "04c_no_uparea_huc08_summary.csv")


# 1. Read the retained network -------------------------------------------------

flowlines <- read_sf(path_flowlines) |>
  janitor::clean_names() |>
  mutate(
    comid = as.character(comid),
    huc8 = as.character(huc)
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

# 3. One row per COMID. Keep missing polygon areas visible for the B1 supplement.
ecoregions <- read_csv(path_ecoregions, col_types = "cdc") |>
  transmute(
    huc8 = as.character(huc),
    l1_code,
    l1_ecoregion
  )

huc08_attributes <- huc08_boundaries |>
  st_drop_geometry() |>
  select(huc8, huc8_name, states)

comid_huc08_key <- flowlines |>
  st_drop_geometry() |>
  transmute(
    comid,
    huc8,
    point_huc8, huc8_changed, n_hucs, length_share, length_tie,
    ambiguous, outside_retained, catchment_gap_m, disjoint,
    uparea_km2 = uparea,
    stream_order = order,
    is_headwater_merit = maxup == 0,
    is_headwater_retained = !comid %in% nxt_dw
  ) |>
  left_join(
    rename(catchments, unitarea_km2 = unitarea),
    by = "comid"
  ) |>
  left_join(huc08_attributes, by = "huc8") |>
  left_join(ecoregions, by = "huc8") |>
  mutate(headwater_agreement = is_headwater_merit == is_headwater_retained) |>
  arrange(huc8, comid)

# 4. Summarize geography only. Step 03 coverage describes the selection domain.
spatial_coverage <- readRDS(path_spatial_coverage) |>
  transmute(
    huc8 = as.character(huc),
    huc8_area_km2 = huc_area_km2,
    retained_catchment_area_km2 = catchment_area_km2,
    pct_area_covered = pct_huc_covered_by_catchments,
    n_catchments
  )

# Keep the existing display coordinates separate from the assignment calculation.
xy <- st_geometry(huc08_boundaries) |> st_transform(5070) |>
  st_point_on_surface() |> st_transform(4326) |> st_coordinates()
huc08_centroids <- tibble(huc8 = huc08_boundaries$huc8,
                          centroid_longitude = xy[, 1], centroid_latitude = xy[, 2])

huc08_summary <- comid_huc08_key |>
  group_by(huc8) |>
  summarise(
    n_flowlines = n(),
    outside_retained = first(outside_retained),
    n_changed = sum(huc8_changed), n_ambiguous = sum(ambiguous), n_disjoint = sum(disjoint),
    n_headwaters = sum(is_headwater_retained),
    has_headwater = any(is_headwater_retained),
    n_headwater_disagreements = sum(!headwater_agreement, na.rm = TRUE),
    min_uparea_km2 = min(uparea_km2, na.rm = TRUE),
    max_uparea_km2 = max(uparea_km2, na.rm = TRUE),
    log10_uparea_range = log10(max_uparea_km2 / min_uparea_km2),
    .groups = "drop"
  ) |>
  left_join(huc08_attributes, by = "huc8") |>
  left_join(ecoregions, by = "huc8") |>
  left_join(spatial_coverage, by = "huc8") |>
  left_join(huc08_centroids, by = "huc8") |>
  relocate(huc8_name, states, l1_code, l1_ecoregion, centroid_longitude, centroid_latitude,
           huc8_area_km2, retained_catchment_area_km2, pct_area_covered, n_catchments,
           .after = huc8) |>
  arrange(huc8)


# 5. Checks and outputs --------------------------------------------------------

stopifnot(
  !anyNA(comid_huc08_key$huc8),
  sum(is.na(comid_huc08_key$unitarea_km2)) == 66,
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
