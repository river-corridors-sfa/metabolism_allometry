# Standalone Naches HUC10 MERIT v07 / NHDPlus HR spatial crosswalk pilot.
# Run from the repository root: Rscript scripts/261120_naches_merit_nhdhr_pilot.R
library(sf)
library(dplyr)
library(readr)
library(ggplot2)
library(nhdplusTools)

huc8 <- "17030002"
huc10 <- "1703000202" # Rattlesnake Creek–Naches River
out <- "data/processed/naches_huc10_nhdhr_pilot"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
merit_path <- "data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"
merit_all <- read_sf(merit_path) %>%
  filter(as.character(huc) == huc8) %>%
  mutate(merit_comid = as.character(comid)) %>%
  select(merit_comid, merit_uparea_km2 = uparea, merit_order = order)
stopifnot(nrow(merit_all) > 0, !anyDuplicated(merit_all$merit_comid))

huc_path <- file.path(out, "naches_huc10.gpkg")
nhd_path <- file.path(out, "naches_huc10_nhdhr_network_flowlines.gpkg")
if (!file.exists(huc_path)) {
  huc <- get_huc(id = huc10, type = "huc10")
  st_write(huc, huc_path, quiet = TRUE)
}
huc <- read_sf(huc_path)
merit <- merit_all[lengths(st_intersects(merit_all, huc)) > 0, ]
merit <- suppressWarnings(st_intersection(merit, st_geometry(huc)))
stopifnot(nrow(merit) > 0)
if (!file.exists(nhd_path)) {
  nhd <- get_nhdphr(AOI = st_as_sfc(st_bbox(huc)),
                     type = "networknhdflowline", buffer = 0, page_size = 1000)
  stopifnot(!is.null(nhd), nrow(nhd) > 0)
  st_write(nhd, nhd_path, quiet = TRUE)
}
nhd <- read_sf(nhd_path)
names(nhd) <- tolower(names(nhd))
st_geometry(nhd) <- names(nhd)[vapply(nhd, inherits, logical(1), "sfc")][1]
id_col <- intersect(c("nhdplusid", "comid"), names(nhd))[1]
stopifnot(!is.na(id_col))
nhd <- nhd %>% mutate(nhd_id = as.character(.data[[id_col]]))

# UTM zone 10N gives local metric distances. Restrict NHD candidates to the
# basin plus a 250 m edge allowance, while retaining boundary matches.
crs_m <- 32610
merit <- st_transform(merit, crs_m)
huc <- st_transform(huc, crs_m)
nhd <- st_transform(nhd, crs_m)
nhd <- nhd[lengths(st_intersects(nhd, st_buffer(st_union(huc), 250))) > 0, ]
stopifnot(nrow(nhd) > 0)

nearest_idx <- st_nearest_feature(merit, nhd)
nearest_m <- as.numeric(st_distance(merit, nhd[nearest_idx, ], by_element = TRUE))
hits_250 <- st_is_within_distance(merit, nhd, dist = 250)
candidate_rows <- lapply(seq_len(nrow(merit)), function(i) {
  j <- hits_250[[i]]
  if (!length(j)) return(NULL)
  tibble(merit_comid = merit$merit_comid[i], nhd_id = nhd$nhd_id[j],
         distance_m = as.numeric(st_distance(merit[i, ], nhd[j, ])))
})
candidates <- bind_rows(candidate_rows)
write_csv(candidates, file.path(out, "candidates_within_250m.csv"))

# Rank close candidates by shared length in a 50 m MERIT corridor. This is
# diagnostic for parallel/segmented reaches, not a forced one-to-one crosswalk.
if (nrow(candidates)) {
  candidates$overlap_m <- vapply(seq_len(nrow(candidates)), function(k) {
    i <- match(candidates$merit_comid[k], merit$merit_comid)
    j <- match(candidates$nhd_id[k], nhd$nhd_id)
    crossing <- suppressWarnings(st_intersection(st_buffer(merit[i, ], 50), nhd[j, ]))
    if (!nrow(crossing)) 0 else sum(as.numeric(st_length(crossing)))
  }, numeric(1))
}
write_csv(candidates, file.path(out, "candidates_with_overlap.csv"))

crosswalk <- tibble(
  merit_comid = merit$merit_comid,
  nhd_id = nhd$nhd_id[nearest_idx],
  distance_m = nearest_m,
  merit_uparea_km2 = merit$merit_uparea_km2,
  merit_order = merit$merit_order,
  n_candidates_50m = lengths(st_is_within_distance(merit, nhd, dist = 50)),
  n_candidates_100m = lengths(st_is_within_distance(merit, nhd, dist = 100)),
  n_candidates_250m = lengths(hits_250)
)
for (field in c("totdasqkm", "areasqkm", "streamorde", "streamorder")) {
  if (field %in% names(nhd)) crosswalk[[paste0("nhd_", field)]] <- nhd[[field]][nearest_idx]
}
crosswalk <- crosswalk %>%
  mutate(n_merit_same_nhd = as.integer(ave(nhd_id, nhd_id, FUN = length)))
crosswalk$sample_fraction_within_50m <- vapply(seq_len(nrow(merit)), function(i) {
  pts <- st_cast(st_line_sample(st_geometry(merit[i, ]), n = 100), "POINT")
  mean(lengths(st_is_within_distance(pts, nhd, dist = 50)) > 0)
}, numeric(1))
best_overlap <- candidates %>%
  group_by(merit_comid) %>%
  slice_max(overlap_m, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(merit_comid, overlap_nhd_id = nhd_id,
            overlap_distance_m = distance_m, max_overlap_m = overlap_m)
crosswalk <- crosswalk %>% left_join(best_overlap, by = "merit_comid") %>%
  mutate(nearest_is_max_overlap = nhd_id == overlap_nhd_id)
crosswalk$overlap_nhd_totdasqkm <- if ("totdasqkm" %in% names(nhd))
  nhd$totdasqkm[match(crosswalk$overlap_nhd_id, nhd$nhd_id)] else NA_real_
crosswalk$n_candidates_overlap_gt_50m <- vapply(crosswalk$merit_comid, function(id)
  sum(candidates$merit_comid == id & candidates$overlap_m > 50), integer(1))
write_csv(crosswalk, file.path(out, "nearest_crosswalk.csv"))

summary <- tibble(
  n_merit = nrow(merit), n_nhd = nrow(nhd),
  pct_within_50m = 100 * mean(nearest_m <= 50),
  pct_within_100m = 100 * mean(nearest_m <= 100),
  pct_within_250m = 100 * mean(nearest_m <= 250),
  median_distance_m = median(nearest_m),
  p90_distance_m = unname(quantile(nearest_m, .9)),
  n_multiple_candidates_50m = sum(crosswalk$n_candidates_50m > 1),
  n_multiple_candidates_100m = sum(crosswalk$n_candidates_100m > 1),
  n_multiple_candidates_250m = sum(crosswalk$n_candidates_250m > 1),
  n_merit_sharing_nearest_nhd = sum(crosswalk$n_merit_same_nhd > 1),
  n_nearest_is_max_overlap = sum(crosswalk$nearest_is_max_overlap),
  median_nhd_segments_overlap_gt_50m = median(crosswalk$n_candidates_overlap_gt_50m),
  median_sample_fraction_within_50m = median(crosswalk$sample_fraction_within_50m),
  n_sample_coverage_below_90pct = sum(crosswalk$sample_fraction_within_50m < .9)
)
if ("nhd_totdasqkm" %in% names(crosswalk)) {
  valid <- crosswalk$distance_m <= 100 &
    is.finite(crosswalk$merit_uparea_km2) &
    is.finite(crosswalk$nhd_totdasqkm) &
    crosswalk$merit_uparea_km2 > 0 & crosswalk$nhd_totdasqkm > 0
  summary$n_area_pairs_100m <- sum(valid)
  summary$median_area_ratio_nhd_merit <- if (sum(valid))
    median(crosswalk$nhd_totdasqkm[valid] / crosswalk$merit_uparea_km2[valid]) else NA_real_
  ratio_nearest <- crosswalk$nhd_totdasqkm / crosswalk$merit_uparea_km2
  ratio_overlap <- crosswalk$overlap_nhd_totdasqkm / crosswalk$merit_uparea_km2
  summary$n_nearest_area_within_factor_2 <- sum(ratio_nearest >= .5 & ratio_nearest <= 2, na.rm = TRUE)
  summary$n_overlap_area_within_factor_2 <- sum(ratio_overlap >= .5 & ratio_overlap <= 2, na.rm = TRUE)
}
order_col <- intersect(c("nhd_streamorde", "nhd_streamorder"), names(crosswalk))[1]
if (!is.na(order_col)) {
  valid <- crosswalk$distance_m <= 100 &
    !is.na(crosswalk$merit_order) & !is.na(crosswalk[[order_col]])
  summary$n_order_pairs_100m <- sum(valid)
  summary$median_order_difference_nhd_minus_merit <- if (sum(valid))
    median(as.numeric(crosswalk[[order_col]][valid]) -
             as.numeric(crosswalk$merit_order[valid])) else NA_real_
}
write_csv(summary, file.path(out, "summary.csv"))

map_merit <- merit %>% left_join(crosswalk %>%
  select(merit_comid, sample_fraction_within_50m), by = "merit_comid") %>%
  mutate(match_class = case_when(sample_fraction_within_50m >= .9 ~ "≥90% within 50 m",
                                 sample_fraction_within_50m >= .5 ~ "50–90% within 50 m",
                                 TRUE ~ "<50% within 50 m"))
p <- ggplot() + geom_sf(data = huc, fill = NA, color = "grey70") +
  geom_sf(data = nhd, color = "#4a90a4", linewidth = .17, alpha = .7) +
  geom_sf(data = map_merit, aes(color = match_class), linewidth = .8) +
  scale_color_manual(values = c("≥90% within 50 m" = "#20833b", "50–90% within 50 m" = "#e67e22",
                                "<50% within 50 m" = "#c52832")) +
  labs(title = "Naches HUC10: MERIT v07 versus NHDPlus HR", subtitle = "NHDPlus HR in blue; MERIT colored by sampled line coverage", color = "MERIT match") +
  theme_minimal()
ggsave(file.path(out, "network_overlay.png"), p, width = 9, height = 7, dpi = 200)
print(summary)
