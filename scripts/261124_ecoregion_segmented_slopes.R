# Reproduce the original (with-uparea) Figure S2 ecoregion fits from the
# screened 07 input. Run from the repository root.
library(dplyr)
library(segmented)
library(readr)

input <- readRDS("data/processed/07_huc08_allometry_input.rds")
regions <- readRDS("data/processed/04c_comid_huc08_key.rds") |>
  dplyr::select(comid, l1_ecoregion) |>
  distinct(comid, .keep_all = TRUE)
data <- input |>
  transmute(comid = as.character(downstream_comid), month,
            metabolism = metabolism_metric,
            log_area = log10(cumulative_area_km2),
            log_flux = log10(cumulative_flux_g_o2_d)) |>
  inner_join(regions, by = "comid", relationship = "many-to-one") |>
  filter(!is.na(l1_ecoregion), nzchar(l1_ecoregion),
         is.finite(log_area), is.finite(log_flux))

for (metric in c("ER", "GPP")) {
  rows <- lapply(sort(unique(data$l1_ecoregion)), function(region) {
    points <- filter(data, metabolism == metric, l1_ecoregion == region)
    if (nrow(points) < 30 || n_distinct(points$log_area) < 10) return(NULL)
    fit <- tryCatch({
      linear <- lm(log_flux ~ log_area, data = points)
      segmented(linear, seg.Z = ~ log_area,
                psi = list(log_area = median(points$log_area)))
    }, error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    slopes <- slope(fit)$log_area[, "Est."]
    tibble(ecoregion = region, n_reach_months = nrow(points),
           n_reaches = n_distinct(points$comid),
           breakpoint_km2 = 10^unname(fit$psi[1, "Est."]),
           slope_below_breakpoint = unname(slopes[1]),
           slope_above_breakpoint = unname(slopes[2]))
  })
  result <- bind_rows(rows)
  write_csv(result, paste0("figures/12_", tolower(metric),
                           "_ecoregion_segmented_slopes.csv"))
  print(result, n = Inf)
}
