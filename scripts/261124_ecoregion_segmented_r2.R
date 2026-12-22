# Segment-specific descriptive R2 at the original Figure S2 breakpoints.
# Run from the repository root after 261124_ecoregion_segmented_slopes.R.
library(dplyr)
library(readr)

input <- readRDS("data/processed/07_huc08_allometry_input.rds")
regions <- readRDS("data/processed/04c_comid_huc08_key.rds") |>
  dplyr::select(comid, l1_ecoregion) |>
  distinct(comid, .keep_all = TRUE)
data <- input |>
  transmute(comid = as.character(downstream_comid),
            metabolism = metabolism_metric,
            log_area = log10(cumulative_area_km2),
            log_flux = log10(cumulative_flux_g_o2_d)) |>
  inner_join(regions, by = "comid", relationship = "many-to-one") |>
  filter(is.finite(log_area), is.finite(log_flux))

for (metric in c("ER", "GPP")) {
  fitted <- read_csv(paste0("figures/12_", tolower(metric),
                            "_ecoregion_segmented_slopes.csv"),
                     show_col_types = FALSE)
  rows <- lapply(seq_len(nrow(fitted)), function(i) {
    region <- fitted$ecoregion[i]
    breakpoint <- fitted$breakpoint_km2[i]
    points <- filter(data, metabolism == metric, l1_ecoregion == region)
    below <- filter(points, log_area < log10(breakpoint))
    above <- filter(points, log_area >= log10(breakpoint))
    tibble(ecoregion = region, breakpoint_km2 = breakpoint,
           n_below = nrow(below), n_above = nrow(above),
           r2_below_breakpoint = summary(lm(log_flux ~ log_area, data = below))$r.squared,
           r2_above_breakpoint = summary(lm(log_flux ~ log_area, data = above))$r.squared)
  })
  result <- bind_rows(rows)
  write_csv(result, paste0("figures/12_", tolower(metric),
                           "_ecoregion_segmented_r2.csv"))
  print(result, n = Inf, width = Inf)
}
