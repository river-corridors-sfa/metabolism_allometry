# Monthly Gate 5 diagnostics. Each available reach-month has equal weight.
library(tidyverse)
library(sf)
raw <- "data/raw/dryad_data"
cache <- "data/processed/01ad_gate5"
sites <- read_csv(file.path(raw, "scaling_dataset_Qmonth_06082024.csv"),
                  col_select = c(COMID, uparea), show_col_types = FALSE)
stopifnot(nrow(sites) == 175116, !anyDuplicated(sites$COMID), all(sites$uparea > 0))

# Locate reaches by a point inside their Dryad catchment in CONUS Albers.
locations <- file.path(cache, "locations.rds")
if (!file.exists(locations)) {
  basins <- read_sf(file.path(raw, "MERIT_Hydro_CONUS_catchments"))
  xy <- basins |> st_geometry() |> st_transform(5070) |> st_point_on_surface() |> st_coordinates()
  points <- tibble(COMID = basins$COMID, x = xy[,1], y = xy[,2])
  stopifnot(!anyDuplicated(points$COMID), all(sites$COMID %in% points$COMID))
  saveRDS(points, locations)
  rm(basins)
}
sites <- sites |> left_join(readRDS(locations), by = "COMID") |>
  mutate(across(c(x, y), ~ floor(.x / 100000) * 100 + 50),
         decade = floor(log10(uparea)))
stopifnot(!anyNA(sites))


# Verify the saved grid independently before comparing A with D.
diagnose <- function(process) {
  d <- read_csv(file.path(cache, paste0(process, ".csv")), col_types = "ddldd")
  stopifnot(!nrow(problems(d)), nrow(d) == 12 * nrow(sites),
            all(d$month %in% 1:12), all(d$COMID %in% sites$COMID),
            !anyDuplicated(d[c("COMID", "month")]), !anyNA(d$missing_input),
            !any(is.infinite(d$A)), identical(d$D, pmax(0, d$A)))
  d <- d |> left_join(sites, by = "COMID") |>
    mutate(delta = D - A, changed = delta > 0)
  changes <- d$delta[which(d$changed)]
  print(process)
  if (process == "GPP") print(sum(d$A > 30, na.rm = TRUE))
  print(d |> filter(missing_input) |> count(COMID))
  print(d |> filter(changed) |> count(COMID) |> count(n))
  print(d |> count(month, missing_input, missing = is.na(A)), n = Inf)
  print(d |> slice_min(A, n = 3) |> bind_rows(slice_max(d, A, n = 3)))
  summary <- map_dfr(c("A", "D"), function(model) {
    rates <- d[[model]]
    tibble(process, model, available = sum(!is.na(rates)), missing = sum(is.na(rates)),
           reaches_missing = n_distinct(d$COMID[is.na(rates)]),
           zeros = sum(rates == 0, na.rm = TRUE), mean = mean(rates, na.rm = TRUE),
           min = min(rates, na.rm = TRUE), p01 = quantile(rates, .01, na.rm = TRUE),
           median = median(rates, na.rm = TRUE), p99 = quantile(rates, .99, na.rm = TRUE),
           max = max(rates, na.rm = TRUE))
  })
  summary[2, c("changed", "reaches_changed", "pct_changed", "mean_delta",
               "mean_changed", "median_changed", "p95_changed", "max_changed")] <-
    list(length(changes), n_distinct(d$COMID[which(d$changed)]),
         100 * mean(d$changed, na.rm = TRUE), mean(d$delta, na.rm = TRUE),
         mean(changes), median(changes), quantile(changes, .95), max(changes))
  compare <- function(...) {
    d |> group_by(...) |>
      summarise(process = process, n = sum(!is.na(A)), missing = sum(is.na(A)),
                pct = 100 * mean(changed, na.rm = TRUE),
                increase = mean(delta, na.rm = TRUE),
                magnitude = mean(delta[which(changed)]), .groups = "drop")
  }
  list(summary = summary, grid = compare(x, y), season = compare(month, decade),
       month = compare(month), area = compare(decade))
}

results <- map(c("GPP", "ER"), diagnose) |> list_transpose() |> map(bind_rows)
write_csv(results$summary, "figures/B1_metabolism_prediction_and_validation/01ae_gate5.csv", na = "")
print(results$month, n = Inf)
print(results$area, n = Inf)
# Report well-sampled hotspot cell centers in longitude and latitude.
hot <- results$grid |> filter(n >= 1200) |> group_by(process) |> slice_max(pct, n = 4)
print(hot |> mutate(x = x * 1000, y = y * 1000) |> st_as_sf(coords = c("x", "y"), crs = 5070) |> st_transform(4326))
print(results$season |> group_by(process) |> slice_max(pct, n = 3))

# Use the same scale for GPP and ER within each metric.
library(patchwork)
panel <- function(metric, title, spatial) {
  z <- if (spatial) results$grid else results$season
  z <- z |> mutate(process = factor(process, c("GPP", "ER")))
  p <- ggplot(z, aes(fill = .data[[metric]])) +
    facet_wrap(~process, nrow = 1) +
    scale_fill_viridis_c(option = "magma", direction = -1, transform = "sqrt",
                         limits = c(0, NA), name = NULL) +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 12) +
    theme(panel.grid = element_blank(), strip.text = element_text(face = "bold"))
  if (spatial) {
    p + geom_tile(aes(x, y, alpha = n >= 360), width = 100, height = 100) +
      scale_alpha_manual(values = c(.35, 1), guide = "none") +
      coord_equal() + theme(axis.text = element_blank())
  } else {
    p + geom_tile(aes(month, decade), colour = "white") +
      scale_x_continuous(breaks = 1:12, labels = month.abb, expand = c(0, 0)) +
      scale_y_continuous(breaks = 1:6, labels = parse(text = paste0("10^", 1:6)),
                         expand = c(0, 0)) +
      labs(y = "Area band start (km²)")
  }
}
for (spatial in c(TRUE, FALSE)) {
  caption <- if (spatial) {
    "100 km cells in CONUS Albers. Faded cells contain fewer than 30 reaches. White areas have no reaches."
  } else {
    "Each band extends to ten times its lower bound, exclusive. Area is the upstream watershed area."
  }
  fig <- panel("pct", "Reach-months raised to zero (%)", spatial) /
    panel("increase", "Mean increase across all available reach-months (g O₂ m⁻² d⁻¹)", spatial) +
    plot_annotation(caption = caption)
  file <- if (spatial) "map" else "season"
  ggsave(paste0("figures/B1_metabolism_prediction_and_validation/01ae_gate5_", file, ".png"), fig, width = 12,
         height = if (spatial) 9 else 7, dpi = 180, bg = "white", device = ragg::agg_png)
}
