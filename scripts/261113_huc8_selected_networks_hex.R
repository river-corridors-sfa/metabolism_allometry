# Selected, intact HUC8 networks in cumulative watershed area vs cumulative
# upstream metabolic flux (g O2 d-1).
# Run from repository root after or instead of the companion allometry script.
source("scripts/261113_huc8_nearly_complete_network_allometry.R")
library(hexbin)

route_points <- function(d, process) {
  n <- nrow(d)
  parent <- match(d$nxt_dw, d$comid)
  parent[is.na(parent)] <- 0L
  incoming <- tabulate(parent[parent > 0L], nbins = n)
  local_flux <- d$rate * d$stream_area_m2
  flux <- local_flux
  stream <- d$stream_area_m2
  watershed <- d$unitarea
  queue <- which(incoming == 0L)
  head <- 1L
  while (head <= length(queue)) {
    i <- queue[head]; head <- head + 1L
    j <- parent[i]
    if (j > 0L) {
      flux[j] <- flux[j] + flux[i]
      stream[j] <- stream[j] + stream[i]
      watershed[j] <- watershed[j] + watershed[i]
      incoming[j] <- incoming[j] - 1L
      if (incoming[j] == 0L) queue <- c(queue, j)
    }
  }
  stopifnot(head - 1L == n,
            abs(sum(flux[parent == 0L]) - sum(local_flux)) < 1e-6 * sum(local_flux),
            abs(sum(stream[parent == 0L]) - sum(d$stream_area_m2)) < 1e-6 * sum(d$stream_area_m2),
            abs(sum(watershed[parent == 0L]) - sum(d$unitarea)) < 1e-6 * sum(d$unitarea))
  tibble(huc = d$huc[1], process = process, comid = d$comid,
         cumulative_watershed_km2 = watershed,
         cumulative_stream_area_m2 = stream,
         cumulative_flux_g_o2_d = flux)
}

fitted <- results |> filter(status == "fit")
points <- fitted |> group_split(huc, process) |> map_dfr(function(s) {
  d <- base |> filter(huc == s$huc[1]) |>
    left_join(selected_rates |> select(comid, rate = all_of(s$process[1])), by = "comid")
  route_points(d, s$process[1])
})
stopifnot(n_distinct(paste(points$huc, points$process)) == nrow(fitted),
          all(is.finite(points$cumulative_flux_g_o2_d) &
                points$cumulative_flux_g_o2_d > 0),
          all(points$cumulative_watershed_km2 > 0))
write_csv(points, "figures/figure_3_huc8_selected_networks_flux_hex_points.csv")

# One continuous hinge fit per process in log10-log10 space. Search the
# interior 10th–90th percentile of log-area to avoid endpoint breakpoints.
fit_break <- function(d) {
  x <- log10(d$cumulative_watershed_km2)
  y <- log10(d$cumulative_flux_g_o2_d)
  objective <- function(cut) {
    X <- cbind(1, x, pmax(0, x - cut))
    fit <- lm.fit(X, y)
    sum(fit$residuals^2)
  }
  limits <- unname(quantile(x, c(.1, .9)))
  opt <- optimize(objective, interval = limits)
  cut <- opt$minimum
  fit <- lm.fit(cbind(1, x, pmax(0, x - cut)), y)
  co <- fit$coefficients
  tibble(process = d$process[1], breakpoint_km2 = 10^cut,
         slope_below = co[2], slope_above = co[2] + co[3],
         log10_intercept = co[1], hinge_coefficient = co[3],
         n_points = length(x), rss = opt$objective,
         r2 = 1 - opt$objective / sum((y - mean(y))^2))
}
segmented <- points |> group_split(process) |> map_dfr(fit_break)
stopifnot(nrow(segmented) == 2, all(is.finite(segmented$breakpoint_km2)))
write_csv(segmented, "figures/figure_3_huc8_selected_networks_segmented_fits.csv")
fit_lines <- segmented |> group_split(process) |> map_dfr(function(s) {
  d <- points |> filter(process == s$process[1])
  x <- seq(log10(min(d$cumulative_watershed_km2)),
           log10(max(d$cumulative_watershed_km2)), length.out = 300)
  cut <- log10(s$breakpoint_km2[1])
  tibble(process = s$process[1], cumulative_watershed_km2 = 10^x,
         cumulative_flux_g_o2_d = 10^(s$log10_intercept[1] +
           s$slope_below[1] * x + s$hinge_coefficient[1] * pmax(0, x - cut)))
})

fig_hex <- ggplot(points, aes(x = cumulative_watershed_km2,
                               y = cumulative_flux_g_o2_d)) +
  geom_hex(bins = 55) +
  geom_line(data = fit_lines, color = "white", linewidth = 2.3) +
  geom_line(data = fit_lines, color = "#C43C39", linewidth = 1.2) +
  facet_wrap(~process, nrow = 1) +
  scale_x_log10(labels = scales::label_number()) +
  scale_y_log10(labels = scales::label_number()) +
  scale_fill_viridis_c(trans = "log10", name = "Reach count") +
  labs(title = "Cumulative upstream metabolic flux by watershed area",
       subtitle = paste0(chosen, " six-component predictions; intact HUC8 networks with ≥95% local-catchment coverage"),
       x = "Cumulative upstream local watershed area (km²)",
       y = "Cumulative upstream metabolic flux (g O₂ d⁻¹)",
       caption = stringr::str_wrap(paste0("Red lines: pooled one-breakpoint log–log fits. Each hex counts routed reach points. Networks: ER ",
                        sum(fitted$process == "ER"), "; GPP ", sum(fitted$process == "GPP"),
                        ". Each local catchment, stream area, and flux is included once per upstream path."), width = 105)) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))
ggsave("figures/figure_3_huc8_selected_networks_flux_hex.png", fig_hex,
       width = 11, height = 5.8, dpi = 300, bg = "white")
cat(sprintf("Hex plot: %s routed reach points from %s eligible HUC8 × process networks.\n",
            nrow(points), nrow(fitted)))
cat("Pooled segmented fits (descriptive; nested reach points are not independent):\n")
print(segmented |> select(process, breakpoint_km2, slope_below, slope_above, r2, n_points))
