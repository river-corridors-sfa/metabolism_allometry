# Three complete July GPP HUC8 networks: map and segmented area scaling.
# Run from the repository root.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(sf)
  library(ggplot2)
  library(patchwork)
  library(hexbin)
  library(scales)
})

ids <- c("10080012", "18010202", "14040102")
classes <- c("Sublinear", "Linear-ish", "Superlinear")
point_path <- "figures/figure_3_huc8_selected_networks_flux_hex_points.csv"
audit_path <- "figures/figure_3_huc8_network_allometry.csv"
river_path <- "data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"
boundary_path <- "data/processed/04c_huc08_boundaries.gpkg"
rate_path <- "data/processed/03_filtered_no_uparea_monthly_metabolism.rds"

points <- read_csv(point_path, col_types = cols(huc = col_character(), .default = col_guess()), show_col_types = FALSE) |>
  filter(huc %in% ids, process == "GPP")
audit <- read_csv(audit_path, col_types = cols(huc = col_character(), .default = col_guess()), show_col_types = FALSE) |>
  filter(huc %in% ids, process == "GPP")
stopifnot(nrow(audit) == 3, all(audit$status == "fit"), all(audit$period == "July"),
          all(audit$n_reaches_positive == audit$n_reaches_total),
          all(audit$completeness_pct == 100))

boundary <- st_read(boundary_path, quiet = TRUE) |>
  mutate(huc8 = as.character(huc8)) |>
  filter(huc8 %in% ids) |>
  st_transform(5070)
river <- st_read(river_path, quiet = TRUE) |>
  mutate(comid = as.character(comid), huc = as.character(huc)) |>
  filter(huc %in% ids) |>
  st_transform(5070)
rates <- readRDS(rate_path) |>
  as_tibble() |>
  transmute(comid = as.character(comid), month = as.integer(month),
            gpp = as.numeric(gpp_g_o2_m2_d)) |>
  filter(month == 7, comid %in% river$comid)
stopifnot(nrow(river) == sum(audit$n_reaches_total),
          nrow(rates) == nrow(river), !anyDuplicated(rates$comid),
          all(is.finite(rates$gpp) & rates$gpp > 0))
river <- left_join(river, rates |> select(comid, gpp), by = "comid")

fit_one <- function(d) {
  x <- log10(d$cumulative_watershed_km2)
  y <- log10(d$cumulative_flux_g_o2_d)
  objective <- function(cut) {
    m <- lm.fit(cbind(1, x, pmax(0, x - cut)), y)
    sum(m$residuals^2)
  }
  cut <- optimize(objective, interval = unname(quantile(x, c(.1, .9))))$minimum
  m <- lm.fit(cbind(1, x, pmax(0, x - cut)), y)
  b <- m$coefficients
  list(cut = cut, below = b[2], above = b[2] + b[3],
       intercept = b[1], hinge = b[3],
       r2 = 1 - sum(m$residuals^2) / sum((y - mean(y))^2),
       n_above = sum(x > cut))
}

map_panels <- vector("list", 3)
scale_panels <- vector("list", 3)
fit_rows <- vector("list", 3)
hex_count_limit <- max(vapply(split(points, points$huc), function(d) {
  hexbin::hexbin(log10(d$cumulative_watershed_km2),
                 log10(d$cumulative_flux_g_o2_d), xbins = 24)@count |> max()
}, numeric(1)))
for (i in seq_along(ids)) {
  id <- ids[i]
  bd <- boundary |> filter(huc8 == id)
  rv <- river |> filter(huc == id)
  d <- points |> filter(huc == id)
  stopifnot(nrow(bd) == 1, nrow(rv) == nrow(d),
            setequal(rv$comid, d$comid))
  f <- fit_one(d)
  fit_rows[[i]] <- tibble(huc8 = id, huc8_name = bd$huc8_name,
                          class = classes[i], n_reaches = nrow(d),
                          breakpoint_km2 = 10^f$cut,
                          slope_below = f$below, slope_above = f$above,
                          n_above = f$n_above, r2 = f$r2)
  map_panels[[i]] <- ggplot() +
    geom_sf(data = bd, fill = "#F5F8F7", color = "#596871", linewidth = .35) +
    geom_sf(data = rv, aes(color = gpp), linewidth = .8, lineend = "round") +
    scale_color_viridis_c(option = "D", trans = "log10", limits = range(river$gpp),
                          name = expression("Local July GPP (g O"[2]*" m"^{-2}*" d"^{-1}*")"),
                          guide = guide_colorbar(direction = "vertical", title.position = "top",
                                                 barheight = grid::unit(38, "mm"),
                                                 barwidth = grid::unit(5, "mm"))) +
    coord_sf(datum = NA) +
    labs(title = paste0(letters[i], "  |  ", bd$huc8_name, ", ", bd$states),
         subtitle = paste0(classes[i], "  ·  HUC8 ", id)) +
    theme_void(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 13),
          plot.subtitle = element_text(color = "#52626A", size = 10),
          legend.position = "right", legend.title = element_text(size = 9),
          plot.margin = margin(5, 10, 5, 10))

  x <- log10(d$cumulative_watershed_km2)
  y <- log10(d$cumulative_flux_g_o2_d)
  xlim <- range(x) + c(-.08, .08)
  ylim <- range(y) + c(-.08, .08)
  xx <- seq(min(x), max(x), length.out = 250)
  line <- tibble(x = xx, y = f$intercept + f$below * xx + f$hinge * pmax(0, xx - f$cut))
  scale_panels[[i]] <- ggplot(tibble(x = x, y = y), aes(x, y)) +
    geom_hex(aes(fill = after_stat(count)), bins = 24) +
    geom_vline(xintercept = f$cut, linetype = "dashed", color = "#73818A", linewidth = .45) +
    geom_line(data = line, aes(x, y), color = "white", linewidth = 2.3) +
    geom_line(data = line, aes(x, y), color = "#162D3A", linewidth = 1.1) +
    scale_fill_viridis_c(option = "D", trans = "sqrt", limits = c(1, hex_count_limit),
                         oob = scales::squish,
                         name = "Reaches per hexagon",
                         guide = guide_colorbar(direction = "vertical", title.position = "top",
                                                barheight = grid::unit(38, "mm"),
                                                barwidth = grid::unit(5, "mm"))) +
    scale_x_continuous(labels = function(v) label_number()(10^v),
                       breaks = log10(c(10, 30, 100, 300, 1000, 3000, 10000))) +
    scale_y_continuous(labels = function(v) label_number(scale_cut = cut_short_scale())(10^v),
                       breaks = pretty(y, 4)) +
    coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE) +
    geom_label(data = tibble(
      x = xlim[1] + .05 * diff(xlim), y = ylim[2] - .05 * diff(ylim),
      label = sprintf("Above-break slope = %.2f\nBreakpoint = %.0f km²", f$above, 10^f$cut)),
      aes(x, y, label = label), inherit.aes = FALSE,
      hjust = 0, vjust = 1, size = 3.3, linewidth = 0,
      fill = alpha("white", .88), color = "#1B303A") +
    labs(x = "Cumulative upstream watershed area (km²)",
         y = if (i == 1) expression("Cumulative upstream GPP (g O"[2]*" d"^{-1}*")") else NULL) +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(color = "#E3E9EA", linewidth = .3),
          panel.border = element_rect(color = "#9EAAAF", fill = NA, linewidth = .4),
          legend.position = "right", legend.title = element_text(size = 9),
          plot.margin = margin(5, 10, 5, 10),
          axis.title.x = element_text(size = 10), axis.title.y = element_text(size = 10))
}

fits <- bind_rows(fit_rows)
stopifnot(fits$slope_above[1] < .95,
          fits$slope_above[2] >= .95, fits$slope_above[2] <= 1.05,
          fits$slope_above[3] > 1.05)
write_csv(fits, "figures/figure_3_three_huc8_gpp_scaling_examples_fits.csv")

fig <- (map_panels[[1]] | map_panels[[2]] | map_panels[[3]]) /
       (scale_panels[[1]] | scale_panels[[2]] | scale_panels[[3]]) +
  plot_layout(heights = c(1, 1.15), guides = "collect") +
  plot_annotation(caption = "July GPP; every mapped reach has a positive prediction. Hexagons count routed reaches. Lines are HUC8-specific continuous log-log breakpoint fits; slopes are descriptive.")

ggsave("figures/figure_3_three_huc8_gpp_scaling_examples.png", fig,
       width = 15, height = 9.5, dpi = 300, bg = "white")
ggsave("figures/figure_3_three_huc8_gpp_scaling_examples.pdf", fig,
       width = 15, height = 9.5, bg = "white", device = cairo_pdf)
print(fits)
