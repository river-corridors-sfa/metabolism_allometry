# Three complete July GPP HUC8 networks: map and log-log area scaling.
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

source("scripts/261222_gpp_break.R")
# Run with --headwater to save a separate anchored comparison.
# --classes uses examples from 261222_screen_gpp.R with unscaled cumulative flux.
classes <- "--classes" %in% commandArgs(trailingOnly = TRUE)
compare <- "--compare" %in% commandArgs(trailingOnly = TRUE)
anchor <- compare || "--headwater" %in% commandArgs(trailingOnly = TRUE)
prefix <- if (compare) "figures/figure_1_headwater_segments" else if (anchor) "figures/figure_1_headwater" else "figures/figure_1_three_huc8_gpp_scaling_examples"
ids <- c("10080012", "18010202", "14040102")
if (classes) {
  compare <- TRUE
  anchor <- FALSE
  prefix <- "figures/figure_1_gpp_classes_v2"
  ids <- c("03050102", "05050009", "02050101")
}
# 261113_huc8_selected_networks_hex.R sums July rate × reach area upstream.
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
          all(near(audit$completeness_pct, 100)))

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
            er = er_g_o2_m2_d, gpp = as.numeric(gpp_g_o2_m2_d)) |>
  filter(month == 7, comid %in% river$comid)
stopifnot(nrow(river) == sum(audit$n_reaches_total),
          nrow(rates) == nrow(river), !anyDuplicated(rates$comid),
          all(is.finite(rates$gpp) & rates$gpp > 0))
if (classes) stopifnot(all(is.finite(rates$er) & rates$er > 0))
areas <- read_csv("data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv",
                  col_select = c(COMID, lengthkm, merit_width),
                  col_types = cols(COMID = col_character(), .default = col_double()),
                  show_col_types = FALSE) |>
  filter(COMID %in% river$comid) |>
  transmute(comid = COMID, stream_area_m2 = lengthkm * 1000 * merit_width)
stopifnot(!anyDuplicated(areas$comid))
river <- river |>
  left_join(rates, by = "comid") |>
  left_join(areas, by = "comid") |>
  mutate(reach_gpp = gpp * stream_area_m2)
stopifnot(all(is.finite(river$reach_gpp) & river$reach_gpp > 0))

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
  x <- log10(d$cumulative_watershed_km2)
  raw_y <- log10(d$cumulative_flux_g_o2_d)
  raw_fit <- lm(raw_y ~ x)
  hw <- !as.character(d$comid) %in% as.character(rv$nxt_dw)
  stopifnot(any(hw), all.equal(d$cumulative_flux_g_o2_d[hw],
            rv$reach_gpp[match(as.character(d$comid[hw]), rv$comid)], tolerance = 1e-6))
  # Equal weight per source reach, arithmetic mean on the original scale.
  baseline <- mean(d$cumulative_flux_g_o2_d[hw] / d$cumulative_watershed_km2[hw])
  scaled <- d$cumulative_flux_g_o2_d / baseline
  hw_ratio <- mean(scaled[hw] / d$cumulative_watershed_km2[hw])
  y <- if (anchor) log10(scaled) else raw_y
  fit <- lm(y ~ x)
  stopifnot(abs(hw_ratio - 1) < 1e-12, abs(coef(fit)[2] - coef(raw_fit)[2]) < 1e-12)
  reference <- if (anchor) 0 else mean(y - x)
  fit_rows[[i]] <- tibble(huc8 = id, huc8_name = bd$huc8_name,
                          n_reaches = nrow(d), log10_intercept = coef(fit)[1],
                          slope = coef(fit)[2], r2 = summary(fit)$r.squared,
                          reference_log10_intercept = reference)
  if (anchor) fit_rows[[i]] <- mutate(fit_rows[[i]], n_headwaters = sum(hw),
    divisor_g_o2_d_km2 = baseline, mean_headwater_ratio = hw_ratio,
    raw_slope = coef(raw_fit)[2], raw_r2 = summary(raw_fit)$r.squared)
  map_panels[[i]] <- ggplot() +
    geom_sf(data = bd, fill = "#F5F8F7", color = "#596871", linewidth = .35) +
    geom_sf(data = rv, aes(color = reach_gpp), linewidth = .8, lineend = "round") +
    scale_color_viridis_c(option = "D", trans = "log10", limits = range(river$reach_gpp),
                          labels = label_number(scale_cut = cut_short_scale()),
                          name = expression("July reach GPP (g O"[2]*" d"^{-1}*")"),
                          guide = guide_colorbar(direction = "vertical", title.position = "top",
                                                 barheight = grid::unit(38, "mm"),
                                                 barwidth = grid::unit(5, "mm"))) +
    coord_sf(datum = NA) +
    labs(title = paste("HUC8", id)) +
    theme_void(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 13, hjust = .5),
          legend.position = "right", legend.title = element_text(size = 9),
          plot.margin = margin(5, 10, 5, 10))

  xlim <- range(x) + c(-.08, .08)
  ylim <- range(y, if (anchor) x, fitted(fit)) + c(-.08, .08)
  line <- tibble(x = range(x), y = predict(fit, newdata = data.frame(x = range(x))))
  overlays <- NULL
  annotations <- geom_label(data = tibble(
      x = xlim[1] + .05 * diff(xlim), y = ylim[2] - .05 * diff(ylim),
      label = sprintf("Slope = %.2f", coef(fit)[2])),
      aes(x, y, label = label), inherit.aes = FALSE,
      hjust = 0, vjust = 1, size = 3.3, linewidth = 0,
      fill = alpha("white", .88), color = "#1B303A")
  if (compare) {
    segmented <- fit_break(x,y,fit)
    k <- segmented$k
    b <- segmented$b
    below <- segmented$below
    slopes <- segmented$slopes
    scores <- segmented$scores
    fit_rows[[i]] <- mutate(fit_rows[[i]], breakpoint_km2=10^k,
      n_below=sum(below), n_above=sum(!below), slope_below=slopes[2],
      r2_below=scores[2], slope_above=slopes[3], r2_above=scores[3])
    bend <- tibble(x=c(min(x), k, max(x)), y=b[1]+b[2]*x+b[3]*pmax(0,x-k))
    accent <- "#BE145B"
    overlays <- list(
      geom_vline(xintercept=k, color=accent, linetype="dotted", linewidth=.75),
      geom_line(data=bend, color="white", linewidth=1.85),
      geom_line(data=bend, color=accent, linewidth=.95))
    labels <- c(sprintf("%s slope = %.2f, R² = %s", c("Overall","Below","Above"), slopes, ifelse(scores >= .995, sprintf("%.3f", scores), sprintf("%.2f", scores))),
                sprintf("Breakpoint = %.0f km²", 10^k))
    annotations <- lapply(1:4, function(j) annotate("label",
      x=xlim[1]+.025*diff(xlim), y=ylim[2]-(.025+.052*(j-1))*diff(ylim),
      label=labels[j], color=if(j==1) "#162D3A" else accent, fill="white",
      linewidth=0, size=3.15, hjust=0, vjust=1))
  }
  scale_panels[[i]] <- ggplot(tibble(x = x, y = y), aes(x, y)) +
    geom_hex(aes(fill = after_stat(count)), bins = 24) +
    geom_abline(intercept = reference, slope = 1, linetype = "dashed",
                color = "#BB521B", linewidth = .85) +
    geom_line(data = line, aes(x, y), color = "white", linewidth = 2.3) +
    geom_line(data = line, aes(x, y), color = "#162D3A", linewidth = 1.1) +
    overlays +
    scale_fill_viridis_c(option = "D", trans = "sqrt", limits = c(1, hex_count_limit),
                         oob = scales::squish, breaks = seq_len(hex_count_limit),
                         name = "Reaches per hexagon",
                         guide = guide_colorbar(direction = "vertical", title.position = "top",
                                                barheight = grid::unit(38, "mm"),
                                                barwidth = grid::unit(5, "mm"))) +
    scale_x_continuous(labels = function(v) label_number()(10^v),
                       breaks = log10(c(10, 30, 100, 300, 1000, 3000, 10000))) +
    scale_y_continuous(labels = function(v) label_number(scale_cut = cut_short_scale())(10^v),
                       breaks = pretty(y, 4)) +
    coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE) +
    annotations +
    labs(x = "Cumulative upstream watershed area (km²)",
         y = if (i == 1 && anchor) "Cumulative GPP in equivalent watershed area (km²)" else if (i == 1) expression("Cumulative upstream GPP (g O"[2]*" d"^{-1}*")") else NULL) +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(color = "#E3E9EA", linewidth = .3),
          panel.border = element_rect(color = "#9EAAAF", fill = NA, linewidth = .4),
          legend.position = "right", legend.title = element_text(size = 9),
          plot.margin = margin(5, 10, 5, 10),
          axis.title.x = element_text(size = 10), axis.title.y = element_text(size = 10))
}

fits <- bind_rows(fit_rows)
write_csv(fits, paste0(prefix, "_fits.csv"))

fig <- wrap_plots(c(map_panels, scale_panels), ncol = 3,
                  heights = c(1, 1.15), guides = "collect") +
  plot_annotation(caption = if (classes) "Dashed orange lines show proportional scaling (slope = 1). Dotted lines mark the breakpoints of the continuous log–log fits." else if (compare) "Dashed orange lines show 1:1 scaling relative to mean headwater GPP per watershed area. Dotted lines mark the breakpoints of the continuous log–log fits." else if (anchor) "Cumulative GPP is divided by mean headwater GPP per watershed area within each HUC8. Dashed lines show 1:1 scaling. Solid lines show log–log fits." else "Solid lines show log–log regressions across all reaches. Dashed lines show proportional scaling (slope = 1).")

ggsave(paste0(prefix, ".png"), fig,
       width = 15, height = 9.5, dpi = 300, bg = "white")
ggsave(paste0(prefix, ".pdf"), fig,
       width = 15, height = 9.5, bg = "white", device = cairo_pdf)
print(fits)
