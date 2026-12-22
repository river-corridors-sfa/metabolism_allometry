# Three stacked HUC8 map rows: breakpoint, slope below, slope above.
# Run from repository root: Rscript scripts/261202_no_uparea_huc8_three_row_maps.R
suppressPackageStartupMessages({
  library(data.table)
  library(sf)
  library(ggplot2)
  library(patchwork)
  library(rnaturalearth)
})

fit_path <- "figures/figure_3_no_uparea_huc8_breakpoint_fits.csv"
boundary_path <- "data/processed/04c_huc08_boundaries.gpkg"
stopifnot(file.exists(fit_path), file.exists(boundary_path))
fits <- fread(fit_path, colClasses = list(character = "huc8"))
stopifnot(all(c("breakpoint_km2", "slope_below", "slope_above",
                "status", "metabolism") %in% names(fits)),
          !anyDuplicated(fits[, .(huc8, metabolism)]))
fits[status != "ok", c("breakpoint_km2", "slope_below",
                        "slope_above") := .(NA_real_, NA_real_, NA_real_)]

boundaries <- st_read(boundary_path, quiet = TRUE) |>
  dplyr::mutate(huc8 = as.character(huc8)) |>
  dplyr::select(huc8) |>
  st_transform(5070)
stopifnot(!anyDuplicated(boundaries$huc8),
          all(fits$huc8 %in% boundaries$huc8))
values <- data.table::CJ(huc8 = boundaries$huc8,
                         metabolism = c("ER", "GPP"))
values <- merge(values, fits[, .(huc8, metabolism, breakpoint_km2,
                                 slope_below, slope_above)],
                by = c("huc8", "metabolism"), all.x = TRUE, sort = FALSE)
mapped <- merge(boundaries, as.data.frame(values), by = "huc8",
                all.x = TRUE, sort = FALSE)
mapped$metabolism <- factor(mapped$metabolism, levels = c("ER", "GPP"))

conus <- rnaturalearth::ne_states(
  country = "United States of America", returnclass = "sf") |>
  dplyr::filter(!postal %in% c("AK", "HI", "PR")) |>
  st_transform(5070) |>
  dplyr::summarise(geometry = st_union(geometry))
extent <- st_bbox(conus)

make_row <- function(variable, legend_title, limits = NULL,
                     log_scale = FALSE, show_strips = FALSE) {
  d <- mapped
  d$map_value <- d[[variable]]
  p <- ggplot() +
    geom_sf(data = conus, fill = "#F0F2F1", color = NA) +
    geom_sf(data = d, aes(fill = map_value),
            color = "#E3E8E6", linewidth = .035) +
    geom_sf(data = conus, fill = NA, color = "#5E6A70", linewidth = .28) +
    facet_wrap(~metabolism, nrow = 1) +
    coord_sf(crs = st_crs(5070), xlim = extent[c("xmin", "xmax")],
             ylim = extent[c("ymin", "ymax")], expand = FALSE, datum = NA) +
    theme_void(base_size = 11) +
    theme(strip.text = if (show_strips)
            element_text(face = "bold", size = 15) else element_blank(),
          plot.margin = margin(2, 4, 2, 4),
          legend.position = "right",
          legend.title = element_text(size = 10),
          legend.text = element_text(size = 9)) +
    guides(fill = guide_colorbar(barheight = grid::unit(53, "mm"),
                                 barwidth = grid::unit(5, "mm")))
  scale <- if (log_scale) {
    scale_fill_viridis_c(option = "C", direction = -1, trans = "log10",
                         limits = limits, na.value = "#D5D9D7",
                         labels = scales::label_number(big.mark = ","),
                         name = legend_title)
  } else {
    scale_fill_viridis_c(option = "D", limits = limits,
                         oob = scales::squish, na.value = "#D5D9D7",
                         name = legend_title)
  }
  p + scale
}

ok <- fits[status == "ok"]
below_limits <- as.numeric(quantile(ok$slope_below, c(.05, .95)))
above_limits <- as.numeric(quantile(ok$slope_above, c(.05, .95)))
break_limits <- range(ok$breakpoint_km2)

figure <- make_row("breakpoint_km2", "Breakpoint\n(km²)",
                   limits = break_limits, log_scale = TRUE,
                   show_strips = TRUE) /
  make_row("slope_below", "Slope below\nbreakpoint\n(5-95% range)",
           limits = below_limits) /
  make_row("slope_above", "Slope above\nbreakpoint\n(5-95% range)",
           limits = above_limits) +
  plot_layout(heights = c(1, 1, 1))

ggsave("figures/figure_3_no_uparea_huc8_three_row_maps.png", figure,
       width = 14.5, height = 13.6, dpi = 350, bg = "white")
ggsave("figures/figure_3_no_uparea_huc8_three_row_maps.pdf", figure,
       width = 14.5, height = 13.6, bg = "white")
