# July six-component reach-rate maps, using the projection and extent of
# scripts/261130_remake_appling_figure2.R.
# Run from the repository root.
suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(rnaturalearth)
  library(scales)
})

out <- "figures/figure_conus_six_component_gpp_er_reaches"
laea <- "+proj=laea +lat_0=45 +lon_0=-100 +x_0=0 +y_0=0 +a=6370997 +b=6370997 +units=m +no_defs"
states <- rnaturalearth::ne_states(
  country = "United States of America", returnclass = "sf") |>
  filter(!postal %in% c("AK", "HI")) |>
  st_transform(laea)
flowlines <- st_read(
  "data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp",
  quiet = TRUE) |>
  transmute(comid = as.character(comid))
rates <- readRDS("data/processed/03_filtered_no_uparea_monthly_metabolism.rds") |>
  as_tibble() |>
  filter(month == 7L) |>
  transmute(comid = as.character(comid),
            GPP = gpp_g_o2_m2_d, ER = er_g_o2_m2_d)
stopifnot(!anyDuplicated(flowlines$comid), !anyDuplicated(rates$comid))
mapped <- flowlines |>
  inner_join(rates, by = "comid", relationship = "one-to-one") |>
  st_transform(laea)
stopifnot(nrow(mapped) > 0)
valid_rates <- c(mapped$GPP[mapped$GPP >= 0 & is.finite(mapped$GPP)],
                 mapped$ER[mapped$ER >= 0 & is.finite(mapped$ER)])
# A common upper limit preserves comparison; squishing the highest 1% makes
# the typical reach-to-reach variation visible at this page size.
limits <- c(0, unname(quantile(valid_rates, 0.99)))
message("Mapped ", nrow(mapped), " July model reaches; common 99th-percentile ",
        "color limit ", round(limits[2], 2))

map_one <- function(metric, legend = FALSE) {
  active <- mapped[is.finite(mapped[[metric]]) & mapped[[metric]] >= 0, ]
  message(metric, ": ", nrow(active), " nonnegative reaches")
  active$rate <- active[[metric]]
  ggplot() +
    geom_sf(data = states, fill = "#F6F6F6", color = "#D8D8D8",
            linewidth = 0.12) +
    geom_sf(data = active, aes(color = rate), linewidth = 0.11,
            alpha = 1, show.legend = legend) +
    scale_color_viridis_c(
      option = "D", limits = limits, oob = squish,
      trans = pseudo_log_trans(sigma = 2),
      breaks = c(0, 1, 2, 5, 10, 20, 40),
      name = expression(g~O[2]~m^{-2}~d^{-1}),
      guide = guide_colorbar(direction = "horizontal",
                             barwidth = grid::unit(4.3, "in"),
                             barheight = grid::unit(0.13, "in"),
                             ticks.colour = "#333333")) +
    coord_sf(crs = st_crs(laea), xlim = c(-2100000, 2600000),
             ylim = c(-2180000, 800000), expand = FALSE, datum = NA) +
    theme_void() +
    theme(legend.position = if (legend) "bottom" else "none",
          legend.title = element_text(size = 9),
          legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(0, 0, 0, 0),
          plot.margin = margin(0, 0, 0, 0))
}

figure <- map_one("GPP") / map_one("ER", legend = TRUE) +
  plot_layout(heights = c(1, 1.13))
ggsave(paste0(out, ".png"), figure, width = 6, height = 8,
       dpi = 400, bg = "white", limitsize = FALSE)
ggsave(paste0(out, ".pdf"), figure, width = 6, height = 8,
       bg = "white", limitsize = FALSE)
