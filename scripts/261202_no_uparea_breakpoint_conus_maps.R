# CONUS HUC8 display of the monthly Level I breakpoint estimates in the
# six-panel no-uparea figure. Run from repository root.
suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(rnaturalearth)
})

fit_path <- "figures/figure_3_no_uparea_monthly_l1_segmented_fits.csv"
summary_path <- "data/processed/04c_huc08_summary.csv"
boundary_path <- "data/processed/04c_huc08_boundaries.gpkg"
stopifnot(all(file.exists(c(fit_path, summary_path, boundary_path))))

fits <- read_csv(fit_path, show_col_types = FALSE) |>
  filter(status == "ok", is.finite(breakpoint_km2), breakpoint_km2 > 0) |>
  group_by(metabolism, ecoregion) |>
  summarise(breakpoint_km2 = median(breakpoint_km2),
            n_months = n_distinct(month), .groups = "drop")
stopifnot(all(fits$n_months == 12L),
          nrow(fits) == 2L * n_distinct(fits$ecoregion))

hucs <- read_csv(summary_path, col_types = cols(huc8 = col_character(),
                                                 .default = col_guess())) |>
  select(huc8, l1_ecoregion)
stopifnot(!anyDuplicated(hucs$huc8))
breakpoints <- tidyr::crossing(huc8 = hucs$huc8,
                                metabolism = c("ER", "GPP")) |>
  left_join(hucs, by = "huc8") |>
  left_join(fits, by = c("metabolism", "l1_ecoregion" = "ecoregion"))
stopifnot(nrow(breakpoints) == 2L * nrow(hucs),
          !anyNA(breakpoints$breakpoint_km2))
write_csv(breakpoints,
          "figures/figure_3_no_uparea_breakpoint_conus_huc8_values.csv")

boundaries <- st_read(boundary_path, quiet = TRUE) |>
  mutate(huc8 = as.character(huc8)) |>
  select(huc8) |>
  st_transform(5070)
stopifnot(!anyDuplicated(boundaries$huc8),
          setequal(boundaries$huc8, hucs$huc8))
mapped <- boundaries |>
  left_join(breakpoints, by = "huc8", relationship = "one-to-many") |>
  mutate(metabolism = factor(metabolism, levels = c("ER", "GPP")))

conus <- rnaturalearth::ne_states(
  country = "United States of America", returnclass = "sf") |>
  filter(!postal %in% c("AK", "HI", "PR")) |>
  st_transform(5070) |>
  summarise(geometry = st_union(geometry))
extent <- st_bbox(conus)

figure <- ggplot() +
  geom_sf(data = conus, fill = "#F3F5F4", color = NA) +
  geom_sf(data = mapped, aes(fill = breakpoint_km2),
          color = "#E7ECE9", linewidth = .045) +
  geom_sf(data = conus, fill = NA, color = "#5E6A70", linewidth = .3) +
  facet_wrap(~metabolism, nrow = 1) +
  scale_fill_viridis_c(option = "C", direction = -1,
                       limits = range(fits$breakpoint_km2),
                       breaks = c(40, 60, 80, 100, 120),
                       name = expression("Median breakpoint (km"^2*")"),
                       na.value = "#F3F5F4") +
  coord_sf(crs = st_crs(5070), xlim = extent[c("xmin", "xmax")],
           ylim = extent[c("ymin", "ymax")], expand = FALSE, datum = NA) +
  labs(title = "Breakpoint area by Level I ecoregion across CONUS HUC8s",
       caption = paste(
         "Each HUC8 is assigned the median of 12 monthly ecoregion fits from the no-uparea analysis.",
         "HUC8s in the same Level I ecoregion therefore share a value.")) +
  theme_void(base_size = 11) +
  theme(strip.text = element_text(face = "bold", size = 15),
        plot.title = element_text(face = "bold", size = 15),
        plot.caption = element_text(size = 9, hjust = 0),
        plot.margin = margin(10, 10, 10, 10),
        legend.position = "bottom") +
  guides(fill = guide_colorbar(barwidth = grid::unit(85, "mm"),
                               barheight = grid::unit(5, "mm")))

ggsave("figures/figure_3_no_uparea_breakpoint_conus_maps.png", figure,
       width = 15, height = 6.7, dpi = 350, bg = "white")
ggsave("figures/figure_3_no_uparea_breakpoint_conus_maps.pdf", figure,
       width = 15, height = 6.7, bg = "white")
message("Mapped ", nrow(hucs), " HUC8s per process using ", nrow(fits),
        " ecoregion-process medians.")
