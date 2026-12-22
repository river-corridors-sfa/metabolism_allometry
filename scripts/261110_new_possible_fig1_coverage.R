# Figure 1: Spatial patterns in modeled river metabolism
# CONUS maps above stream-order rate distributions and prediction coverage

# 0. Setup ------------------------------------------------------------------

rm(list = ls())
source("scripts/00_setup.R")

pacman::p_load(cowplot, ggspatial)
dir.create("figures", showWarnings = FALSE)

month_selected <- 7
map_crs <- 5070


# 1. Read metabolism and spatial data ---------------------------------------

flowlines <- read_sf(
  "data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"
) %>%
  clean_names() %>%
  mutate(
    comid = as.character(comid),
    huc = str_pad(as.character(huc), 8, pad = "0"),
    stream_order = factor(order, levels = sort(unique(order)))
  )

metabolism <- readRDS(
  "data/processed/03_filtered_no_uparea_monthly_metabolism.rds"
) %>%
  filter(month == month_selected) %>%
  transmute(
    comid = as.character(comid),
    ER_raw = er_g_o2_m2_d,
    GPP_raw = gpp_g_o2_m2_d
  ) %>%
  mutate(
    ER = if_else(is.finite(ER_raw) & ER_raw > 0, ER_raw, NA_real_),
    GPP = if_else(is.finite(GPP_raw) & GPP_raw > 0, GPP_raw, NA_real_)
  )

stopifnot(!anyDuplicated(flowlines$comid), !anyDuplicated(metabolism$comid))

network <- flowlines %>%
  left_join(metabolism, by = "comid", relationship = "many-to-one") %>%
  st_transform(map_crs)

rates <- network %>%
  st_drop_geometry() %>%
  select(stream_order, ER, GPP) %>%
  pivot_longer(c(ER, GPP), names_to = "process", values_to = "rate") %>%
  filter(is.finite(rate), !is.na(stream_order))

# Coverage denominator: every retained flowline of each stream order,
# including flowlines with no matching metabolism prediction.
coverage <- network %>%
  st_drop_geometry() %>%
  select(stream_order, ER_raw, GPP_raw) %>%
  filter(!is.na(stream_order)) %>%
  pivot_longer(c(ER_raw, GPP_raw), names_to = "process", values_to = "rate") %>%
  mutate(
    process = recode(process, ER_raw = "ER", GPP_raw = "GPP"),
    status = case_when(
      !is.finite(rate) ~ "Missing",
      rate <= 0 ~ "Negative / zero",
      TRUE ~ "Usable"
    ),
    status = factor(status, levels = c("Usable", "Negative / zero", "Missing"))
  ) %>%
  dplyr::count(process, stream_order, status, name = "n", .drop = FALSE) %>%
  group_by(process, stream_order) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup()


# 2. CONUS outline -----------------------------------------------------------

conus <- rnaturalearth::ne_states(
  country = "United States of America",
  returnclass = "sf"
) %>%
  clean_names() %>%
  filter(!postal %in% c("AK", "HI", "PR")) %>%
  summarise(geometry = st_union(geometry)) %>%
  st_transform(map_crs)

extent <- st_bbox(conus)

# One shared rate scale for both processes, capped for display only.
map_max <- quantile(c(network$ER, network$GPP), 0.99, na.rm = TRUE)
rate_max <- quantile(rates$rate, 0.99, na.rm = TRUE)


# 3. Maps --------------------------------------------------------------------

map_plot <- function(process) {
  ggplot() +
    geom_sf(data = conus, fill = "white", color = "grey45", linewidth = 0.3) +
    geom_sf(
      data = network,
      aes(color = .data[[process]]),
      linewidth = 0.16, na.rm = TRUE
    ) +
    geom_sf(data = conus, fill = NA, color = "grey30", linewidth = 0.35) +
    scale_color_viridis_c(
      option = "D", limits = c(0, map_max), oob = scales::squish,
      name = expression(g~O[2]~m^{-2}~d^{-1})
    ) +
    coord_sf(
      crs = st_crs(map_crs),
      xlim = extent[c("xmin", "xmax")],
      ylim = extent[c("ymin", "ymax")],
      expand = FALSE, datum = NA
    ) +
    labs(title = process) +
    theme_void(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))
}

p_er <- map_plot("ER")
p_gpp <- map_plot("GPP") +
  ggspatial::annotation_scale(location = "bl", width_hint = 0.2,
                              pad_x = grid::unit(0.4, "cm"),
                              pad_y = grid::unit(0.2, "cm"))

map_legend <- cowplot::get_legend(
  p_er + theme(legend.position = "bottom",
               legend.key.width = grid::unit(1.7, "cm"))
)


# 4. Violin plots ------------------------------------------------------------

process_colors <- c(ER = "#D55E00", GPP = "#0072B2")

violin_plot <- function(process) {
  ggplot(
    rates %>% filter(.data$process == .env$process),
    aes(x = stream_order, y = rate)
  ) +
    geom_violin(fill = process_colors[[process]], color = "grey30",
                linewidth = 0.18, alpha = 0.7, trim = TRUE,
                scale = "width", na.rm = TRUE) +
    coord_cartesian(ylim = c(0, rate_max)) +
    scale_y_continuous(labels = scales::label_number()) +
    labs(title = "Metabolic rate by stream order", x = "Stream order",
         y = expression(g~O[2]~m^{-2}~d^{-1})) +
    theme_bw(base_size = 10) +
    theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(size = 7),
      axis.text.y = element_text(size = 8),
      axis.title.y = element_text(size = 9),
      plot.margin = margin(5, 5, 5, 5)
    )
}

coverage_plot <- function(process) {
  ggplot(
    coverage %>% filter(.data$process == .env$process),
    aes(x = stream_order, y = pct, fill = status)
  ) +
    geom_col(width = 0.8, color = "white", linewidth = 0.15) +
    scale_fill_manual(
      values = c("Usable" = "#009E73", "Negative / zero" = "#D55E00",
                 "Missing" = "#999999"),
      drop = FALSE, name = NULL
    ) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                       labels = scales::label_percent(scale = 1),
                       expand = expansion(mult = c(0, 0))) +
    labs(title = "Prediction coverage by stream order", x = "Stream order",
         y = "Share of reaches") +
    theme_bw(base_size = 10) +
    theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
      legend.position = "bottom",
      legend.text = element_text(size = 8),
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(size = 7),
      axis.text.y = element_text(size = 8),
      plot.margin = margin(5, 5, 5, 5)
    )
}

p_er_order <- violin_plot("ER")
#p_er_coverage <- coverage_plot("ER")
p_gpp_order <- violin_plot("GPP")
#p_gpp_coverage <- coverage_plot("GPP")

# 5. Assemble Figure 1 -------------------------------------------------------

maps <- cowplot::plot_grid(
  p_er + theme(legend.position = "none"),
  p_gpp + theme(legend.position = "none"),
  nrow = 1, align = "h"
)

lower_panels <- cowplot::plot_grid(
  p_er_order, NULL, p_gpp_order, NULL,
  nrow = 1, rel_widths = c(1, 0.1, 1, 0.1)
)

figure_1 <- cowplot::plot_grid(
  maps, map_legend, lower_panels,
  ncol = 1, rel_heights = c(1.2, 0.13, 0.7)
)

figure_1

ggsave(
  "figures/figure_1_metabolism_spatial_distribution.png",
  figure_1, width = 14, height = 8.5, dpi = 300, bg = "white"
)
