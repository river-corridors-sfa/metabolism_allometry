# CONUS July rate violins above ecoregion stream-order rate heatmaps.
# Run from repository root: Rscript scripts/261119_fig2_violin_heatmap_stream_order.R
library(tidyverse)
library(sf)
library(patchwork)

flowlines <- st_read(
  "data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp",
  quiet = TRUE
) |>
  st_drop_geometry() |>
  transmute(comid = as.character(comid),
            huc = str_pad(as.character(huc), 8, pad = "0"),
            drainage_km2 = as.numeric(uparea),
            stream_order = factor(as.integer(order), levels = 1:8))
ecoregions <- read_csv("data/processed/04b_huc08_l1_ecoregion_lookup.csv",
                       col_types = cols(huc = col_character()),
                       show_col_types = FALSE) |>
  select(huc, ecoregion = l1_ecoregion)
stream_area <- read_csv("data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv",
                        col_select = c(COMID, lengthkm, merit_width),
                        col_types = cols(COMID = col_character(), .default = col_double()),
                        show_col_types = FALSE) |>
  transmute(comid = COMID, stream_area_m2 = lengthkm * 1000 * merit_width)
predictions <- readRDS("data/processed/03_filtered_no_uparea_monthly_metabolism.rds") |>
  as_tibble() |> filter(month == 7L) |>
  transmute(comid = as.character(comid), ER = er_g_o2_m2_d,
            GPP = gpp_g_o2_m2_d)
stopifnot(!anyDuplicated(flowlines$comid), !anyDuplicated(ecoregions$huc),
          !anyDuplicated(stream_area$comid), !anyDuplicated(predictions$comid))

# Reproduce the source heatmap's matched, nonnegative reach set and drainage
# range. The same reaches supply the two CONUS violins and the lower tiles.
reaches <- flowlines |>
  left_join(ecoregions, by = "huc", relationship = "many-to-one") |>
  left_join(stream_area, by = "comid", relationship = "one-to-one") |>
  left_join(predictions, by = "comid", relationship = "one-to-one") |>
  filter(!is.na(ecoregion), !is.na(stream_order),
         is.finite(drainage_km2),
         drainage_km2 >= 10, drainage_km2 <= 10^6.5,
         is.finite(stream_area_m2), stream_area_m2 > 0,
         is.finite(ER), ER >= 0, is.finite(GPP), GPP >= 0)
stopifnot(!anyDuplicated(reaches$comid))
rates <- reaches |>
  pivot_longer(c(ER, GPP), names_to = "process", values_to = "rate") |>
  mutate(process = factor(process, levels = c("ER", "GPP")),
         ecoregion = factor(ecoregion, levels = rev(sort(unique(ecoregion)))))
summary <- rates |>
  group_by(ecoregion, process, stream_order) |>
  summarise(n_reaches = n(), median_rate = median(rate),
            q1_rate = quantile(rate, .25), q3_rate = quantile(rate, .75),
            .groups = "drop")
tile_max <- max(summary$median_rate)
tiles <- summary |>
  mutate(raw_label = scales::number(median_rate, accuracy = .1, trim = TRUE),
         label_color = if_else(median_rate / tile_max < .12 |
                                 median_rate / tile_max > .85,
                               "white", "#202020"))
conus_summary <- rates |> group_by(process, stream_order) |>
  summarise(n_reaches = n(), median_rate = median(rate),
            q1_rate = quantile(rate, .25), q3_rate = quantile(rate, .75),
            .groups = "drop")
dir.create("figures", showWarnings = FALSE)
write_csv(tiles |> mutate(across(c(ecoregion, process, stream_order), as.character)),
          "figures/figure_2_violin_heatmap_stream_order_tiles.csv")
write_csv(conus_summary,
          "figures/figure_2_violin_heatmap_stream_order_conus_summary.csv")

rate_max <- quantile(rates$rate, .99)
make_violin <- function(proc) {
  d <- rates |> filter(process == proc)
  ggplot(d, aes(stream_order, rate)) +
    geom_violin(data = d |> add_count(stream_order) |> filter(n >= 2),
                fill = if (proc == "ER") "#D55E00" else "#0072B2",
                color = "grey30", linewidth = .2, alpha = .75,
                scale = "width", trim = TRUE) +
    stat_summary(fun = median, geom = "point", shape = 21,
                 fill = "white", color = "black", size = 2.2, stroke = .6) +
    coord_cartesian(ylim = c(0, rate_max)) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(labels = scales::label_number()) +
    labs(title = proc, x = "Stream order",
         y = if (proc == "ER") "Rate (g O2 m^-2 d^-1)" else NULL) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = .5),
          panel.grid.minor = element_blank())
}
make_heatmap <- function(proc) {
  d <- tiles |> filter(process == proc)
  ggplot(d, aes(stream_order, ecoregion, fill = median_rate)) +
    geom_tile(color = "white", linewidth = .35) +
    geom_text(aes(label = raw_label, color = label_color), size = 2.5) +
    scale_color_identity() +
    scale_x_discrete(drop = FALSE) +
    scale_fill_gradientn(
      colours = c("#003BFF", "lightblue", "#FFE600", "orange", "#FF0033"),
      limits = c(0, tile_max),
      name = "Median rate\n(g O2 m^-2 d^-1)"
    ) +
    labs(x = "Stream order", y = if (proc == "ER") "Level 1 ecoregion" else NULL) +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank(),
          axis.text.y = element_text(size = 8),
          legend.title = element_text(size = 9))
}

figure <- wrap_plots(make_violin("ER"), make_violin("GPP"),
                     make_heatmap("ER"), make_heatmap("GPP"),
                     ncol = 2, heights = c(1, 2), guides = "collect") +
  plot_annotation(
    title = "July modeled metabolic rates across stream order",
    subtitle = "CONUS distributions above Level 1 ecoregion medians; matched ER and GPP reach set",
    caption = "White dots: CONUS medians. Heatmap numbers and colors: median raw rates (g O2 m^-2 d^-1), on one shared 0-to-maximum scale. Display cap on violins is the pooled 99th percentile; all eligible rates enter densities and medians."
  )
ggsave("figures/figure_2_violin_heatmap_stream_order.png", figure,
       width = 15, height = 12, dpi = 300, bg = "white")
ggsave("figures/figure_2_violin_heatmap_stream_order.pdf", figure,
       width = 15, height = 12, bg = "white")
cat("Matched reaches:", nrow(reaches), "\n")
cat("Maximum tile median:", tile_max, "g O2 m^-2 d^-1\n")
