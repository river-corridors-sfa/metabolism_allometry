# Three visual alternatives for the matched July reach data in
# scripts/261119_fig2_violin_heatmap_stream_order.R.
# Run from repository root: Rscript scripts/261124_fig1_three_alternatives.R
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
            stream_order = as.integer(order))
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
  as_tibble() |>
  filter(month == 7L) |>
  transmute(comid = as.character(comid), ER = er_g_o2_m2_d,
            GPP = gpp_g_o2_m2_d)
stopifnot(!anyDuplicated(flowlines$comid), !anyDuplicated(ecoregions$huc),
          !anyDuplicated(stream_area$comid), !anyDuplicated(predictions$comid))

reaches <- flowlines |>
  left_join(ecoregions, by = "huc", relationship = "many-to-one") |>
  left_join(stream_area, by = "comid", relationship = "one-to-one") |>
  left_join(predictions, by = "comid", relationship = "one-to-one") |>
  filter(!is.na(ecoregion), !is.na(stream_order),
         is.finite(drainage_km2), drainage_km2 >= 10,
         drainage_km2 <= 10^6.5,
         is.finite(stream_area_m2), stream_area_m2 > 0,
         is.finite(ER), ER >= 0, is.finite(GPP), GPP >= 0)
stopifnot(!anyDuplicated(reaches$comid))

rates <- reaches |>
  pivot_longer(c(ER, GPP), names_to = "process", values_to = "rate") |>
  mutate(process = factor(process, levels = c("ER", "GPP")))
regional <- rates |>
  group_by(ecoregion, process, stream_order) |>
  summarise(n = n(), median_rate = median(rate),
            q1_rate = quantile(rate, .25), q3_rate = quantile(rate, .75),
            .groups = "drop")
national <- rates |>
  group_by(process, stream_order) |>
  summarise(n = n(), median_rate = median(rate),
            q1_rate = quantile(rate, .25), q3_rate = quantile(rate, .75),
            .groups = "drop")

# A zero median has no finite log ratio. Keep the corresponding tile blank.
departures <- regional |>
  left_join(national |> select(process, stream_order, conus_median = median_rate),
            by = c("process", "stream_order")) |>
  mutate(log2_departure = if_else(median_rate > 0 & conus_median > 0,
                                  log2(median_rate / conus_median), NA_real_))
departure_limit <- max(abs(departures$log2_departure), na.rm = TRUE)
if (!is.finite(departure_limit) || departure_limit == 0) departure_limit <- 1

eco_names <- sort(unique(regional$ecoregion))
eco_colors <- setNames(grDevices::hcl.colors(length(eco_names), "Dark 3"), eco_names)
regional <- regional |>
  arrange(ecoregion, process, stream_order) |>
  group_by(ecoregion, process) |>
  mutate(segment = cumsum(c(TRUE, diff(stream_order) != 1L))) |>
  ungroup()
rate_limit <- max(c(national$q3_rate, regional$median_rate), na.rm = TRUE) * 1.07
counts <- national |> filter(process == "ER") |>
  arrange(stream_order) |>
  transmute(label = paste0(stream_order, ": ", scales::comma(n))) |>
  pull(label)
count_caption <- paste("Matched reaches by order", paste(counts, collapse = "  ·  "), sep = " — ")
sparse <- regional |> filter(n < 10)
cat("Matched reaches:", nrow(reaches), "\n")
cat("Ecoregion/order/process combinations with fewer than 10 reaches:", nrow(sparse), "\n")
if (nrow(sparse)) print(sparse |> select(ecoregion, process, stream_order, n), n = nrow(sparse))
cat("Nonpositive regional or CONUS medians omitted from departure heatmaps:",
    sum(is.na(departures$log2_departure)), "\n")

base_theme <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        strip.text = element_text(face = "bold", size = 12),
        plot.title = element_text(face = "bold", size = 16),
        plot.subtitle = element_text(size = 10, color = "grey35"),
        plot.caption = element_text(size = 8.5, color = "grey35"),
        legend.title = element_text(size = 10))
rate_scale <- scale_y_continuous(limits = c(0, rate_limit),
                                 labels = scales::label_number())
order_scale <- scale_x_continuous(breaks = 1:8, limits = c(.7, 8.3))
rate_labels <- labs(x = "Stream order", y = expression(g~O[2]~m^{-2}~d^{-1}))

# A: national quartiles and regional departures on a common diverging scale.
top_a <- ggplot(national, aes(stream_order, median_rate)) +
  geom_ribbon(aes(ymin = q1_rate, ymax = q3_rate), fill = "#687789", alpha = .18) +
  geom_line(linewidth = 1.1, color = "#20252B") +
  geom_point(size = 2, color = "#20252B") +
  facet_wrap(~process, nrow = 1) + order_scale + rate_scale + rate_labels +
  base_theme + theme(axis.title.x = element_blank())
bottom_a <- ggplot(departures, aes(stream_order, ecoregion, fill = log2_departure)) +
  geom_tile(width = .93, height = .93) +
  facet_wrap(~process, nrow = 1) +
  scale_x_continuous(breaks = 1:8, limits = c(.5, 8.5)) +
  scale_y_discrete(limits = rev(eco_names)) +
  scale_fill_gradient2(low = "#356C9B", mid = "#F7F7F4", high = "#BB5B40",
                       midpoint = 0, limits = c(-departure_limit, departure_limit),
                       na.value = "white", name = expression(log[2]~"regional / CONUS")) +
  labs(x = "Stream order", y = "Level I ecoregion") +
  base_theme + theme(panel.grid = element_blank())
fig_a <- top_a / bottom_a + plot_layout(heights = c(1, 1.35)) +
  plot_annotation(title = "A  National trends and regional departures",
                  subtitle = "July modeled rates · lines show CONUS medians; bands show interquartile ranges",
                  caption = paste(count_caption,
                                  "White tiles are missing combinations or undefined ratios (nonpositive median).",
                                  sep = "\n"))

# B: break lines at every missing stream order while retaining all available points.
fig_b <- ggplot() +
  geom_line(data = regional, aes(stream_order, median_rate,
                                color = ecoregion, group = interaction(ecoregion, segment)),
            linewidth = .55, alpha = .82) +
  geom_point(data = regional, aes(stream_order, median_rate, color = ecoregion),
             size = 1.7, alpha = .9) +
  geom_line(data = national, aes(stream_order, median_rate),
            linewidth = 1.25, color = "black") +
  geom_point(data = national, aes(stream_order, median_rate),
             size = 2.1, color = "black") +
  facet_wrap(~process, nrow = 1) + order_scale + rate_scale + rate_labels +
  scale_color_manual(values = eco_colors, name = "Level I ecoregion") +
  base_theme + theme(legend.position = "bottom", legend.key.width = unit(1.2, "lines")) +
  guides(color = guide_legend(nrow = 3, byrow = TRUE)) +
  labs(title = "B  Ecoregion trajectories",
       subtitle = "July medians · black = CONUS; colored paths connect only adjacent observed orders",
       caption = count_caption)

# C: deterministic, minimal offsets make coincident regional points visible.
offsets <- setNames(seq(-.12, .12, length.out = length(eco_names)), eco_names)
points_c <- regional |>
  mutate(x_jitter = stream_order + unname(offsets[ecoregion]))
fig_c <- ggplot() +
  geom_point(data = points_c, aes(x_jitter, median_rate, color = ecoregion),
             size = 2.2, alpha = .88) +
  geom_line(data = national, aes(stream_order, median_rate),
            linewidth = 1.25, color = "black") +
  geom_point(data = national, aes(stream_order, median_rate),
             size = 2.1, color = "black") +
  facet_wrap(~process, nrow = 1) + order_scale + rate_scale + rate_labels +
  scale_color_manual(values = eco_colors, name = "Level I ecoregion") +
  base_theme + theme(legend.position = "bottom", legend.key.width = unit(1.2, "lines")) +
  guides(color = guide_legend(nrow = 3, byrow = TRUE)) +
  labs(title = "C  National trends and regional spread",
       subtitle = "July medians · black = CONUS; regional points have small fixed horizontal offsets",
       caption = count_caption)

dir.create("figures", showWarnings = FALSE)
for (version in c("a", "b", "c")) {
  ggsave(paste0("figures/figure_1_alternative_", version, ".png"),
         get(paste0("fig_", version)), width = 15, height = 10,
         dpi = 300, bg = "white")
}
