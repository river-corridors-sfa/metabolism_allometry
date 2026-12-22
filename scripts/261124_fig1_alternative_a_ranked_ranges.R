# Revised Alternative A; same matched July reaches and summaries as
# scripts/261124_fig1_three_alternatives.R.
# Run from repository root: Rscript scripts/261124_fig1_alternative_a_ranked_ranges.R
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

# Equal weight for every observed order, regardless of its reach count.
regional_ranges <- regional |>
  group_by(ecoregion, process) |>
  summarise(central = median(median_rate),
            low = min(median_rate), high = max(median_rate),
            orders = n(), .groups = "drop")
er_rank <- regional_ranges |>
  filter(process == "ER") |>
  arrange(desc(central), ecoregion) |>
  pull(ecoregion)
regional_ranges <- regional_ranges |>
  mutate(ecoregion = factor(ecoregion, levels = rev(er_rank)))

counts <- national |>
  filter(process == "ER") |>
  arrange(stream_order) |>
  transmute(label = paste0(stream_order, ": ", scales::comma(n))) |>
  pull(label)
count_caption <- paste("Matched reaches by order", paste(counts, collapse = "  ·  "), sep = " — ")
sparse <- regional |> filter(n < 10)
cat("Matched reaches:", nrow(reaches), "\n")
cat("Ecoregion/order/process combinations with fewer than 10 reaches:", nrow(sparse), "\n")
if (nrow(sparse)) print(sparse |> select(ecoregion, process, stream_order, n), n = nrow(sparse))
cat("Available stream-order counts per ecoregion/process:\n")
print(regional_ranges |> count(process, orders), n = Inf)

base_theme <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        strip.text = element_text(face = "bold", size = 12),
        plot.title = element_text(face = "bold", size = 16),
        plot.subtitle = element_text(size = 10, color = "grey35"),
        plot.caption = element_text(size = 8.5, color = "grey35"),
        legend.title = element_text(size = 10))
rate_limit <- max(c(national$q3_rate, regional$median_rate), na.rm = TRUE) * 1.07
rate_scale <- scale_y_continuous(limits = c(0, rate_limit),
                                 labels = scales::label_number())
order_scale <- scale_x_continuous(breaks = 1:8, limits = c(.7, 8.3))
rate_labels <- labs(x = "Stream order", y = expression(g~O[2]~m^{-2}~d^{-1}))

# Upper panels are identical to the original Alternative A.
top_a <- ggplot(national, aes(stream_order, median_rate)) +
  geom_ribbon(aes(ymin = q1_rate, ymax = q3_rate), fill = "#687789", alpha = .18) +
  geom_line(linewidth = 1.1, color = "#20252B") +
  geom_point(size = 2, color = "#20252B") +
  facet_wrap(~process, nrow = 1) + order_scale + rate_scale + rate_labels +
  base_theme + theme(axis.title.x = element_blank())

process_colors <- c(ER = "#D55E00", GPP = "#0072B2")
bottom_a <- ggplot(regional_ranges, aes(central, ecoregion, color = process)) +
  geom_segment(aes(x = low, xend = high, yend = ecoregion),
               linewidth = .75, lineend = "round") +
  geom_point(size = 2.3) +
  facet_wrap(~process, nrow = 1) +
  scale_x_continuous(limits = c(0, rate_limit), labels = scales::label_number()) +
  scale_color_manual(values = process_colors, guide = "none") +
  labs(x = expression(g~O[2]~m^{-2}~d^{-1}), y = "Level I ecoregion") +
  base_theme +
  theme(panel.grid.major.y = element_line(color = "grey92", linewidth = .25),
        axis.text.y = element_text(size = 9),
        panel.spacing.x = unit(1.1, "lines"))

figure <- top_a / bottom_a + plot_layout(heights = c(1, 1.35)) +
  plot_annotation(
    title = "July metabolic rates across stream order and ecoregion",
    subtitle = "Matched CONUS reaches · Level I ecoregions ranked by decreasing ER central value",
    caption = paste(
      "Upper panels: CONUS medians by stream order; shaded ribbons are interquartile ranges of reach rates.",
      "Lower panels: points are medians of available stream-order medians, with each order weighted equally; whiskers span their minimum and maximum.",
      count_caption, sep = "\n"
    )
  )
dir.create("figures", showWarnings = FALSE)
ggsave("figures/figure_1_alternative_a_ranked_ranges.png", figure,
       width = 15, height = 10, dpi = 300, bg = "white")
