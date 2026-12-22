# Figure 1 companion: CONUS and Level 1 ecoregion stream-order violins.
# Run from repository root: Rscript scripts/261119_fig1_violin_ecoregion.R
library(tidyverse)
library(sf)
library(patchwork)

flowlines <- st_read(
  "data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp",
  quiet = TRUE
) |>
  st_drop_geometry() |>
  transmute(comid = as.character(comid), huc = str_pad(as.character(huc), 8, pad = "0"),
            stream_order = factor(as.integer(order), levels = 1:8))
ecoregions <- read_csv("data/processed/04b_huc08_l1_ecoregion_lookup.csv",
                       col_types = cols(huc = col_character()), show_col_types = FALSE) |>
  select(huc, ecoregion = l1_ecoregion)
predictions <- readRDS("data/processed/03_filtered_no_uparea_monthly_metabolism.rds") |>
  as_tibble() |>
  filter(month == 7L) |>
  transmute(comid = as.character(comid), ER = er_g_o2_m2_d,
            GPP = gpp_g_o2_m2_d)
stopifnot(!anyDuplicated(flowlines$comid), !anyDuplicated(ecoregions$huc),
          !anyDuplicated(predictions$comid))

joined <- flowlines |>
  left_join(ecoregions, by = "huc", relationship = "many-to-one") |>
  left_join(predictions, by = "comid", relationship = "one-to-one")
stopifnot(!anyNA(joined$ecoregion), !anyNA(joined$stream_order))
rates <- joined |>
  pivot_longer(c(ER, GPP), names_to = "process", values_to = "rate") |>
  filter(is.finite(rate), rate > 0) |>
  mutate(process = factor(process, levels = c("ER", "GPP")),
         ecoregion = factor(ecoregion, levels = sort(unique(ecoregion))))
summary <- rates |>
  group_by(ecoregion, process, stream_order) |>
  summarise(n = n(), median_g_o2_m2_d = median(rate),
            q1_g_o2_m2_d = quantile(rate, .25),
            q3_g_o2_m2_d = quantile(rate, .75), .groups = "drop")
conus_summary <- rates |>
  group_by(process, stream_order) |>
  summarise(n = n(), median_g_o2_m2_d = median(rate),
            q1_g_o2_m2_d = quantile(rate, .25),
            q3_g_o2_m2_d = quantile(rate, .75), .groups = "drop") |>
  mutate(ecoregion = "CONUS", .before = 1)
dir.create("figures", showWarnings = FALSE)
write_csv(bind_rows(conus_summary, summary |> mutate(ecoregion = as.character(ecoregion))),
          "figures/figure_1_violin_ecoregion_summary.csv")

rate_max <- quantile(rates$rate, .99)
colors <- c(ER = "#D55E00", GPP = "#0072B2")
violin_style <- list(
  scale_fill_manual(values = colors),
  scale_x_discrete(drop = FALSE),
  scale_y_continuous(labels = scales::label_number()),
  coord_cartesian(ylim = c(0, rate_max)),
  labs(x = "Stream order", y = expression(g~O[2]~m^{-2}~d^{-1})),
  theme_bw(base_size = 11),
  theme(panel.grid.minor = element_blank(), legend.position = "none",
        strip.text = element_text(face = "bold"))
)

conus_violin <- rates |> add_count(process, stream_order) |> filter(n >= 2)
top <- ggplot(conus_violin, aes(stream_order, rate, fill = process)) +
  geom_violin(scale = "width", trim = TRUE, alpha = .75,
              color = "grey30", linewidth = .2) +
  stat_summary(data = rates, fun = median, geom = "point", shape = 21,
               fill = "white", color = "black", size = 2.5, stroke = .65) +
  facet_wrap(~process, nrow = 1) +
  violin_style +
  labs(title = "CONUS", subtitle = "White dots mark medians") +
  theme(plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10))

eco_violin <- rates |> add_count(ecoregion, process, stream_order) |> filter(n >= 2)
bottom <- ggplot(eco_violin, aes(stream_order, rate, fill = process)) +
  geom_violin(scale = "width", trim = TRUE, alpha = .75,
              color = "grey30", linewidth = .15) +
  stat_summary(data = rates, fun = median, geom = "point", shape = 21,
               fill = "white", color = "black", size = 1.7, stroke = .45) +
  facet_grid(ecoregion ~ process, drop = FALSE, switch = "y",
             labeller = labeller(ecoregion = function(x) str_wrap(x, width = 19))) +
  violin_style +
  labs(title = "Level 1 ecoregions") +
  theme(plot.title = element_text(face = "bold", size = 14),
        strip.text.y.left = element_text(size = 9, angle = 0, hjust = 1),
        strip.placement = "outside",
        axis.text.x = element_text(size = 8), axis.text.y = element_text(size = 8))

figure <- top / bottom +
  plot_layout(heights = c(1.5, 5)) +
  plot_annotation(
    title = "July modeled metabolic rates by stream order and ecoregion",
    subtitle = "Six-component predictions; positive finite ER and GPP rates shown separately",
    caption = "Violin density uses all eligible rates; the shared y-axis is capped at the pooled 99th percentile for display only. A single observation has a median dot but no violin."
  )
ggsave("figures/figure_1_violin_ecoregions.png", figure,
       width = 14, height = 22, dpi = 300, bg = "white")
ggsave("figures/figure_1_violin_ecoregions.pdf", figure,
       width = 14, height = 22, bg = "white")
cat("Usable observations by process:\n")
print(rates |> count(process))
cat("Display maximum:", signif(rate_max, 4), "g O2 m-2 d-1\n")
