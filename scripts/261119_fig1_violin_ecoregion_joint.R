# Figure 1 companion: jointly valid ER, GPP, and GPP - ER violins.
# Run from repository root: Rscript scripts/261119_fig1_violin_ecoregion_joint.R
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
  filter(is.finite(ER), ER > 0, is.finite(GPP), GPP > 0) |>
  mutate(GPP_minus_ER = GPP - ER) |>
  pivot_longer(c(ER, GPP, GPP_minus_ER), names_to = "process", values_to = "rate") |>
  mutate(process = recode(process, GPP_minus_ER = "GPP - ER"),
         process = factor(process, levels = c("ER", "GPP", "GPP - ER")),
         ecoregion = factor(ecoregion, levels = sort(unique(ecoregion))))
stopifnot(nrow(rates) == 3L * n_distinct(rates$comid),
          all(rates$rate[rates$process %in% c("ER", "GPP")] > 0))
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
          "figures/figure_1_violin_ecoregions_joint_summary.csv")

rate_max <- quantile(abs(rates$rate), .99)
colors <- c(ER = "#D55E00", GPP = "#0072B2", "GPP - ER" = "#6A51A3")
violin_style <- list(
  scale_fill_manual(values = colors),
  scale_x_discrete(drop = FALSE),
  scale_y_continuous(labels = scales::label_number()),
  coord_cartesian(ylim = c(-rate_max, rate_max)),
  labs(x = "Stream order", y = expression(g~O[2]~m^{-2}~d^{-1})),
  theme_bw(base_size = 11),
  theme(panel.grid.minor = element_blank(), legend.position = "none",
        strip.text = element_text(face = "bold"))
)

conus_violin <- rates |> add_count(process, stream_order) |> filter(n >= 2)
top <- ggplot(conus_violin, aes(stream_order, rate, fill = process)) +
  geom_hline(yintercept = 0, color = "grey55", linewidth = .35) +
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
  geom_hline(yintercept = 0, color = "grey55", linewidth = .35) +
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
    title = "July modeled ER, GPP, and GPP - ER by stream order and ecoregion",
    subtitle = "Six-component predictions; the same reaches have finite, positive ER and GPP",
    caption = "GPP - ER may be negative. The shared y-axis is capped symmetrically at the pooled 99th percentile of absolute values for display only; density and medians use all paired values. A single observation has a median dot but no violin."
  )
ggsave("figures/figure_1_violin_ecoregions_joint.png", figure,
       width = 19, height = 22, dpi = 300, bg = "white")
ggsave("figures/figure_1_violin_ecoregions_joint.pdf", figure,
       width = 19, height = 22, bg = "white")
cat("Paired observations by process:\n")
print(rates |> count(process))
cat("Symmetric display maximum:", signif(rate_max, 4), "g O2 m-2 d-1\n")
