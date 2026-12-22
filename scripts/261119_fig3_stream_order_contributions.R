# July CONUS stream-order shares of local surface area and modeled metabolism.
# Run from repository root: Rscript scripts/261119_fig3_stream_order_contributions.R
library(tidyverse)
library(sf)

flowlines <- st_read(
  "data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp",
  quiet = TRUE
) |>
  st_drop_geometry() |>
  transmute(comid = as.character(comid), huc = str_pad(as.character(huc), 8, pad = "0"),
            drainage_km2 = as.numeric(uparea), stream_order = as.integer(order))
ecoregions <- read_csv("data/processed/04b_huc08_l1_ecoregion_lookup.csv",
                       col_types = cols(huc = col_character()), show_col_types = FALSE) |>
  select(huc, l1_ecoregion)
surface <- read_csv("data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv",
                    col_select = c(COMID, lengthkm, merit_width),
                    col_types = cols(COMID = col_character(), .default = col_double()),
                    show_col_types = FALSE) |>
  transmute(comid = COMID, surface_m2 = lengthkm * 1000 * merit_width)
rates <- readRDS("data/processed/03_filtered_no_uparea_monthly_metabolism.rds") |>
  as_tibble() |> filter(month == 7L) |>
  transmute(comid = as.character(comid), ER = er_g_o2_m2_d,
            GPP = gpp_g_o2_m2_d)
stopifnot(!anyDuplicated(flowlines$comid), !anyDuplicated(ecoregions$huc),
          !anyDuplicated(surface$comid), !anyDuplicated(rates$comid))

# Match the preceding July violin/heatmap universe before screening rates.
base <- flowlines |>
  left_join(ecoregions, by = "huc", relationship = "many-to-one") |>
  left_join(surface, by = "comid", relationship = "one-to-one") |>
  left_join(rates, by = "comid", relationship = "one-to-one") |>
  filter(!is.na(l1_ecoregion), stream_order %in% 1:8,
         is.finite(drainage_km2), between(drainage_km2, 10, 10^6.5),
         is.finite(surface_m2), surface_m2 > 0)

# In this processed product ER is a positive respiration magnitude, not a
# signed oxygen exchange. Negative ER and GPP predictions are anomalous and
# excluded as recorded; neither abs() nor zero replacement is used.
valid_er <- is.finite(base$ER) & base$ER >= 0
valid_gpp <- is.finite(base$GPP) & base$GPP >= 0
valid_er[is.na(valid_er)] <- FALSE
valid_gpp[is.na(valid_gpp)] <- FALSE
reaches <- base[valid_er & valid_gpp, ] |>
  mutate(ER_flux = ER * surface_m2, GPP_flux = GPP * surface_m2)
stopifnot(!anyDuplicated(base$comid), !anyDuplicated(reaches$comid),
          nrow(reaches) > 0, all(reaches$ER_flux >= 0),
          all(reaches$GPP_flux >= 0))

shares <- reaches |>
  group_by(stream_order) |>
  summarise(n = n(), `River surface area` = sum(surface_m2),
            `Total ER` = sum(ER_flux), `Total GPP` = sum(GPP_flux),
            .groups = "drop") |>
  pivot_longer(c(`River surface area`, `Total ER`, `Total GPP`),
               names_to = "quantity", values_to = "total") |>
  group_by(quantity) |>
  mutate(percent = 100 * total / sum(total)) |>
  ungroup() |>
  mutate(quantity = factor(quantity,
                           levels = c("River surface area", "Total ER", "Total GPP")),
         stream_order = factor(stream_order, levels = 1:8))
stopifnot(all(abs(shares |> group_by(quantity) |>
                    summarise(sum_pct = sum(percent), .groups = "drop") |>
                    pull(sum_pct) - 100) < 1e-8))

palette <- c("#355C7D", "#3C85A7", "#47A6A0", "#83B967",
             "#C8C65C", "#E9AD45", "#DD7840", "#B94F46")
figure <- ggplot(shares, aes(quantity, percent, fill = stream_order)) +
  geom_col(width = 0.66, color = "white", linewidth = 0.35,
           position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = palette, drop = FALSE, name = "Stream order") +
  scale_y_continuous(breaks = seq(0, 100, 20),
                     labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(x = NULL, y = "Share of matched-reach total",
       title = "Where does modeled river metabolism occur?",
       subtitle = "July across CONUS; local reach contributions by stream order",
       caption = "ER and GPP are modeled areal rates × local reach surface area. All bars use the same reaches.") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 15),
        axis.text.x = element_text(size = 11, color = "#222222"),
        legend.position = "right", legend.key.size = grid::unit(0.55, "cm"))
dir.create("figures", showWarnings = FALSE)
ggsave("figures/figure_3_stream_order_contributions.png", figure,
       width = 8.4, height = 5.4, dpi = 400, bg = "white")
ggsave("figures/figure_3_stream_order_contributions.pdf", figure,
       width = 8.4, height = 5.4, bg = "white")

# Alternate view of the same percentages; the stacked-bar files stay intact.
area_share <- shares |>
  filter(quantity == "River surface area") |>
  transmute(stream_order, area_percent = percent)
dumbbell <- shares |>
  filter(quantity != "River surface area") |>
  transmute(stream_order, process = factor(as.character(quantity),
                                           levels = c("Total ER", "Total GPP"),
                                           labels = c("ER", "GPP")),
            metabolism_percent = percent) |>
  left_join(area_share, by = "stream_order", relationship = "many-to-one")
stopifnot(nrow(dumbbell) == 16L,
          all(dumbbell$area_percent ==
                area_share$area_percent[match(dumbbell$stream_order,
                                              area_share$stream_order)]),
          all(abs(dumbbell |> group_by(process) |>
                    summarise(total = sum(metabolism_percent), .groups = "drop") |>
                    pull(total) - 100) < 1e-8),
          abs(sum(area_share$area_percent) - 100) < 1e-8)

dumbbell_figure <- ggplot(dumbbell, aes(y = stream_order)) +
  geom_segment(aes(x = area_percent, xend = metabolism_percent,
                   yend = stream_order), color = "#A9A9A9", linewidth = 0.65) +
  geom_point(aes(x = area_percent, shape = "River surface area"),
             color = "#777777", size = 2.8) +
  geom_point(data = filter(dumbbell, process == "ER"),
             aes(x = metabolism_percent, shape = "Metabolism"),
             color = "#D87528", size = 3.1) +
  geom_point(data = filter(dumbbell, process == "GPP"),
             aes(x = metabolism_percent, shape = "Metabolism"),
             color = "#2779AC", size = 3.1) +
  facet_wrap(~process, nrow = 1) +
  scale_y_discrete(limits = as.character(8:1)) +
  scale_x_continuous(labels = function(x) paste0(x, "%"),
                     breaks = seq(0, 20, 5), limits = c(0, 21),
                     expand = expansion(mult = c(0.02, 0.02))) +
  scale_shape_manual(name = NULL, values = c("River surface area" = 16,
                                             "Metabolism" = 17),
                     breaks = c("River surface area", "Metabolism"),
                     guide = guide_legend(override.aes = list(
                       color = c("#777777", "#303030")))) +
  labs(x = "Share of respective CONUS total", y = "Stream order",
       title = "Where does modeled river metabolism occur?",
       subtitle = "July; metabolic contribution relative to the same reaches' river surface area",
       caption = "Orange = ER; blue = GPP. Points to the right of gray indicate a larger metabolism share than area share.") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        strip.text = element_text(face = "bold", size = 12),
        plot.title = element_text(face = "bold", size = 15),
        legend.position = "top")
ggsave("figures/figure_3_stream_order_contributions_dumbbell.png",
       dumbbell_figure, width = 8.4, height = 5.4, dpi = 400, bg = "white")
ggsave("figures/figure_3_stream_order_contributions_dumbbell.pdf",
       dumbbell_figure, width = 8.4, height = 5.4, bg = "white")

# Within each ecoregion, compare order-specific metabolism and surface shares.
eco_shares <- reaches |>
  group_by(l1_ecoregion, stream_order) |>
  summarise(surface_m2 = sum(surface_m2), ER_flux = sum(ER_flux),
            GPP_flux = sum(GPP_flux), .groups = "drop") |>
  group_by(l1_ecoregion) |>
  mutate(area_pct = 100 * surface_m2 / sum(surface_m2),
         ER_pct = 100 * ER_flux / sum(ER_flux),
         GPP_pct = 100 * GPP_flux / sum(GPP_flux)) |>
  ungroup() |>
  pivot_longer(c(ER_pct, GPP_pct), names_to = "process",
               values_to = "metabolism_pct") |>
  mutate(process = factor(process, levels = c("ER_pct", "GPP_pct"),
                          labels = c("ER", "GPP")),
         difference_pp = metabolism_pct - area_pct,
         stream_order = factor(stream_order, levels = 1:8))
stopifnot(all(abs(eco_shares |> group_by(l1_ecoregion, process) |>
                    summarise(area = sum(area_pct), metabolism = sum(metabolism_pct),
                              difference = sum(difference_pp), .groups = "drop") |>
                    mutate(error = pmax(abs(area - 100), abs(metabolism - 100),
                                        abs(difference))) |>
                    pull(error)) < 1e-8))
color_limit <- ceiling(max(abs(eco_shares$difference_pp)))
eco_figure <- ggplot(eco_shares,
                     aes(stream_order, l1_ecoregion, fill = difference_pp)) +
  geom_tile(color = "white", linewidth = 0.5) +
  facet_wrap(~process, nrow = 1) +
  scale_x_discrete(drop = FALSE) +
  scale_fill_gradient2(low = "#3875A7", mid = "#F7F7F7", high = "#D87935",
                       midpoint = 0, limits = c(-color_limit, color_limit),
                       name = "Metabolism - area\n(percentage points)") +
  labs(x = "Stream order", y = "Level 1 ecoregion",
       title = "Where does modeled metabolism exceed its surface-area share?",
       subtitle = "July; each comparison uses the same matched reaches within an ecoregion",
       caption = "Orange: metabolism share exceeds area share. Blue: metabolism share is lower. White: approximately equal.") +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", size = 14),
        axis.text.y = element_text(size = 9))
ggsave("figures/figure_3_stream_order_ecoregion_share_difference.png",
       eco_figure, width = 11, height = 6.5, dpi = 400, bg = "white")
ggsave("figures/figure_3_stream_order_ecoregion_share_difference.pdf",
       eco_figure, width = 11, height = 6.5, bg = "white")

# Compare with separate process-specific screens to gauge paired-screen effects.
process_only <- map_dfr(c("ER", "GPP"), function(process) {
  ok <- if (process == "ER") valid_er else valid_gpp
  base[ok, ] |>
    group_by(stream_order) |>
    summarise(total = sum(.data[[process]] * surface_m2), .groups = "drop") |>
    mutate(quantity = paste("Total", process), percent_only = 100 * total / sum(total))
})
sensitivity <- shares |>
  filter(quantity != "River surface area") |>
  left_join(process_only |>
              mutate(stream_order = factor(stream_order, levels = 1:8)) |>
              select(stream_order, quantity, percent_only),
            by = c("stream_order", "quantity")) |>
  mutate(delta_pp = percent - percent_only)

cat("July candidate reaches with valid geography/order/local surface:", nrow(base), "\n")
cat("Eligible paired reaches:", nrow(reaches), "\n")
cat("Excluded for missing/nonfinite ER:", sum(!is.finite(base$ER)),
    "; negative ER:", sum(is.finite(base$ER) & base$ER < 0), "\n")
cat("Excluded for missing/nonfinite GPP:", sum(!is.finite(base$GPP)),
    "; negative GPP:", sum(is.finite(base$GPP) & base$GPP < 0), "\n")
cat("Excluded for either invalid rate (union):", nrow(base) - nrow(reaches), "\n")
cat("ER convention: positive values are respiration magnitudes in the processed product; negative values are excluded without conversion.\n")
cat("Zero ER:", sum(base$ER == 0, na.rm = TRUE),
    "; zero GPP:", sum(base$GPP == 0, na.rm = TRUE), "\n")
cat("Percent shares by stream order (columns sum to 100):\n")
print(shares |> select(stream_order, quantity, percent) |>
        pivot_wider(names_from = quantity, values_from = percent) |>
        mutate(across(-stream_order, function(x) round(x, 2))), n = 8)
cat("Largest absolute change in order share from paired versus process-only rate screening (percentage points):\n")
print(sensitivity |> group_by(quantity) |>
        summarise(max_abs_pp = max(abs(delta_pp)), .groups = "drop"))
