# Figure 2 companion: binned raw July rates relative to each panel's median.
# Run from repository root: Rscript scripts/261119_fig2_ecoregion_raw_rates_median.R
library(tidyverse)
library(sf)

area_breaks <- 10^seq(1, 6.5, by = .5)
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
rates <- readRDS("data/processed/03_filtered_no_uparea_monthly_metabolism.rds") |>
  as_tibble() |> filter(month == 7L) |>
  transmute(comid = as.character(comid), ER = er_g_o2_m2_d,
            GPP = gpp_g_o2_m2_d)
stopifnot(!anyDuplicated(flowlines$comid), !anyDuplicated(ecoregions$huc),
          !anyDuplicated(stream_area$comid), !anyDuplicated(rates$comid))

# Match the source enrichment figure's reach set, including its nonnegative
# jointly valid rates and local stream-area requirement.
reaches <- flowlines |>
  left_join(ecoregions, by = "huc", relationship = "many-to-one") |>
  left_join(stream_area, by = "comid", relationship = "one-to-one") |>
  left_join(rates, by = "comid", relationship = "one-to-one") |>
  mutate(area_bin = cut(drainage_km2, area_breaks, include.lowest = TRUE)) |>
  filter(!is.na(ecoregion), !is.na(area_bin),
         is.finite(stream_area_m2), stream_area_m2 > 0,
         is.finite(ER), ER >= 0, is.finite(GPP), GPP >= 0)
stopifnot(!anyDuplicated(reaches$comid))

area_rows <- reaches |>
  pivot_longer(c(ER, GPP), names_to = "process", values_to = "rate") |>
  transmute(ecoregion, process, metric = "Drainage area",
            bin = as.character(area_bin), rate)
order_rows <- reaches |> filter(!is.na(stream_order)) |>
  pivot_longer(c(ER, GPP), names_to = "process", values_to = "rate") |>
  transmute(ecoregion, process, metric = "Stream order",
            bin = as.character(stream_order), rate)
panel_rows <- bind_rows(area_rows, order_rows)
panel_medians <- panel_rows |>
  group_by(ecoregion, process, metric) |>
  summarise(ecoregion_median_rate = median(rate), panel_n = n(), .groups = "drop")
tiles <- panel_rows |>
  group_by(ecoregion, process, metric, bin) |>
  summarise(median_rate = median(rate), n_reaches = n(), .groups = "drop") |>
  left_join(panel_medians, by = c("ecoregion", "process", "metric")) |>
  mutate(relative_to_median = if_else(median_rate > ecoregion_median_rate,
                                      "Above median", "At/below median"),
         rate_label = scales::number(median_rate, accuracy = .1, trim = TRUE),
         ecoregion = factor(ecoregion, levels = rev(sort(unique(ecoregion)))),
         process = factor(process, levels = c("ER", "GPP")),
         metric = factor(metric, levels = c("Drainage area", "Stream order")),
         bin = factor(bin, levels = c(levels(reaches$area_bin),
                                      as.character(sort(unique(reaches$stream_order[!is.na(reaches$stream_order)]))))))
stopifnot(all(tiles$n_reaches > 0),
          all(is.finite(tiles$median_rate)),
          all(is.finite(tiles$ecoregion_median_rate)))
dir.create("figures", showWarnings = FALSE)
write_csv(tiles |> mutate(across(c(ecoregion, process, metric, bin), as.character)),
          "figures/figure_2_ecoregion_raw_rates_median_tiles.csv")

figure <- ggplot(tiles, aes(bin, ecoregion, fill = relative_to_median)) +
  geom_tile(color = "white", linewidth = .35) +
  geom_text(aes(label = rate_label), size = 2.25, color = "#202020") +
  facet_grid(process ~ metric, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("At/below median" = "#A6CEE3",
                               "Above median" = "#FDBF6F"),
                    name = "Bin median vs.\necoregion median") +
  labs(title = "Median raw metabolic rates by ecoregion and river size",
       subtitle = "July six-component predictions; numbers in tiles are g O2 m^-2 d^-1",
       x = NULL, y = NULL,
       caption = "Each tile is the median reach-level areal rate in that bin. Blue/orange compares it with the median of all eligible reaches in that ecoregion, process, and x-axis panel; empty bins are blank. ER and GPP use the same jointly valid reaches as the source enrichment figure.") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(),
        strip.text = element_text(face = "bold", size = 12),
        legend.position = "right")
ggsave("figures/figure_2_ecoregion_raw_rates_median.png", figure,
       width = 17, height = 10, dpi = 300, bg = "white")
ggsave("figures/figure_2_ecoregion_raw_rates_median.pdf", figure,
       width = 17, height = 10, bg = "white")
cat("Matched reaches:", nrow(reaches), "\n")
cat("Tiles by process and metric:\n")
print(tiles |> count(process, metric))
