# Summed reach-local ER and GPP flux by Level 1 ecoregion and stream order.
# Run from repository root: Rscript scripts/261119_fig2_stream_order_flux_contributions.R
library(tidyverse)
library(sf)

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

# Match the paired reach set used in the preceding violin/heatmap figure.
reaches <- flowlines |>
  left_join(ecoregions, by = "huc", relationship = "many-to-one") |>
  left_join(stream_area, by = "comid", relationship = "one-to-one") |>
  left_join(predictions, by = "comid", relationship = "one-to-one") |>
  filter(!is.na(ecoregion), !is.na(stream_order),
         is.finite(drainage_km2),
         drainage_km2 >= 10, drainage_km2 <= 10^6.5,
         is.finite(stream_area_m2), stream_area_m2 > 0,
         is.finite(ER), ER >= 0, is.finite(GPP), GPP >= 0)
stopifnot(!anyDuplicated(reaches$comid), nrow(reaches) > 0)
fluxes <- reaches |>
  pivot_longer(c(ER, GPP), names_to = "process", values_to = "areal_rate_g_o2_m2_d") |>
  mutate(local_flux_g_o2_d = areal_rate_g_o2_m2_d * stream_area_m2)
tiles <- fluxes |>
  group_by(ecoregion, process, stream_order) |>
  summarise(n_reaches = n(), stream_area_m2 = sum(stream_area_m2),
            flux_g_o2_d = sum(local_flux_g_o2_d), .groups = "drop") |>
  group_by(ecoregion, process) |>
  arrange(stream_order, .by_group = TRUE) |>
  mutate(ecoregion_total_g_o2_d = sum(flux_g_o2_d),
         order_share_pct = 100 * flux_g_o2_d / ecoregion_total_g_o2_d,
         cumulative_through_order_g_o2_d = cumsum(flux_g_o2_d),
         cumulative_through_order_pct = cumsum(order_share_pct)) |>
  ungroup() |>
  mutate(ecoregion = factor(ecoregion, levels = rev(sort(unique(ecoregion)))),
         process = factor(process, levels = c("ER", "GPP")))
stopifnot(all(tiles$flux_g_o2_d >= 0),
          all(is.finite(tiles$order_share_pct)),
          isTRUE(all.equal(sum(tiles$flux_g_o2_d),
                           sum(fluxes$local_flux_g_o2_d))),
          all(abs(tiles |> group_by(ecoregion, process) |>
                    summarise(s = sum(order_share_pct), .groups = "drop") |>
                    pull(s) - 100) < 1e-8),
          all(tiles |> group_by(ecoregion, process) |>
                summarise(last = last(cumulative_through_order_pct), .groups = "drop") |>
                pull(last) > 99.999999))
dir.create("figures", showWarnings = FALSE)
write_csv(tiles |> mutate(across(c(ecoregion, process, stream_order), as.character)),
          "figures/figure_2_stream_order_flux_contributions.csv")

flux_label <- scales::label_number(scale_cut = scales::cut_short_scale(),
                                   accuracy = .1)
tiles <- tiles |>
  mutate(label = paste0(flux_label(flux_g_o2_d), "\n",
                        scales::number(order_share_pct, accuracy = .1), "%"),
         label_color = if_else(order_share_pct < 3 | order_share_pct > 35,
                               "white", "#202020"))
figure <- ggplot(tiles, aes(stream_order, ecoregion, fill = order_share_pct)) +
  geom_tile(color = "white", linewidth = .4) +
  geom_text(aes(label = label, color = label_color), size = 2.75, lineheight = .9) +
  scale_color_identity() +
  facet_wrap(~process, nrow = 1) +
  scale_x_discrete(drop = FALSE) +
  scale_fill_gradientn(
    colours = c("#003BFF", "lightblue", "#FFE600", "orange", "#FF0033"),
    limits = c(0, max(tiles$order_share_pct)),
    name = "Share of ecoregion\nprocess total (%)"
  ) +
  labs(title = "Where do modeled ER and GPP totals accumulate across stream orders?",
       subtitle = "July six-component predictions; one local contribution per reach",
       x = "Stream order", y = "Level 1 ecoregion",
       caption = stringr::str_wrap(
         "Tile text gives summed local flux (g O2 d^-1) and its share of that ecoregion's process total. Color shows the same share. The CSV also reports the running cumulative share through each order. These are process totals, not routed upstream sums.",
         width = 130)) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
        strip.text = element_text(face = "bold", size = 12),
        axis.text.y = element_text(size = 9))
ggsave("figures/figure_2_stream_order_flux_contributions.png", figure,
       width = 15, height = 9.2, dpi = 300, bg = "white")
ggsave("figures/figure_2_stream_order_flux_contributions.pdf", figure,
       width = 15, height = 9.2, bg = "white")
cat("Matched reaches:", nrow(reaches), "\n")
cat("Total modeled local flux by process (g O2 d^-1):\n")
print(fluxes |> group_by(process) |>
        summarise(total = sum(local_flux_g_o2_d), .groups = "drop"))
