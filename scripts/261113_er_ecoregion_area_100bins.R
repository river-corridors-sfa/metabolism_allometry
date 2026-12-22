# Detailed July ER enrichment by drainage area (Figure 2 companion).
source("scripts/00_setup.R")
library(dplyr)
library(ggplot2)

edges <- 10^seq(1, 5.5, length.out = 101)
flow <- sf::st_read("data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp", quiet = TRUE) |>
  sf::st_drop_geometry() |>
  transmute(comid = as.character(comid), huc = stringr::str_pad(as.character(huc), 8, pad = "0"), drainage_km2 = uparea)
eco <- readr::read_csv("data/processed/04b_huc08_l1_ecoregion_lookup.csv", col_types = readr::cols(huc = readr::col_character()), show_col_types = FALSE) |>
  select(huc, l1_ecoregion)
area <- readr::read_csv("data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv",
                        col_select = c(COMID, lengthkm, merit_width),
                        col_types = readr::cols(COMID = readr::col_character(), .default = readr::col_double()), show_col_types = FALSE) |>
  transmute(comid = COMID, stream_area_m2 = lengthkm * 1000 * merit_width)
met <- readRDS("data/processed/03_filtered_no_uparea_monthly_metabolism.rds") |>
  filter(month == 7) |>
  transmute(comid = as.character(comid), GPP = gpp_g_o2_m2_d, ER = er_g_o2_m2_d)

# Match Figure 2's joint GPP/ER coverage and nonnegative rate rule.
dat <- flow |>
  left_join(eco, by = "huc") |>
  left_join(area, by = "comid") |>
  left_join(met, by = "comid") |>
  filter(!is.na(l1_ecoregion), is.finite(drainage_km2),
         drainage_km2 >= edges[1], drainage_km2 <= tail(edges, 1),
         is.finite(stream_area_m2), stream_area_m2 > 0,
         is.finite(GPP), GPP >= 0, is.finite(ER), ER >= 0) |>
  mutate(bin = pmin(100L, findInterval(drainage_km2, edges, rightmost.closed = TRUE)))

summary <- dat |>
  group_by(l1_ecoregion, bin) |>
  summarise(n_reaches = n(), stream_area = sum(stream_area_m2),
            metabolism = sum(ER * stream_area_m2), .groups = "drop") |>
  group_by(l1_ecoregion) |>
  mutate(enrichment = (metabolism / sum(metabolism)) / (stream_area / sum(stream_area)),
         log_enrichment = if_else(enrichment > 0, log2(enrichment), NA_real_)) |>
  ungroup() |>
  mutate(xmid = sqrt(edges[bin] * edges[bin + 1]),
         xmin = edges[bin], xmax = edges[bin + 1])

dir.create("figures", showWarnings = FALSE)
readr::write_csv(summary, "figures/figure_2_er_ecoregion_area_100bins.csv")
p <- ggplot(summary, aes(y = factor(l1_ecoregion, levels = rev(sort(unique(l1_ecoregion)))))) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = as.numeric(factor(l1_ecoregion, levels = rev(sort(unique(l1_ecoregion))))) - .48,
                ymax = as.numeric(factor(l1_ecoregion, levels = rev(sort(unique(l1_ecoregion))))) + .48,
                fill = log_enrichment), color = NA) +
  geom_hline(yintercept = seq(.5, length(unique(summary$l1_ecoregion)) + .5), color = "white", linewidth = .25) +
  scale_x_log10(limits = c(10, 10^5.5), breaks = 10^(1:5), labels = scales::label_number()) +
  scale_fill_gradientn(colours = c("#003BFF", "lightblue", "#FFE600", "orange", "#FF0033"),
                       values = scales::rescale(c(-2, -.08, 0, .08, 2)), limits = c(-2, 2),
                       oob = scales::squish, breaks = c(-2, -1, 0, 1, 2),
                       labels = c("0.25×", "0.5×", "1×", "2×", "4×"),
                       na.value = "grey85", name = "ER enrichment") +
  labs(x = "Upstream drainage area (km²)", y = NULL,
       title = "ER enrichment by ecoregion and drainage area",
       subtitle = "July six-component predictions; 100 log-spaced bins from 10 to 316,228 km²") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = 10))
ggsave("figures/figure_2_er_ecoregion_area_100bins.png", p, width = 17, height = 6.5, dpi = 300, bg = "white")
