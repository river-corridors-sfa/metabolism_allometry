
# Figure 2: Metabolic enrichment by ecoregion

# 0. Setup ------------------------------------------------------------------

rm(list = ls())
source("scripts/00_setup.R")

dir.create("figures", showWarnings = FALSE)

month_selected <- 7
area_breaks <- 10^seq(1, 6.5, by = 0.5)


# 1. Read data ---------------------------------------------------------------

flowlines <- read_sf(
  "data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"
) %>%
  clean_names() %>%
  st_drop_geometry() %>%
  transmute(
    stream_order = order, 
    comid = as.character(comid),
    huc = str_pad(as.character(huc), 8, pad = "0"),
    drainage_km2 = uparea
  )

ecoregions <- read_csv(
  "data/processed/04b_huc08_l1_ecoregion_lookup.csv",
  col_types = cols(huc = col_character()),
  show_col_types = FALSE
) %>%
  select(huc, l1_ecoregion)

stream_area <- read_csv(
  "data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv",
  col_select = c(COMID, lengthkm, merit_width),
  col_types = cols(COMID = col_character(), .default = col_double()),
  show_col_types = FALSE
) %>%
  transmute(
    comid = COMID,
    stream_area_m2 = lengthkm * 1000 * merit_width
  )

metabolism <- readRDS(
  "data/processed/03_filtered_no_uparea_monthly_metabolism.rds"
) %>%
  filter(month == month_selected) %>%
  transmute(
    comid = as.character(comid),
    GPP = gpp_g_o2_m2_d,
    ER = er_g_o2_m2_d
  ) %>%
  mutate(across(c(GPP, ER),
                ~ if_else(is.finite(.x) & .x >= 0, .x, NA_real_)))

stopifnot(
  !anyDuplicated(flowlines$comid),
  !anyDuplicated(ecoregions$huc),
  !anyDuplicated(stream_area$comid),
  !anyDuplicated(metabolism$comid)
)


# 2. Assemble reach-level data -----------------------------------------------

reaches <- flowlines %>%
  left_join(ecoregions, by = "huc", relationship = "many-to-one") %>%
  left_join(stream_area, by = "comid", relationship = "one-to-one") %>%
  left_join(metabolism, by = "comid", relationship = "one-to-one") %>%
  mutate(
    area_bin = cut(drainage_km2, area_breaks, include.lowest = TRUE)
  ) %>%
  filter(
    !is.na(l1_ecoregion),
    !is.na(area_bin),
    is.finite(stream_area_m2),
    stream_area_m2 > 0
  )


# 3. Calculate metabolic enrichment ------------------------------------------

# Matched GPP/ER coverage ensures the same reaches and
# stream surface area contribute to both processes.

allocation <- reaches %>%
  filter(!is.na(GPP), !is.na(ER)) %>%
  pivot_longer(c(ER, GPP),
               names_to = "process", values_to = "rate") %>%
  group_by(l1_ecoregion, process, area_bin) %>%
  summarise(
    stream_area = sum(stream_area_m2),
    metabolism = sum(rate * stream_area_m2),
    n_reaches = n(),
    .groups = "drop"
  ) %>%
  group_by(l1_ecoregion, process) %>%
  mutate(
    area_pct = stream_area / sum(stream_area),
    metabolism_pct = metabolism / sum(metabolism),
    enrichment = metabolism_pct / area_pct,
    log_enrichment = if_else(
      enrichment > 0, log2(enrichment), NA_real_
    )
  ) %>%
  ungroup()

allocation_order <- reaches %>%
  filter(!is.na(GPP), !is.na(ER), !is.na(stream_order)) %>%
  pivot_longer(c(ER, GPP),
               names_to = "process", values_to = "rate") %>%
  group_by(l1_ecoregion, process, stream_order) %>%
  summarise(
    stream_area = sum(stream_area_m2),
    metabolism = sum(rate * stream_area_m2),
    n_reaches = n(),
    .groups = "drop"
  ) %>%
  group_by(l1_ecoregion, process) %>%
  mutate(
    area_pct = stream_area / sum(stream_area),
    metabolism_pct = metabolism / sum(metabolism),
    enrichment = metabolism_pct / area_pct,
    log_enrichment = if_else(
      enrichment > 0, log2(enrichment), NA_real_
    )
  ) %>%
  ungroup()


# 4. Plot --------------------------------------------------------------------

region_order <- allocation %>%
  distinct(l1_ecoregion) %>%
  arrange(l1_ecoregion) %>%
  pull(l1_ecoregion)

plot_data <- bind_rows(
  allocation %>%
    transmute(l1_ecoregion, process,
              metric = "Drainage area",
              bin = as.character(area_bin),
              log_enrichment),
  
  allocation_order %>%
    transmute(l1_ecoregion, process,
              metric = "Stream order",
              bin = as.character(stream_order),
              log_enrichment)
) %>%
  mutate(
    l1_ecoregion = factor(l1_ecoregion, levels = rev(region_order)),
    process = factor(process, levels = c("ER", "GPP")),
    metric = factor(metric, levels = c("Drainage area", "Stream order")),
    bin = factor(bin, levels = c(
      levels(reaches$area_bin),
      as.character(sort(unique(reaches$stream_order[!is.na(reaches$stream_order)])))
    ))
  )

figure_2 <- ggplot(
  plot_data,
  aes(x = bin, y = l1_ecoregion, fill = log_enrichment)
) +
  geom_tile(color = "white", linewidth = 0.4) +
  facet_grid(process ~ metric, scales = "free_x", space = "free_x") +
  scale_fill_gradientn(
    colours = c("#003BFF", "lightblue", "#FFE600",
                "orange", "#FF0033"),
    values = scales::rescale(c(-2, -0.08, 0, 0.08, 2)),
    limits = c(-2, 2),
    oob = scales::squish,
    breaks = c(-2, -1, 0, 1, 2),
    labels = c("0.25×", "0.5×", "1×", "2×", "4×"),
    na.value = "grey85",
    name = "Metabolic enrichment"
  ) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold", size = 12),
    legend.position = "right"
  )

figure_2

ggsave(
  "figures/figure_2_ecoregion_enrichment_2x2.png",
  figure_2,
  width = 13,
  height = 9,
  dpi = 300,
  bg = "white"
)


# 5. Supplemental figure: Raw metabolic rates -------------------------------

# raw_rates <- reaches %>%
#   filter(!is.na(GPP), !is.na(ER)) %>%
#   pivot_longer(c(ER, GPP),
#                names_to = "process", values_to = "rate") %>%
#   group_by(l1_ecoregion, process, area_bin) %>%
#   summarise(
#     median_rate = median(rate),
#     .groups = "drop"
#   ) %>%
#   mutate(
#     l1_ecoregion = factor(l1_ecoregion, levels = rev(region_order)),
#     process = factor(process, levels = c("ER", "GPP"))
#   )
# 
# figure_s1 <- ggplot(
#   raw_rates,
#   aes(x = area_bin, y = l1_ecoregion, fill = median_rate)
# ) +
#   geom_tile(color = "white", linewidth = 0.4) +
#   facet_wrap(~process, nrow = 1) +
#   scale_fill_viridis_c(
#     option = "D",
#     name = expression(g~O[2]~m^{-2}~d^{-1}),
#     na.value = "grey85"
#   ) +
#   labs(
#     x = "Upstream drainage area (km²)",
#     y = NULL
#   ) +
#   theme_bw(base_size = 11) +
#   theme(
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     panel.grid = element_blank(),
#     strip.text = element_text(face = "bold", size = 13)
#   )
# 
# figure_s1
# 
# ggsave(
#   "figures/figure_s1_ecoregion_raw_metabolism.png",
#   figure_s1,
#   width = 11.25,
#   height = 6.5,
#   dpi = 300,
#   bg = "white"
# )

