
# Figure 4: Spatial distribution of metabolic hot spots

# 0. Setup ------------------------------------------------------------------

rm(list = ls())
source("scripts/00_setup.R")

dir.create("figures", showWarnings = FALSE)

hotspot_quantile <- 0.90
map_crs <- 5070


# 1. Read data ---------------------------------------------------------------

flowlines <- read_sf(
  "data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"
) %>%
  clean_names() %>%
  mutate(
    comid = as.character(comid),
    huc = str_pad(as.character(huc), 8, pad = "0")
  )

ecoregions <- read_csv(
  "data/processed/04b_huc08_l1_ecoregion_lookup.csv",
  col_types = cols(huc = col_character()),
  show_col_types = FALSE
) %>%
  select(huc, l1_ecoregion)

metabolism <- readRDS(
  "data/processed/03_filtered_no_uparea_monthly_metabolism.rds"
) %>%
  mutate(
    across(c(gpp_g_o2_m2_d, er_g_o2_m2_d),
           ~ if_else(is.finite(.x) & .x >= 0, .x, NA_real_))
  ) %>%
  group_by(comid = as.character(comid)) %>%
  summarise(
    GPP = if (all(is.na(gpp_g_o2_m2_d))) NA_real_
    else median(gpp_g_o2_m2_d, na.rm = TRUE),
    ER = if (all(is.na(er_g_o2_m2_d))) NA_real_
    else median(er_g_o2_m2_d, na.rm = TRUE),
    n_gpp = sum(!is.na(gpp_g_o2_m2_d)),
    n_er = sum(!is.na(er_g_o2_m2_d)),
    .groups = "drop"
  )

stopifnot(
  !anyDuplicated(flowlines$comid),
  !anyDuplicated(ecoregions$huc),
  !anyDuplicated(metabolism$comid)
)


# 2. Identify hot spots -------------------------------------------------------

network <- flowlines %>%
  left_join(ecoregions, by = "huc", relationship = "many-to-one") %>%
  left_join(metabolism, by = "comid", relationship = "many-to-one") %>%
  filter(!is.na(l1_ecoregion), n_gpp == 12, n_er == 12) %>%
  group_by(l1_ecoregion) %>%
  mutate(
    gpp_hot = GPP >= quantile(GPP, hotspot_quantile),
    er_hot = ER >= quantile(ER, hotspot_quantile)
  ) %>%
  ungroup() %>%
  mutate(
    hotspot = case_when(
      gpp_hot & er_hot ~ "Both",
      gpp_hot ~ "GPP only",
      er_hot ~ "ER only",
      TRUE ~ "Neither"
    ),
    hotspot = factor(
      hotspot,
      levels = c("Neither", "GPP only", "ER only", "Both")
    )
  ) %>%
  st_transform(map_crs)

# Quick summary
network %>%
  st_drop_geometry() %>%
  dplyr::count(hotspot) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  print()


# 3. CONUS outline -----------------------------------------------------------

conus <- rnaturalearth::ne_states(
  country = "United States of America",
  returnclass = "sf"
) %>%
  clean_names() %>%
  filter(!postal %in% c("AK", "HI", "PR")) %>%
  summarise(geometry = st_union(geometry)) %>%
  st_transform(map_crs)

extent <- st_bbox(conus)


# 4. Plot --------------------------------------------------------------------

figure_4 <- ggplot() +
  geom_sf(
    data = conus,
    fill = "white", color = "grey50", linewidth = 0.25
  ) +
  geom_sf(
    data = network %>% filter(hotspot == "Neither"),
    color = "grey85", linewidth = 0.12
  ) +
  geom_sf(
    data = network %>% filter(hotspot != "Neither"),
    aes(color = hotspot),
    linewidth = 0.35
  ) +
  geom_sf(
    data = conus,
    fill = NA, color = "grey35", linewidth = 0.3
  ) +
  scale_color_manual(
    values = c(
      "GPP only" = "#0072B2",
      "ER only" = "#D55E00",
      "Both" = "#8A4F9E"
    ),
    name = "Metabolic hot spot"
  ) +
  coord_sf(
    crs = st_crs(map_crs),
    xlim = extent[c("xmin", "xmax")],
    ylim = extent[c("ymin", "ymax")],
    expand = FALSE,
    datum = NA
  ) +
  labs(
    title = "Metabolic hot spots across CONUS",
    subtitle = "Hot spots: top 10% of annual median GPP or ER within each ecoregion (12 valid months required)"
  ) +
  theme_void(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
    legend.position = "bottom"
  )

#figure_4

ggsave(
  "figures/figure_4_metabolic_hotspots_conus.png",
  figure_4,
  width = 11.25,
  height = 6,
  dpi = 300,
  bg = "white"
)
