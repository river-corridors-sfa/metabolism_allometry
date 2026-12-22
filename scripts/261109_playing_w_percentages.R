

rm(list = ls())
source("scripts/00_setup.R")

# 1. Load data ---------------------------------------------------------------

flowlines <- read_sf("data/processed/merit_data/riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS.shp") %>%
  clean_names()

# 2. Inspect -----------------------------------------------------------------

glimpse(flowlines)

flowlines %>%
  st_drop_geometry() %>%
  summarise(
    n_catchments = n(),
    n_missing = sum(is.na(uparea)),
    min_area = min(uparea, na.rm = TRUE),
    median_area = median(uparea, na.rm = TRUE),
    max_area = max(uparea, na.rm = TRUE)
  )


# 3. Visualize ---------------------------------------------------------------

flowlines %>%
  st_drop_geometry() %>%
  filter(!is.na(uparea), uparea > 0) %>%
  ggplot(aes(x = uparea)) +
  geom_histogram(bins = 60) +
  scale_x_log10(labels = scales::label_comma()) +
  labs(
    x = "Upstream drainage area (km²)",
    y = "Number of catchments") +
  theme_bw()

area_breaks <- 10^seq(1, 7, by = 0.5)

flowlines <- flowlines %>%
  mutate(
    area_bin = cut(
      uparea,
      breaks = area_breaks,
      include.lowest = TRUE
    )
  )

flowlines %>%
  st_drop_geometry() %>%
  count(area_bin, .drop = FALSE)



# 4. Naches metabolic allocation --------------------------------------------

#target_huc <- "17030002"
target_huc <- "1703"
area_breaks <- 10^seq(1, 6.5, by = 0.5)

# Read retained Naches flowlines
naches <- read_sf(
  "data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"
) %>%
  clean_names() %>%
  #filter(huc == target_huc) %>%
  filter(str_starts(as.character(huc), target_huc)) %>% 
  st_drop_geometry() %>%
  transmute(
    comid = as.character(comid),
    drainage_km2 = uparea
  )

# Read stream surface area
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

# Read six-feature metabolism predictions
metabolism <- readRDS(
  "data/processed/03_filtered_no_uparea_monthly_metabolism.rds"
) %>%
  filter(month == 7) %>%
  transmute(
    comid = as.character(comid),
    gpp = gpp_g_o2_m2_d,
    er = er_g_o2_m2_d
  )

# Join and validate
naches <- naches %>%
  left_join(stream_area, by = "comid", relationship = "one-to-one") %>%
  left_join(metabolism, by = "comid", relationship = "one-to-one") %>%
  mutate(
    area_bin = cut(drainage_km2, area_breaks, include.lowest = TRUE),
    gpp = if_else(is.finite(gpp) & gpp >= 0, gpp, NA_real_),
    er = if_else(is.finite(er) & er >= 0, er, NA_real_)
  )

stopifnot(
  nrow(naches) > 0,
  !anyNA(naches$area_bin),
  all(is.finite(naches$stream_area_m2) & naches$stream_area_m2 > 0)
)

# 5. Calculate allocation and coverage --------------------------------------

allocation <- naches %>%
  group_by(area_bin, .drop = FALSE) %>%
  summarise(
    stream_area = sum(stream_area_m2),
    gpp_total = sum(gpp * stream_area_m2, na.rm = TRUE),
    er_total = sum(er * stream_area_m2, na.rm = TRUE),
    gpp_missing = sum(stream_area_m2[is.na(gpp)]),
    er_missing = sum(stream_area_m2[is.na(er)]),
    .groups = "drop"
  ) %>%
  mutate(
    area_pct = 100 * stream_area / sum(stream_area),
    gpp_pct = 100 * gpp_total / sum(gpp_total),
    er_pct = 100 * er_total / sum(er_total),
    gpp_missing_pct = if_else(stream_area > 0,
                              100 * gpp_missing / stream_area, NA_real_),
    er_missing_pct = if_else(stream_area > 0,
                             100 * er_missing / stream_area, NA_real_)
  )

# 6. Plot --------------------------------------------------------------------

p1 <- allocation %>%
  select(area_bin, area_pct, gpp_pct, er_pct) %>%
  pivot_longer(-area_bin, names_to = "variable", values_to = "percent") %>%
  mutate(variable = recode(variable,
                           area_pct = "Stream area",
                           gpp_pct = "GPP",
                           er_pct = "ER")) %>%
  ggplot(aes(area_bin, percent, fill = variable)) +
  geom_col(position = "dodge") +
  scale_fill_viridis_d() +
  labs(x = NULL, y = "Percentage of represented total", fill = NULL) +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "top"
  )

p2 <- allocation %>%
  select(area_bin, gpp_missing_pct, er_missing_pct) %>%
  pivot_longer(-area_bin, names_to = "variable", values_to = "percent") %>%
  mutate(variable = recode(variable,
                           gpp_missing_pct = "GPP missing",
                           er_missing_pct = "ER missing")) %>%
  ggplot(aes(area_bin, percent, fill = variable)) +
  geom_col(position = "dodge") +
  scale_fill_viridis_d() +
  scale_y_continuous(limits = c(0, 100)) +
  labs(
    x = "Upstream drainage area (km²)",
    y = "Stream area without valid predictions (%)",
    fill = NULL
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "top"
  )

cowplot::plot_grid(p1, p2, ncol = 1, align = "v",
                   rel_heights = c(1, 0.8))



# 7. Metabolic enrichment across CONUS HUC2s ---------------------------------

# Read full filtered network (not just the previously selected watershed)
huc2_flowlines <- read_sf(
  "data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"
) %>%
  clean_names() %>%
  st_drop_geometry() %>%
  transmute(
    comid = as.character(comid),
    huc2 = str_sub(as.character(huc), 1, 2),
    drainage_km2 = uparea
  ) %>%
  filter(!is.na(huc2), str_detect(huc2, "^[0-9]{2}$"))

# Stream surface area (m2)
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

# Six-component predictions (July)
metabolism <- readRDS(
  "data/processed/03_filtered_no_uparea_monthly_metabolism.rds"
) %>%
  filter(month == 7) %>%
  transmute(
    comid = as.character(comid),
    gpp = gpp_g_o2_m2_d,
    er = er_g_o2_m2_d
  )

# Join and bin
huc2_data <- huc2_flowlines %>%
  left_join(stream_area, by = "comid", relationship = "one-to-one") %>%
  left_join(metabolism, by = "comid", relationship = "one-to-one") %>%
  mutate(
    area_bin = cut(drainage_km2, area_breaks, include.lowest = TRUE),
    gpp = if_else(is.finite(gpp) & gpp >= 0, gpp, NA_real_),
    er = if_else(is.finite(er) & er >= 0, er, NA_real_)
  )

stopifnot(
  !anyDuplicated(huc2_data$comid),
  !anyNA(huc2_data$area_bin),
  all(is.finite(huc2_data$stream_area_m2) &
        huc2_data$stream_area_m2 > 0)
)

# 8. Calculate HUC2 metabolic allocation -------------------------------------

huc2_allocation <- huc2_data %>%
  filter(!is.na(gpp), !is.na(er)) %>%
  group_by(huc2, area_bin, .drop = FALSE) %>%
  summarise(
    stream_area = sum(stream_area_m2),
    gpp_total = sum(gpp * stream_area_m2, na.rm = TRUE),
    er_total = sum(er * stream_area_m2, na.rm = TRUE),
    n_gpp_valid = sum(!is.na(gpp)),
    n_er_valid = sum(!is.na(er)),
    .groups = "drop"
  ) %>%
  group_by(huc2) %>%
  mutate(
    area_pct = 100 * stream_area / sum(stream_area),
    gpp_pct = if_else(
      stream_area > 0 & n_gpp_valid > 0 & sum(gpp_total) > 0,
      100 * gpp_total / sum(gpp_total), NA_real_
    ),
    er_pct = if_else(
      stream_area > 0 & n_er_valid > 0 & sum(er_total) > 0,
      100 * er_total / sum(er_total), NA_real_
    )
  ) %>%
  ungroup()

# 9. Rock Chalk: metabolic enrichment heatmap --------------------------------

plot_b <- huc2_allocation %>%
  select(huc2, area_bin, area_pct, gpp_pct, er_pct) %>%
  pivot_longer(c(gpp_pct, er_pct),
               names_to = "process", values_to = "percent") %>%
  mutate(
    process = recode(process, gpp_pct = "GPP", er_pct = "ER"),
    enrichment = if_else(
      area_pct > 0 & !is.na(percent),
      percent / area_pct,
      NA_real_
    ),
    log_enrichment = if_else(
      enrichment > 0, log2(enrichment), NA_real_
    )
  ) %>%
  filter(!is.na(log_enrichment)) %>%
  ggplot(aes(area_bin, huc2, fill = log_enrichment)) +
  geom_tile(color = "white", linewidth = 0.3) +
  facet_wrap(~process, ncol = 2) +
  scale_fill_gradientn(
    colours = c("#003BFF", "lightblue", "#FFE600", "orange", "#FF0033"),
    values = scales::rescale(c(-2, -0.08, 0, 0.08, 2)),
    limits = c(-2, 2),
    oob = scales::squish,
    name = "Metabolic enrichment",
    breaks = c(-2, -1, 0, 1, 2),
    labels = c("0.25×", "0.5×", "1×", "2×", "4×"),
    na.value = "grey85"
  ) +
  labs(
    x = "Upstream drainage area (km²)",
    y = "HUC2"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  )

plot_b

ggsave(
  "figures/huc2_metabolic_enrichment_heatmaps.png",
  plot_b, width = 14, height = 8, dpi = 300
)


# 10. Map metabolism and enrichment -------------------------------------------

# Settings
target_bin <- levels(huc2_data$area_bin)[5]  # Change bin as needed

# Read spatial network
network <- read_sf(
  "data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"
) %>%
  clean_names() %>%
  mutate(
    comid = as.character(comid),
    huc2 = str_sub(as.character(huc), 1, 2)
  ) %>%
  left_join(
    huc2_data %>% select(comid, gpp, er),
    by = "comid"
  )

# HUC2 boundaries (download once via tigris)
huc2_sf <- nhdplusTools::get_huc(
  AOI = sf::st_as_sfc(sf::st_bbox(network)),
  type = "huc02") %>%
  st_transform(st_crs(network)) %>%
  mutate(huc2 = as.character(huc2)) %>%
  filter(huc2 %in% unique(network$huc2))


# Enrichment values for selected bin
enrichment_sf <- huc2_allocation %>%
  filter(area_bin == target_bin) %>%
  select(huc2, gpp_pct, er_pct, area_pct) %>%
  mutate(
    GPP = gpp_pct / area_pct,
    ER = er_pct / area_pct
  ) %>%
  select(huc2, GPP, ER) %>%
  pivot_longer(c(GPP, ER), names_to = "process",
               values_to = "enrichment") %>%
  left_join(huc2_sf, ., by = "huc2") %>%
  st_as_sf()

# Top row: reach-level metabolism
rates <- network %>%
  select(gpp, er) %>%
  pivot_longer(c(gpp, er),
               names_to = "process", values_to = "rate") %>%
  mutate(process = toupper(process))

p_rates <- ggplot() +
  geom_sf(data = rates, aes(color = rate), linewidth = 0.2) +
  geom_sf(data = huc2_sf, fill = NA, color = "grey30",
          linewidth = 0.25) +
  facet_wrap(~process, nrow = 1) +
  scale_color_viridis_c(
    trans = "sqrt",
    na.value = "grey90",
    name = "g O₂ m⁻² d⁻¹"
  ) +
  coord_sf(datum = NA) +
  theme_void()

# Bottom row: HUC2 enrichment
p_enrichment <- ggplot(enrichment_sf) +
  geom_sf(aes(fill = log2(enrichment)),
          color = "grey30", linewidth = 0.25) +
  facet_wrap(~process, nrow = 1) +
  scale_fill_gradientn(
    colours = c("#003BFF", "lightblue", "#FFE600",
                "orange", "#FF0033"),
    values = scales::rescale(c(-2, -0.08, 0, 0.08, 2)),
    limits = c(-2, 2),
    oob = scales::squish,
    breaks = -2:2,
    labels = c("0.25×", "0.5×", "1×", "2×", "4×"),
    na.value = "grey90",
    name = "Metabolic enrichment"
  ) +
  coord_sf(datum = NA) +
  theme_void()

# Combine
plot_c <- cowplot::plot_grid(
  p_rates, p_enrichment,
  ncol = 1, align = "v"
)

plot_c

ggsave(
  "figures/huc2_metabolism_enrichment_maps.png",
  plot_c, width = 14, height = 10, dpi = 300
)

 
