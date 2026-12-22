
# Figure 3: Cumulative metabolism across stream sizes

# 0. Setup ------------------------------------------------------------------

rm(list = ls())
source("scripts/00_setup.R")

dir.create("figures", showWarnings = FALSE)

# month_selected <- 7
area_breaks <- 10^seq(1, 6.5, by = 0.5)


# 1. Read data ---------------------------------------------------------------

flowlines <- read_sf(
  "data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"
) %>%
  clean_names() %>%
  st_drop_geometry() %>%
  transmute(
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
  mutate(
    across(c(gpp_g_o2_m2_d, er_g_o2_m2_d),
           ~ if_else(is.finite(.x) & .x >= 0, .x, NA_real_))
  ) %>%
  group_by(comid) %>%
  summarise(
    GPP = if (all(is.na(gpp_g_o2_m2_d))) NA_real_
    else median(gpp_g_o2_m2_d, na.rm = TRUE),
    ER = if (all(is.na(er_g_o2_m2_d))) NA_real_
    else median(er_g_o2_m2_d, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(comid = as.character(comid))

stopifnot(
  !anyDuplicated(flowlines$comid),
  !anyDuplicated(ecoregions$huc),
  !anyDuplicated(stream_area$comid),
  !anyDuplicated(metabolism$comid)
)


# 2. Assemble reach-level metabolism -----------------------------------------

reaches <- flowlines %>%
  left_join(ecoregions, by = "huc", relationship = "many-to-one") %>%
  left_join(stream_area, by = "comid", relationship = "one-to-one") %>%
  left_join(metabolism, by = "comid", relationship = "one-to-one") %>%
  mutate(
    area_bin = cut(drainage_km2, area_breaks, include.lowest = TRUE),
    bin_upper = area_breaks[as.integer(area_bin) + 1]
  ) %>%
  filter(
    !is.na(l1_ecoregion),
    !is.na(area_bin),
    is.finite(stream_area_m2),
    stream_area_m2 > 0,
    !is.na(GPP),
    !is.na(ER)
  )


# 3. Calculate cumulative contributions --------------------------------------

allocation <- reaches %>%
  group_by(l1_ecoregion, bin_upper) %>%
  summarise(
    stream_area = sum(stream_area_m2),
    GPP = sum(GPP * stream_area_m2),
    ER = sum(ER * stream_area_m2),
    .groups = "drop"
  ) %>%
  group_by(l1_ecoregion) %>%
  arrange(bin_upper, .by_group = TRUE) %>%
  mutate(
    across(c(stream_area, GPP, ER),
           ~ 100 * cumsum(.x) / sum(.x))
  ) %>%
  ungroup() %>%
  pivot_longer(
    c(stream_area, GPP, ER),
    names_to = "process",
    values_to = "cumulative_pct"
  ) %>%
  mutate(
    process = recode(process, stream_area = "Stream area"),
    process = factor(process, levels = c("ER", "GPP", "Stream area"))
  )


# 4. Plot --------------------------------------------------------------------

figure_3 <- ggplot(
  allocation,
  aes(x = bin_upper, y = cumulative_pct,
      color = process, linetype = process)
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.3) +
  facet_wrap(~l1_ecoregion, ncol = 2) +
  scale_x_log10(
    breaks = 10^(1:6),
    labels = scales::label_comma()
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 25),
    labels = scales::label_percent(scale = 1)
  ) +
  scale_color_manual(
    values = c(
      ER = "#D55E00",
      GPP = "#0072B2",
      "Stream area" = "grey40"
    )
  ) +
  scale_linetype_manual(
    values = c(
      ER = "solid",
      GPP = "solid",
      "Stream area" = "dashed"
    )
  ) +
  labs(
    x = "Upstream drainage area (km²)",
    y = "Cumulative contribution (%)",
    color = NULL,
    linetype = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

figure_3

ggsave(
  "figures/figure_3_cumulative_metabolism_by_ecoregion.png",
  figure_3,
  width = 9,
  height = 12,
  dpi = 300,
  bg = "white"
)



# 5. Summarize accumulation using A50 ----------------------------------------

a50 <- allocation %>%
  arrange(l1_ecoregion, process, bin_upper) %>%
  group_by(l1_ecoregion, process) %>%
  summarise(
    a50 = approx(
      x = c(0, cumulative_pct),
      y = c(min(bin_upper) / 10, bin_upper),
      xout = 50
    )$y,
    .groups = "drop"
  ) %>%
  pivot_wider(names_from = process, values_from = a50) %>%
  pivot_longer(c(ER, GPP, `Stream area`),
               names_to = "process", values_to = "a50") %>%
  mutate(
    l1_ecoregion = forcats::fct_reorder(l1_ecoregion, a50),
    process = factor(process, levels = c("ER", "GPP", "Stream area"))
  )

figure_3b <- ggplot(
  a50,
  aes(x = a50, y = l1_ecoregion, color = process)
) +
  geom_line(
    aes(group = l1_ecoregion),
    color = "grey75",
    linewidth = 0.7
  ) +
  geom_point(size = 3) +
  scale_x_log10(labels = scales::label_comma()) +
  scale_color_manual(
    values = c(
      ER = "#D55E00",
      GPP = "#0072B2",
      "Stream area" = "grey40"
    )
  ) +
  labs(
    x = "Drainage area at 50% cumulative contribution (km²)",
    y = NULL,
    color = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank()
  )

figure_3b

ggsave(
  "figures/figure_3b_metabolic_a50.png",
  figure_3b,
  width = 9,
  height = 6,
  dpi = 300,
  bg = "white"
)


# 6. Cumulative metabolism relative to stream area --------------------------

deviation <- allocation %>%
  select(l1_ecoregion, bin_upper, process, cumulative_pct) %>%
  pivot_wider(names_from = process, values_from = cumulative_pct) %>%
  pivot_longer(c(ER, GPP),
               names_to = "process", values_to = "metabolism_pct") %>%
  mutate(
    deviation = metabolism_pct - `Stream area`,
    process = factor(process, levels = c("ER", "GPP"))
  )

figure_3c <- ggplot(
  deviation,
  aes(x = bin_upper, y = deviation, color = process)
) +
  geom_hline(yintercept = 0, color = "grey40", linetype = "dashed") +
  geom_line(linewidth = 1) +
  geom_point(size = 1.3) +
  facet_wrap(~l1_ecoregion, ncol = 2) +
  scale_x_log10(
    breaks = 10^(1:6),
    labels = scales::label_comma()
  ) +
  scale_color_manual(
    values = c(ER = "#D55E00", GPP = "#0072B2")
  ) +
  labs(
    x = "Upstream drainage area (km²)",
    y = "Cumulative metabolism minus stream area (percentage points)",
    color = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

figure_3c

ggsave(
  "figures/figure_3c_cumulative_metabolic_deviation.png",
  figure_3c,
  width = 11.25,
  height = 10,
  dpi = 300,
  bg = "white"
)


  figure_3c <- ggplot(
    deviation,
    aes(x = bin_upper, y = deviation,
        color = l1_ecoregion, group = l1_ecoregion)
  ) +
    geom_hline(yintercept = 0, color = "grey40", linetype = "dashed") +
    annotate("text", x = 100, y = 15,
             label = "More metabolism in smaller streams",
             size = 3.5, hjust = 0) +
    annotate("text", x = 100, y = -15,
             label = "More metabolism in larger streams",
             size = 3.5, hjust = 0) +
    geom_line(linewidth = 1) +
    geom_point(size = 1.3) +
    facet_wrap(~process, ncol = 1) +
    scale_x_log10(
      breaks = 10^(1:6),
      labels = scales::label_comma()
    ) +
    scale_color_viridis_d(name = "Level I ecoregion") +
    labs(
      x = "Upstream drainage area (km²)",
      y = "Cumulative metabolism minus stream area (percentage points)"
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "right",
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold")
    )
  
  figure_3c

ggsave(
  "figures/figure_3c_cumulative_metabolic_deviation_by_process.png",
  figure_3c,
  width = 11.25,
  height = 7,
  dpi = 300,
  bg = "white"
)
