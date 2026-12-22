
# HUC8 upstream metabolism completeness: GPP and ER
# Separate maps; <10% missing upstream area qualifies

# 0. Setup ------------------------------------------------------------------

rm(list = ls())
source("scripts/00_setup.R")

pacman::p_load(igraph)

missing_threshold <- 10
dir.create("figures", showWarnings = FALSE)

dir_merit <- "data/processed/merit_data"


# 1. Read the full MERIT network --------------------------------------------
# Important: use unfiltered CONUS data so reaches lacking predictions remain
# in the upstream network and count as missing metabolism.

flowlines <- read_sf(
  file.path(dir_merit, "riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS.shp")
) %>%
  clean_names() %>%
  st_drop_geometry() %>%
  transmute(
    comid = as.character(comid),
    nxt_dw = as.character(nxt_dw),
    uparea = as.numeric(uparea)
  )

catchments <- read_sf(
  file.path(dir_merit, "cat_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS.shp")
) %>%
  clean_names() %>%
  st_transform(5070) %>%
  mutate(
    comid = as.character(comid),
    area_km2 = as.numeric(st_area(geometry)) / 1e6
  ) %>%
  st_drop_geometry() %>%
  group_by(comid) %>%
  summarise(area_km2 = sum(area_km2), .groups = "drop")

# Existing HUC assignments, used only to identify candidate HUC8 outlets
huc_lookup <- read_sf(
  file.path(
    dir_merit,
    "03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"
  )
) %>%
  clean_names() %>%
  st_drop_geometry() %>%
  transmute(
    comid = as.character(comid),
    huc = str_pad(as.character(huc), 8, pad = "0")
  )

stopifnot(
  !anyDuplicated(flowlines$comid),
  !anyDuplicated(catchments$comid),
  !anyDuplicated(huc_lookup$comid)
)


# 2. Identify valid predictions ---------------------------------------------

metabolism <- readRDS(
  "data/processed/03_filtered_no_uparea_monthly_metabolism.rds"
) %>%
  mutate(comid = as.character(comid)) %>%
  group_by(comid) %>%
  summarise(
    GPP_valid = n() == 12 &&
      n_distinct(month) == 12 &&
      all(month %in% 1:12) &&
      all(is.finite(gpp_g_o2_m2_d) & gpp_g_o2_m2_d > 0),
    ER_valid = n() == 12 &&
      n_distinct(month) == 12 &&
      all(month %in% 1:12) &&
      all(is.finite(er_g_o2_m2_d) & er_g_o2_m2_d > 0),
    .groups = "drop"
  )

stopifnot(!anyDuplicated(metabolism$comid))


# 3. Assemble network nodes -------------------------------------------------

network <- flowlines %>%
  left_join(catchments, by = "comid", relationship = "one-to-one") %>%
  left_join(metabolism, by = "comid", relationship = "one-to-one") %>%
  left_join(huc_lookup, by = "comid", relationship = "one-to-one") %>%
  mutate(
    area_km2 = coalesce(area_km2, 0),
    GPP_valid = coalesce(GPP_valid, FALSE),
    ER_valid = coalesce(ER_valid, FALSE)
  )

# Find downstream reaches within the available network.
downstream <- match(network$nxt_dw, network$comid)

edges <- tibble(
  from = network$comid[!is.na(downstream)],
  to = network$comid[downstream[!is.na(downstream)]]
)

graph <- graph_from_data_frame(
  edges,
  directed = TRUE,
  vertices = tibble(name = network$comid)
)

stopifnot(is_dag(graph))

# Upstream reaches must be processed before downstream reaches.
order <- as.integer(topo_sort(graph, mode = "out"))


# 4. Accumulate contributing area downstream --------------------------------
# Each reach contributes its local catchment area to every downstream reach.
# Missing predictions contribute to total area, but not valid area.

total_area <- network$area_km2
gpp_area <- if_else(network$GPP_valid, network$area_km2, 0)
er_area <- if_else(network$ER_valid, network$area_km2, 0)

for (i in order) {
  j <- downstream[i]
  
  if (!is.na(j)) {
    total_area[j] <- total_area[j] + total_area[i]
    gpp_area[j] <- gpp_area[j] + gpp_area[i]
    er_area[j] <- er_area[j] + er_area[i]
  }
}

network <- network %>%
  mutate(
    upstream_area_km2 = total_area,
    gpp_valid_km2 = gpp_area,
    er_valid_km2 = er_area,
    # Use the larger area to account conservatively for upstream regions
    # absent from the cropped MERIT network.
    reference_area_km2 = pmax(
      upstream_area_km2,
      coalesce(uparea, 0)
    )
  )

rm(graph, edges, order, total_area, gpp_area, er_area)


# 5. Select the principal outlet of each HUC8 -------------------------------
# Candidate outlets are reaches whose downstream neighbor lies outside
# the HUC8 (or outside our retained network).
# Choose the candidate with the largest contributing watershed.

network <- network %>%
  mutate(downstream_huc = huc[downstream])

outlets <- network %>%
  filter(
    !is.na(huc),
    is.na(downstream_huc) | downstream_huc != huc,
    reference_area_km2 > 0
  ) %>%
  group_by(huc) %>%
  slice_max(reference_area_km2, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(
    huc,
    outlet_comid = comid,
    upstream_km2 = reference_area_km2,
    GPP = 100 * (1 - gpp_valid_km2 / reference_area_km2),
    ER = 100 * (1 - er_valid_km2 / reference_area_km2)
  )

stopifnot(
  !anyDuplicated(outlets$huc),
  all(between(outlets$GPP, 0, 100)),
  all(between(outlets$ER, 0, 100))
)


# 6. Prepare maps ------------------------------------------------------------

hucs <- read_sf(
  "data/processed/04c_huc08_boundaries.gpkg"
) %>%
  mutate(huc = str_pad(as.character(huc8), 8, pad = "0")) %>%
  select(huc) %>%
  st_transform(5070) %>%
  left_join(outlets, by = "huc", relationship = "one-to-one")

conus <- rnaturalearth::ne_states(
  country = "United States of America",
  returnclass = "sf"
) %>%
  clean_names() %>%
  filter(!postal %in% c("AK", "HI", "PR")) %>%
  summarise(geometry = st_union(geometry)) %>%
  st_transform(5070)

extent <- st_bbox(conus)

map_data <- hucs %>%
  pivot_longer(
    cols = c(GPP, ER),
    names_to = "process",
    values_to = "metabolism_missing"
  ) %>%
  mutate(
    missing_plot = if_else(
      metabolism_missing < missing_threshold,
      metabolism_missing,
      NA_real_
    ),
    process = factor(process, levels = c("GPP", "ER"))
  )


# 7. Summary ----------------------------------------------------------------

map_data %>%
  st_drop_geometry() %>%
  group_by(process) %>%
  summarise(
    n_huc8 = n(),
    n_eligible = sum(!is.na(missing_plot)),
    pct_eligible = 100 * n_eligible / n_huc8,
    .groups = "drop"
  ) %>%
  print()


# 8. Two CONUS maps ----------------------------------------------------------

figure_coverage <- ggplot() +
  geom_sf(
    data = map_data,
    aes(fill = missing_plot),
    color = "white",
    linewidth = 0.05
  ) +
  geom_sf(
    data = conus,
    fill = NA,
    color = "grey35",
    linewidth = 0.3
  ) +
  facet_wrap(~process, ncol = 1) +
  scale_fill_viridis_c(
    direction = -1,
    limits = c(0, missing_threshold),
    breaks = seq(0, 10, 2),
    na.value = "grey85",
    name = "Metabolism missing (%)"
  ) +
  coord_sf(
    xlim = extent[c("xmin", "xmax")],
    ylim = extent[c("ymin", "ymax")],
    expand = FALSE,
    datum = NA
  ) +
  labs(
    title = "Upstream metabolism completeness",
    caption = paste0(
      "Colored: <10% of upstream watershed area missing valid metabolism. ",
      "Gray: ≥10% missing or unavailable.\n",
      "Valid metabolism requires positive predictions in all 12 months. ",
      "HUC8s classified by their principal outlet."
    )
  ) +
  theme_void(base_size = 11) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold", size = 13),
    plot.title = element_text(face = "bold"),
    plot.caption = element_text(hjust = 0)
  )

figure_coverage

ggsave(
  "figures/huc8_upstream_metabolism_coverage.png",
  figure_coverage,
  width = 11.25,
  height = 10,
  dpi = 300,
  bg = "white"
)
