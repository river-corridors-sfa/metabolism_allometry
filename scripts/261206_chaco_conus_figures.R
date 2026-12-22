# Chaco figure series. Run from the repository root:
# Rscript scripts/261206_chaco_conus_figures.R
# Add subsequent panels below the first map.
suppressPackageStartupMessages({
  library(sf)
  library(ggplot2)
  library(dplyr)
})

map_crs <- 5070L  # NAD83 / CONUS Albers
chaco_huc8 <- "14080106"

conus <- rnaturalearth::ne_states(
  country = "United States of America", returnclass = "sf"
) |>
  filter(!postal %in% c("AK", "HI", "PR")) |>
  st_transform(map_crs) |>
  summarise(geometry = st_union(geometry))
new_mexico <- rnaturalearth::ne_states(
  country = "United States of America", returnclass = "sf"
) |>
  filter(postal == "NM") |>
  st_transform(map_crs)
if (nrow(new_mexico) != 1L) stop("Expected exactly one New Mexico outline")

chaco <- st_read("data/processed/04c_huc08_boundaries.gpkg", quiet = TRUE) |>
  filter(as.character(huc8) == chaco_huc8) |>
  st_transform(map_crs)
if (nrow(chaco) != 1L) stop("Expected exactly one Chaco HUC8 boundary")

extent <- st_bbox(conus)
chaco_conus_map <- ggplot() +
  geom_sf(data = conus, fill = "#ECEEEE", color = "#AEB6BA", linewidth = 0.3) +
  geom_sf(data = new_mexico, fill = NA, color = "#AFB9BD", linewidth = 0.28) +
  geom_sf(data = chaco, fill = "#2779AC", color = "#175B83", linewidth = 0.35) +
  coord_sf(crs = st_crs(map_crs),
           xlim = extent[c("xmin", "xmax")],
           ylim = extent[c("ymin", "ymax")],
           expand = FALSE, datum = NA) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", color = NA),
        plot.margin = margin(8, 8, 8, 8))

ggsave("figures/figure_chaco_conus_locator.png", chaco_conus_map,
       width = 10, height = 6.5, dpi = 350, bg = "white")

# 2. July raw reach GPP within the Chaco HUC8 -------------------------------
# These are local reach rates, not upstream averages or cumulative fluxes.
river <- st_read(
  "data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp",
  quiet = TRUE
) |>
  mutate(comid = as.character(comid), huc = as.character(huc),
         nxt_dw = as.character(nxt_dw)) |>
  filter(huc == chaco_huc8) |>
  st_transform(map_crs)

rates <- readRDS("data/processed/03_filtered_no_uparea_monthly_metabolism.rds") |>
  as_tibble() |>
  filter(month == 7L, as.character(comid) %in% river$comid) |>
  transmute(comid = as.character(comid), gpp = as.numeric(gpp_g_o2_m2_d))
orders <- readRDS("data/processed/04c_no_uparea_comid_huc08_key.rds") |>
  as_tibble() |>
  filter(as.character(huc8) == chaco_huc8) |>
  transmute(comid = as.character(comid),
            stream_order = as.integer(stream_order),
            upstream_area = as.numeric(uparea_km2))
stopifnot(nrow(river) > 0L, nrow(rates) == nrow(river),
          !anyDuplicated(rates$comid), !anyDuplicated(orders$comid))
river <- river |>
  left_join(rates, by = "comid") |>
  left_join(orders, by = "comid")
stopifnot(all(is.finite(river$gpp)),
          all(is.finite(river$upstream_area)),
          all(!is.na(river$stream_order)))

# Pick a small headwater, an order-3 reach near the median order-3 area,
# and one reach immediately upstream of the largest reach.
headwater <- river |>
  filter(stream_order == 1L) |>
  arrange(upstream_area, comid) |>
  slice(1)
middle <- river |>
  filter(stream_order == 3L) |>
  mutate(area_distance = abs(log(upstream_area) - median(log(upstream_area)))) |>
  arrange(area_distance, comid) |>
  slice(1)
largest <- river |>
  arrange(desc(upstream_area), comid) |>
  slice(1)
upstream_of_largest <- river |>
  filter(nxt_dw == largest$comid) |>
  arrange(desc(upstream_area), comid) |>
  slice(1)
if (nrow(upstream_of_largest) != 1L)
  stop("Could not identify the reach immediately upstream of the largest reach")
labels <- bind_rows(headwater, middle, upstream_of_largest) |>
  mutate(number = as.character(seq_len(n()))) |>
  mutate(geometry = st_line_sample(geometry, sample = 0.5))
stopifnot(length(unique(c(headwater$comid, middle$comid,
                          upstream_of_largest$comid))) == 3L)

chaco_gpp_map <- ggplot() +
  geom_sf(data = chaco, fill = "#ECEEEE", color = "#7F8B91", linewidth = 0.55) +
  geom_sf(data = river, aes(color = gpp), linewidth = 0.85) +
  geom_sf(data = labels, shape = 21, fill = "white", color = "#1B303A",
          size = 4.7, stroke = 0.8) +
  geom_sf_text(data = labels, aes(label = number), color = "#1B303A",
               fontface = "bold", size = 3.1) +
  scale_color_viridis_c(name = expression("GPP (g O"[2]*" m"^-2*" d"^-1*")"),
                        option = "C", direction = -1, na.value = "#BFC8CA",
                        guide = guide_colorbar(direction = "horizontal",
                                               title.position = "top")) +
  coord_sf(crs = st_crs(map_crs), datum = NA, expand = FALSE) +
  theme_void(base_size = 12) +
  theme(legend.position = "bottom",
        plot.background = element_rect(fill = "white", color = NA),
        plot.margin = margin(12, 12, 12, 12))

ggsave("figures/figure_chaco_raw_gpp_reaches.png", chaco_gpp_map,
       width = 7.8, height = 7.2, dpi = 350, bg = "white")
message("Labeled reaches 1–3: ", paste(c(headwater$comid, middle$comid,
                                         upstream_of_largest$comid), collapse = ", "))

# 3–4. Routed upstream totals at each reach --------------------------------
# The saved transitive lookup includes each focal reach exactly once.
lookup <- readRDS("data/processed/merit_data/05_upstream_lookup.rds") |>
  as_tibble() |>
  transmute(downstream_comid = as.character(downstream_comid),
            upstream_comid = as.character(upstream_comid)) |>
  filter(downstream_comid %in% river$comid) |>
  distinct()
key <- readRDS("data/processed/04c_no_uparea_comid_huc08_key.rds") |>
  as_tibble() |>
  filter(as.character(huc8) == chaco_huc8) |>
  transmute(comid = as.character(comid),
            unitarea_km2 = as.numeric(unitarea_km2))
surface <- readr::read_csv(
  "data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv",
  col_select = c(COMID, lengthkm, merit_width),
  col_types = readr::cols(COMID = readr::col_character(),
                          .default = readr::col_double()),
  show_col_types = FALSE
) |>
  transmute(comid = COMID, surface_m2 = lengthkm * 1000 * merit_width) |>
  filter(comid %in% river$comid)
local <- key |>
  left_join(rates, by = "comid", relationship = "one-to-one") |>
  left_join(surface, by = "comid", relationship = "one-to-one")
stopifnot(nrow(local) == nrow(river), !anyDuplicated(local$comid),
          !anyDuplicated(lookup),
          all(lookup$upstream_comid %in% local$comid),
          all(is.finite(local$unitarea_km2) & local$unitarea_km2 > 0),
          all(is.finite(local$surface_m2) & local$surface_m2 > 0),
          all(is.finite(local$gpp) & local$gpp >= 0))

cumulative <- lookup |>
  left_join(local, by = c("upstream_comid" = "comid"),
            relationship = "many-to-one") |>
  group_by(downstream_comid) |>
  summarise(cumulative_gpp_flux = sum(gpp * surface_m2),
            cumulative_surface_m2 = sum(surface_m2),
            cumulative_area_km2 = sum(unitarea_km2),
            .groups = "drop")
stopifnot(nrow(cumulative) == nrow(river),
          all(cumulative$cumulative_surface_m2 > 0),
          all(cumulative$cumulative_area_km2 > 0))
river_cumulative <- river |>
  left_join(cumulative, by = c("comid" = "downstream_comid"),
            relationship = "one-to-one")

make_chaco_reach_map <- function(value, legend_title, log_breaks = NULL) {
  ggplot() +
    geom_sf(data = chaco, fill = "#ECEEEE", color = "#7F8B91", linewidth = 0.55) +
    geom_sf(data = river_cumulative, aes(color = .data[[value]]), linewidth = 0.85) +
    geom_sf(data = labels, shape = 21, fill = "white", color = "#1B303A",
            size = 4.7, stroke = 0.8) +
    geom_sf_text(data = labels, aes(label = number), color = "#1B303A",
                 fontface = "bold", size = 3.1) +
    scale_color_viridis_c(name = legend_title, option = "C", direction = -1,
                          trans = if (!is.null(log_breaks)) "log10" else "identity",
                          breaks = if (!is.null(log_breaks)) log_breaks else waiver(),
                          labels = if (!is.null(log_breaks))
                            scales::label_number(scale_cut = scales::cut_short_scale())
                          else waiver(),
                          guide = guide_colorbar(direction = "horizontal",
                                                 title.position = "top",
                                                 barwidth = grid::unit(5.3, "in"),
                                                 barheight = grid::unit(0.22, "in"))) +
    coord_sf(crs = st_crs(map_crs), datum = NA, expand = FALSE) +
    theme_void(base_size = 12) +
    theme(legend.position = "bottom",
          plot.background = element_rect(fill = "white", color = NA),
          plot.margin = margin(12, 12, 12, 12))
}

cumulative_gpp_map <- make_chaco_reach_map(
  "cumulative_gpp_flux",
  expression("Cumulative GPP flux (g O"[2]*" d"^-1*")"),
  log_breaks = c(1e3, 1e4, 1e5, 1e6, 1e7, 1e8)
)
ggsave("figures/figure_chaco_cumulative_gpp_area_normalized.png",
       cumulative_gpp_map, width = 7.8, height = 7.2, dpi = 350, bg = "white")

cumulative_area_map <- make_chaco_reach_map(
  "cumulative_area_km2", expression("Cumulative upstream area (km"^2*")"),
  log_breaks = c(10, 100, 1000, 10000)
)
ggsave("figures/figure_chaco_cumulative_upstream_area.png",
       cumulative_area_map, width = 7.8, height = 7.2, dpi = 350, bg = "white")

# 5. Cumulative GPP flux versus contributing watershed area -----------------
# Fit the allometric relationship in log10 space. The dashed reference has
# exponent 1 and passes through the geometric center of the observations;
# its intercept is arbitrary because the axes have different units.
scaling_data <- cumulative |>
  filter(cumulative_area_km2 > 0, cumulative_gpp_flux > 0)
gpp_fit <- lm(log10(cumulative_gpp_flux) ~ log10(cumulative_area_km2),
              data = scaling_data)
line_x <- 10^seq(log10(min(scaling_data$cumulative_area_km2)),
                 log10(max(scaling_data$cumulative_area_km2)),
                 length.out = 200)
anchor_x <- 10^mean(log10(scaling_data$cumulative_area_km2))
anchor_y <- 10^mean(log10(scaling_data$cumulative_gpp_flux))
scaling_lines <- tibble(
  cumulative_area_km2 = line_x,
  fitted_gpp = 10^predict(gpp_fit,
                           newdata = data.frame(cumulative_area_km2 = line_x)),
  slope_one_gpp = anchor_y * line_x / anchor_x
)
scaling_labels <- labels |>
  st_drop_geometry() |>
  select(number, comid) |>
  left_join(cumulative, by = c("comid" = "downstream_comid"),
            relationship = "one-to-one")
stopifnot(nrow(scaling_labels) == 3L,
          all(is.finite(scaling_labels$cumulative_area_km2)),
          all(is.finite(scaling_labels$cumulative_gpp_flux)))

chaco_gpp_scaling <- ggplot(scaling_data,
                            aes(cumulative_area_km2, cumulative_gpp_flux)) +
  geom_point(color = "#2779AC", size = 2.1, alpha = 0.75) +
  geom_line(data = scaling_lines, aes(y = fitted_gpp),
            color = "#175B83", linewidth = 1.05) +
  geom_line(data = scaling_lines, aes(y = slope_one_gpp),
            color = "black", linetype = "dashed", linewidth = 0.8) +
  geom_point(data = scaling_labels, shape = 21, fill = "white",
             color = "#1B303A", size = 5.2, stroke = 0.9) +
  geom_text(data = scaling_labels, aes(label = number), color = "#1B303A",
            fontface = "bold", size = 3.5) +
  scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(x = expression("Cumulative watershed area (km"^2*")"),
       y = expression("Cumulative GPP (g O"[2]*" d"^-1*")")) +
  theme_classic(base_size = 13) +
  theme(plot.margin = margin(12, 12, 12, 12))

ggsave("figures/figure_chaco_cumulative_gpp_vs_area.png",
       chaco_gpp_scaling, width = 5.85, height = 6.2, dpi = 350, bg = "white")
message("GPP scaling exponent: ", round(coef(gpp_fit)[2], 3))
