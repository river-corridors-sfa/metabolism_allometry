# Complete HUC8: from local reach fluxes to upstream, surface-weighted rates.
# Run from repository root: Rscript scripts/261120_fig3_complete_huc8_network_bridge.R
library(tidyverse)
library(sf)
library(patchwork)

key_all <- readRDS("data/processed/04c_no_uparea_comid_huc08_key.rds") |>
  as_tibble() |>
  transmute(comid = as.character(comid), huc8 = as.character(huc8),
            huc8_name, local_area_km2 = unitarea_km2, merit_area_km2 = uparea_km2)
rates_all <- readRDS("data/processed/03_filtered_no_uparea_monthly_metabolism.rds") |>
  as_tibble() |> filter(month == 7L) |>
  transmute(comid = as.character(comid), ER = er_g_o2_m2_d,
            GPP = gpp_g_o2_m2_d)
surface_all <- read_csv("data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv",
                        col_select = c(COMID, lengthkm, merit_width),
                        col_types = cols(COMID = col_character(), .default = col_double()),
                        show_col_types = FALSE) |>
  transmute(comid = COMID, surface_m2 = lengthkm * 1000 * merit_width)
edges <- readRDS("data/processed/merit_data/05_edges_downstream.rds") |>
  as_tibble() |>
  transmute(from_comid = as.character(from_comid),
            to_comid = as.character(to_comid)) |>
  left_join(key_all |> select(from_comid = comid, from_huc = huc8),
            by = "from_comid") |>
  left_join(key_all |> select(to_comid = comid, to_huc = huc8),
            by = "to_comid")
stopifnot(!anyDuplicated(key_all$comid), !anyDuplicated(rates_all$comid),
          !anyDuplicated(surface_all$comid), !anyDuplicated(edges$from_comid))
coverage <- key_all |>
  left_join(rates_all, by = "comid", relationship = "one-to-one") |>
  left_join(surface_all, by = "comid", relationship = "one-to-one") |>
  mutate(valid = is.finite(ER) & ER >= 0 & is.finite(GPP) & GPP >= 0 &
           is.finite(surface_m2) & surface_m2 > 0) |>
  group_by(huc8, huc8_name) |>
  summarise(n_reaches = n(), n_valid = sum(valid),
            max_merit_area_km2 = max(merit_area_km2, na.rm = TRUE),
            .groups = "drop")
external <- edges |> filter(from_huc != to_huc, !is.na(to_huc)) |>
  count(to_huc, name = "external_in")
outlets_by_huc <- key_all |>
  select(comid, huc8) |>
  left_join(edges |> select(from_comid, to_huc),
            by = c("comid" = "from_comid")) |>
  group_by(huc8) |>
  summarise(n_outlets = sum(is.na(to_huc) | to_huc != huc8), .groups = "drop")
candidates <- coverage |>
  filter(n_reaches == n_valid) |>
  left_join(external, by = c("huc8" = "to_huc")) |>
  left_join(outlets_by_huc, by = "huc8") |>
  mutate(external_in = replace_na(external_in, 0L)) |>
  filter(external_in == 0, n_outlets == 1) |>
  arrange(desc(n_reaches), desc(max_merit_area_km2))
if (nrow(candidates) == 0) stop("No complete, single-outlet HUC8 exists.")
huc <- candidates$huc8[1]
huc_name <- candidates$huc8_name[1]
key <- key_all |> filter(huc8 == huc) |>
  select(comid, local_area_km2)
rates <- rates_all |> filter(comid %in% key$comid)
surface <- surface_all |> filter(comid %in% key$comid)
lookup <- readRDS("data/processed/merit_data/05_upstream_lookup.rds") |>
  as_tibble() |>
  filter(downstream_comid %in% key$comid) |>
  distinct(downstream_comid, upstream_comid)
stopifnot(!anyDuplicated(lookup), all(lookup$upstream_comid %in% key$comid),
          all(key$comid %in% lookup$downstream_comid))
stopifnot(all(key$comid %in% lookup$upstream_comid),
          all(key$comid %in% lookup$downstream_comid[
            lookup$downstream_comid == lookup$upstream_comid]))

local <- key |>
  left_join(rates, by = "comid", relationship = "one-to-one") |>
  left_join(surface, by = "comid", relationship = "one-to-one") |>
  mutate(valid = is.finite(ER) & ER >= 0 & is.finite(GPP) & GPP >= 0 &
           is.finite(surface_m2) & surface_m2 > 0,
         surface_mapped = if_else(is.finite(surface_m2) & surface_m2 > 0,
                                  surface_m2, 0),
         ER_flux = if_else(valid, ER * surface_m2, 0),
         GPP_flux = if_else(valid, GPP * surface_m2, 0),
         surface_valid = if_else(valid, surface_m2, 0))
# Zero here is only an aggregation device; invalid reaches remain invalid
# and are counted in the coverage denominator, never imputed as zero rates.
network_all <- lookup |>
  left_join(local, by = c("upstream_comid" = "comid"),
            relationship = "many-to-one") |>
  group_by(downstream_comid) |>
  summarise(n_upstream = n(), n_valid = sum(valid),
            watershed_km2 = sum(local_area_km2),
            covered_watershed_km2 = sum(local_area_km2[valid]),
            surface_m2 = sum(surface_valid),
            mapped_surface_m2 = sum(surface_mapped),
            ER_flux = sum(ER_flux), GPP_flux = sum(GPP_flux),
            .groups = "drop") |>
  mutate(coverage_pct = 100 * covered_watershed_km2 / watershed_km2,
         surface_coverage_pct = 100 * surface_m2 / mapped_surface_m2,
         complete = n_valid == n_upstream,
         ER_mean = ER_flux / surface_m2,
         GPP_mean = GPP_flux / surface_m2)
network <- network_all |>
  filter(complete, is.finite(ER_mean), is.finite(GPP_mean), surface_m2 > 0)
stopifnot(nrow(network_all) == nrow(key),
          nrow(network) == nrow(key),
          all(abs(network$coverage_pct - 100) < 1e-8),
          all(abs(network$surface_coverage_pct - 100) < 1e-8),
          all(network$coverage_pct <= 100 + 1e-8),
          all(network$surface_coverage_pct <= 100 + 1e-8),
          all(network$complete == (network$n_upstream == network$n_valid)))
for (id in network$downstream_comid) {
  ids <- lookup$upstream_comid[lookup$downstream_comid == id]
  observed <- local |> filter(comid %in% ids, valid)
  row <- network |> filter(downstream_comid == id)
  stopifnot(isTRUE(all.equal(row$ER_mean,
                             weighted.mean(observed$ER, observed$surface_m2))),
            isTRUE(all.equal(row$GPP_mean,
                             weighted.mean(observed$GPP, observed$surface_m2))),
            row$n_upstream == length(ids))
}

# Select one path with two sub-100 km2 outlets, then space eight outlets
# as evenly as the routed network permits on the log10 watershed-area scale.
top <- network |> slice_max(watershed_km2, n = 1, with_ties = FALSE)
ancestors_top <- lookup |>
  filter(downstream_comid == top$downstream_comid) |> pull(upstream_comid)
headwaters <- network |> filter(n_upstream == 1, downstream_comid %in% ancestors_top)
path_scores <- lookup |>
  filter(upstream_comid %in% headwaters$downstream_comid) |>
  left_join(network |> select(downstream_comid, watershed_km2),
            by = "downstream_comid") |>
  group_by(upstream_comid) |>
  summarise(n_path = n(), n_below_100 = sum(watershed_km2 < 100),
            max_log_gap = max(diff(sort(log10(watershed_km2)))),
            min_area = min(watershed_km2), .groups = "drop") |>
  filter(n_path >= 8, n_below_100 >= 2) |>
  arrange(max_log_gap, desc(n_path), min_area, upstream_comid)
if (nrow(path_scores) == 0)
  stop("No routed source-to-outlet path has two networks below 100 km2.")
source_id <- path_scores$upstream_comid[1]
path <- network |>
  filter(downstream_comid %in%
           (lookup |> filter(upstream_comid == source_id) |>
              pull(downstream_comid))) |>
  arrange(watershed_km2)
stopifnot(nrow(path) >= 8, tail(path$downstream_comid, 1) == top$downstream_comid)
low <- which(path$watershed_km2 < 100)
stopifnot(length(low) >= 2)
choices <- combn(seq.int(low[2] + 1L, nrow(path) - 1L), 5L, simplify = FALSE)
target_gap <- diff(range(log10(path$watershed_km2))) / 7
score <- vapply(choices, function(inner) {
  ids <- c(low[1:2], inner, nrow(path))
  sum((diff(log10(path$watershed_km2[ids])) - target_gap)^2)
}, numeric(1))
chosen <- c(low[1:2], choices[[which.min(score)]], nrow(path))
stopifnot(length(chosen) == 8, length(unique(chosen)) == 8)
selected <- path[chosen, ] |>
  mutate(label = as.character(1:8))
for (i in 1:7) {
  smaller <- lookup |> filter(downstream_comid == selected$downstream_comid[i]) |>
    pull(upstream_comid)
  larger <- lookup |> filter(downstream_comid == selected$downstream_comid[i + 1]) |>
    pull(upstream_comid)
  stopifnot(all(smaller %in% larger))
}

river_all <- st_read(
  "data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp",
  quiet = TRUE) |>
  mutate(comid = as.character(comid), nxt_dw = as.character(nxt_dw))
external_in <- river_all |>
  st_drop_geometry() |>
  filter(!(comid %in% key$comid), nxt_dw %in% key$comid)
stopifnot(nrow(external_in) == 0L,
          nrow(river_all |> st_drop_geometry() |>
                 filter(comid %in% key$comid,
                        !(nxt_dw %in% key$comid))) == 1L)
river <- river_all |>
  filter(comid %in% key$comid) |>
  select(comid) |> st_transform(5070)
boundary <- st_read("data/processed/04c_huc08_boundaries.gpkg", quiet = TRUE) |>
  filter(as.character(huc8) == huc) |> st_transform(5070)
stopifnot(nrow(river) == nrow(key), nrow(boundary) == 1)
membership <- lookup |>
  inner_join(selected |> select(downstream_comid, label), by = "downstream_comid",
             relationship = "many-to-one") |>
  group_by(upstream_comid) |>
  summarise(network = min(as.integer(label)), .groups = "drop")
river <- river |>
  left_join(membership, by = c("comid" = "upstream_comid")) |>
  mutate(network = factor(replace_na(as.character(network), "Outside 8"),
                          levels = c("Outside 8", as.character(8:1))))
outlets <- river |>
  filter(comid %in% selected$downstream_comid) |>
  left_join(selected |> select(comid = downstream_comid, label), by = "comid") |>
  mutate(geometry = st_line_sample(geometry, sample = 1))
map <- ggplot() +
  geom_sf(data = boundary, fill = "#F7F8F7", color = "#B8C1C6", linewidth = .5) +
  geom_sf(data = river, aes(color = network), linewidth = 1.2,
          show.legend = FALSE) +
  geom_sf(data = outlets, color = "#202F3A", fill = "white",
          shape = 21, size = 5, stroke = .8) +
  geom_sf_text(data = outlets, aes(label = label), size = 3.2, fontface = "bold") +
  scale_color_manual(values = c("Outside 8" = "#D2D9DC",
                                setNames(colorRampPalette(c("#17717E", "#B9D9D2"))(8),
                                         as.character(1:8)))) +
  coord_sf(datum = NA) +
  labs(title = "A  |  Nested upstream networks",
       subtitle = "Darker reaches belong to smaller nested networks") +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = 9))

points <- network |>
  select(downstream_comid, watershed_km2, coverage_pct, complete,
         ER_mean, GPP_mean) |>
  pivot_longer(c(ER_mean, GPP_mean), names_to = "process", values_to = "mean_rate") |>
  mutate(process = factor(process, levels = c("ER_mean", "GPP_mean"),
                          labels = c("ER", "GPP"))) |>
  left_join(selected |> select(downstream_comid, label),
            by = "downstream_comid")
plot_b <- ggplot(points, aes(watershed_km2, mean_rate)) +
  geom_point(shape = 16, color = "#A8B0B5", size = 1.7) +
  geom_point(data = filter(points, !is.na(label)),
             aes(color = process, fill = process), shape = 21,
             size = 3.7, stroke = 1.2) +
  geom_text(data = filter(points, !is.na(label)),
            aes(label = label), color = "white",
            size = 3, fontface = "bold") +
  facet_grid(process ~ .) +
  scale_color_manual(values = c(ER = "#D87528", GPP = "#2779AC"),
                     guide = "none") +
  scale_fill_manual(values = c(ER = "#D87528", GPP = "#2779AC"),
                    guide = "none") +
  scale_x_continuous(labels = scales::label_number(big.mark = ","), expand = expansion(mult = c(.03, .12))) +
  scale_y_continuous(expand = expansion(mult = c(.08, .18))) +
  labs(title = "B  |  Network mean metabolic rate",
       subtitle = "Every point has 100% paired upstream coverage",
       x = expression("Upstream watershed area (km"^2*")"),
       y = expression("Network mean (g O"[2]*" m"^-2*" d"^-1*")")) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = 9))

figure <- map + plot_b + plot_layout(widths = c(1.15, 1.2)) +
  plot_annotation(
    title = "Figure 3  |  From individual reaches to river networks",
    subtitle = paste0(huc_name, " HUC8 (", huc, "), July modeled ER and GPP"),
    caption = "Network mean rate = sum(reach rate x local river area) / sum(local river area). Each plotted network includes every mapped upstream reach.")
dir.create("figures", showWarnings = FALSE)
ggsave("figures/figure_3_complete_huc8_network_bridge.png", figure,
       width = 13, height = 7.4, dpi = 350, bg = "white")
ggsave("figures/figure_3_complete_huc8_network_bridge.pdf", figure,
       width = 13, height = 7.4, bg = "white")

cat("Fully covered single-outlet HUC8 candidates:", nrow(candidates), "\n")
cat("Selected HUC8:", huc, huc_name, "; maximum MERIT upstream area (km2):",
    candidates$max_merit_area_km2[1], "\n")
cat("Mapped reaches:", nrow(local), "\n")
cat("July paired-valid reaches:", sum(local$valid), "\n")
cat("Invalid or missing ER:", sum(!is.finite(local$ER) | local$ER < 0),
    "; invalid or missing GPP:", sum(!is.finite(local$GPP) | local$GPP < 0),
    "; missing/nonpositive surface:", sum(!is.finite(local$surface_m2) |
                                          local$surface_m2 <= 0), "\n")
cat("Complete upstream networks:", sum(network_all$complete), "of", nrow(network_all), "\n")
cat("Mapped reaches entering from outside HUC8:", nrow(external_in), "\n")
cat("Eight nested networks (coverage is paired-valid local catchment area):\n")
print(as.data.frame(selected |> select(label, downstream_comid, n_upstream, n_valid,
                                     watershed_km2, coverage_pct, surface_coverage_pct,
                                     complete, ER_mean, GPP_mean)), row.names = FALSE)
