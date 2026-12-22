# One Chaco reach per stream order, chosen to span the watershed-area range.
# Run from repository root: Rscript scripts/261203_chaco_one_reach_per_stream_order_map.R
suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(patchwork)
})
source("scripts/261120_fig3_complete_huc8_network_bridge.R")

orders <- readRDS("data/processed/04c_no_uparea_comid_huc08_key.rds") |>
  as_tibble() |>
  filter(huc8 == "14080106") |>
  transmute(downstream_comid = as.character(comid),
            stream_order = as.integer(stream_order))
stopifnot(setequal(orders$stream_order, 1:5),
          !anyDuplicated(orders$downstream_comid))
xy <- st_coordinates(st_centroid(st_geometry(river)))
candidates <- network |>
  left_join(orders, by = "downstream_comid") |>
  left_join(tibble(downstream_comid = river$comid,
                   map_x = xy[, 1], map_y = xy[, 2]),
            by = "downstream_comid")
stopifnot(nrow(candidates) == nrow(river), !anyNA(candidates$stream_order))

# Geometric targets cover the whole observed area range. For each order,
# balance proximity to its target with distance from already chosen reaches.
targets <- 10^seq(log10(min(candidates$watershed_km2)),
                  log10(max(candidates$watershed_km2)), length.out = 5)
span <- sqrt(diff(range(candidates$map_x))^2 +
               diff(range(candidates$map_y))^2)
chosen <- character(5)
chosen[5] <- candidates |>
  filter(stream_order == 5) |>
  slice_max(watershed_km2, n = 1, with_ties = FALSE) |>
  pull(downstream_comid)
for (i in 4:1) {
  possible <- candidates |> filter(stream_order == i)
  already <- candidates |> filter(downstream_comid %in% chosen)
  possible$spatial_distance <- vapply(seq_len(nrow(possible)), function(j) {
    min(sqrt((possible$map_x[j] - already$map_x)^2 +
               (possible$map_y[j] - already$map_y)^2)) / span
  }, numeric(1))
  possible$score <- possible$spatial_distance -
    .55 * abs(log10(possible$watershed_km2 / targets[i]))
  chosen[i] <- possible$downstream_comid[which.max(possible$score)]
}
picked <- candidates |>
  filter(downstream_comid %in% chosen) |>
  arrange(stream_order)
stopifnot(nrow(picked) == 5L,
          identical(picked$stream_order, 1:5),
          all(diff(picked$watershed_km2) > 0))

outlets <- river |>
  filter(comid %in% chosen) |>
  left_join(picked |> select(comid = downstream_comid, stream_order,
                             watershed_km2), by = "comid") |>
  mutate(geometry = st_line_sample(geometry, sample = 1))

figure <- ggplot() +
  geom_sf(data = boundary, fill = "#F7F8F7", color = "#B8C1C6",
          linewidth = .55) +
  geom_sf(data = river, color = "#A9D2CD", linewidth = 1.15) +
  geom_sf(data = outlets, shape = 21, fill = "white", color = "#20343D",
          size = 5.5, stroke = .9) +
  geom_sf_text(data = outlets, aes(label = stream_order),
               color = "#20343D", fontface = "bold", size = 3.7) +
  coord_sf(datum = NA) +
  labs(title = "Chaco watershed: one reach per stream order",
       subtitle = "Numbers show Strahler stream order (1–5)") +
  theme_void(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 15,
                                  color = "#20343D"),
        plot.subtitle = element_text(size = 11, color = "#465A62"),
        plot.margin = margin(10, 10, 10, 10))

write_csv(picked |>
            select(stream_order, downstream_comid, n_upstream,
                   watershed_km2),
          "figures/figure_3_chaco_one_reach_per_stream_order_points.csv")
ggsave("figures/figure_3_chaco_one_reach_per_stream_order_map.png",
       figure, width = 7.8, height = 6.8, dpi = 350, bg = "white")
ggsave("figures/figure_3_chaco_one_reach_per_stream_order_map.pdf",
       figure, width = 7.8, height = 6.8, bg = "white")
print(picked |> select(stream_order, downstream_comid, n_upstream,
                        watershed_km2))
