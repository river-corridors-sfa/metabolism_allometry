# Chaco network map plus ER/GPP cumulative-flux allometry in one row.
# Run from repository root: Rscript scripts/261120_chaco_network_allometry_composite.R
library(patchwork)
source("scripts/261120_fig3_complete_huc8_network_bridge.R")
source("scripts/261120_chaco_allometry_segmented_hex.R")

selected_points <- points |>
  inner_join(selected |> dplyr::select(downstream_comid, label),
             by = "downstream_comid", relationship = "many-to-one")
stopifnot(nrow(selected_points) == 16L,
          dplyr::n_distinct(selected_points$downstream_comid) == 8L,
          all(selected_points$n_upstream ==
                selected$n_upstream[match(selected_points$downstream_comid,
                                          selected$downstream_comid)]),
          all(selected_points$cumulative_watershed_km2 ==
                selected$watershed_km2[match(selected_points$downstream_comid,
                                             selected$downstream_comid)]))

map_panel <- map +
  labs(title = NULL, subtitle = NULL, caption = NULL) +
  theme(plot.margin = margin(8, 6, 8, 6))
hex_panel <- figure +
  geom_point(data = dplyr::filter(selected_points, process == "ER"),
             aes(cumulative_watershed_km2, cumulative_flux_g_o2_d),
             inherit.aes = FALSE, shape = 21, fill = "#D87528",
             color = "white", stroke = .8, size = 4.2) +
  geom_point(data = dplyr::filter(selected_points, process == "GPP"),
             aes(cumulative_watershed_km2, cumulative_flux_g_o2_d),
             inherit.aes = FALSE, shape = 21, fill = "#2779AC",
             color = "white", stroke = .8, size = 4.2) +
  geom_text(data = selected_points,
            aes(cumulative_watershed_km2, cumulative_flux_g_o2_d,
                label = label),
            inherit.aes = FALSE, color = "white", fontface = "bold",
            size = 2.7) +
  labs(title = NULL, subtitle = NULL, caption = NULL) +
  theme(plot.margin = margin(8, 6, 8, 6))
composite <- map_panel + hex_panel + plot_layout(nrow = 1, widths = c(1.35, 2.15))
ggsave("figures/figure_3_chaco_network_allometry_composite.png",
       composite, width = 16.5, height = 6, dpi = 400, bg = "white")
ggsave("figures/figure_3_chaco_network_allometry_composite.pdf",
       composite, width = 16.5, height = 6, bg = "white")
cat("Composite plotted", nrow(selected_points),
    "labeled process-network points across eight fully covered nested networks.\n")
