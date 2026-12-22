# Map each HUC8's most frequent HMM state across its valid area windows.
# Run from repository root: Rscript scripts/261211_hmm_huc8_modal_state_map.R
suppressPackageStartupMessages({
  library(data.table)
  library(sf)
  library(dplyr)
  library(ggplot2)
  library(rnaturalearth)
})

# Source the HMM exploration so state labels match its fitted ER/GPP models.
source("scripts/261211_hmm_rolling_huc8_allometry.R", local = TRUE)
output_map <- "figures/figure_3_rolling_huc8_hmm_modal_state_conus_map.png"

# Ties go to the state observed at the largest watershed area.
modal <- all_states[, .(n_windows = .N, largest_grid = max(grid)),
                    by = .(metabolism, huc8, state)][
  order(metabolism, huc8, -n_windows, -largest_grid)][
  , .SD[1], by = .(metabolism, huc8)]
modal[, state := factor(as.character(state), levels = as.character(seq_len(max_states)))]
message("Mapped HUC8s by process:")
print(modal[, .N, by = .(metabolism, state)][order(metabolism, state)])

boundaries <- st_read("data/processed/04c_huc08_boundaries.gpkg", quiet = TRUE) |>
  transmute(huc8 = as.character(huc8)) |>
  st_transform(5070)
stopifnot(!anyDuplicated(boundaries$huc8), all(modal$huc8 %in% boundaries$huc8))
map_grid <- CJ(huc8 = boundaries$huc8, metabolism = c("ER", "GPP")) |>
  left_join(as_tibble(modal[, .(huc8, metabolism, state)]),
            by = c("huc8", "metabolism"))
mapped <- left_join(boundaries, map_grid, by = "huc8")

conus <- ne_states(country = "United States of America", returnclass = "sf") |>
  filter(!postal %in% c("AK", "HI", "PR")) |>
  st_transform(5070) |>
  summarise(geometry = st_union(geometry))
extent <- st_bbox(conus)
palette <- c("1" = "#3A72A3", "2" = "#D69034",
             "3" = "#8A5AA8", "4" = "#3D9B72")
figure <- ggplot() +
  geom_sf(data = conus, fill = "#F2F3F2", color = NA) +
  geom_sf(data = mapped, aes(fill = state),
          color = "#E2E5E4", linewidth = .035) +
  geom_sf(data = conus, fill = NA, color = "#59656A", linewidth = .28) +
  facet_wrap(~metabolism, nrow = 1) +
  scale_fill_manual(values = palette, drop = FALSE,
                    na.value = "#D6DAD9", name = "Modal HMM state\n(low → high mean slope)") +
  coord_sf(crs = st_crs(5070), xlim = extent[c("xmin", "xmax")],
           ylim = extent[c("ymin", "ymax")], expand = FALSE, datum = NA) +
  labs(title = "Most frequent rolling-allometry state by HUC8",
       caption = paste(strwrap("ER and GPP states were fitted separately. Each HUC8 is colored by its most frequent inferred state across valid area windows; ties use the state at the largest area. Gray HUC8s lack an eligible sequence. State numbers rank mean slope and are statistical descriptions, not ecological regimes.", width = 140), collapse = "\n")) +
  theme_void(base_size = 11) +
  theme(strip.text = element_text(face = "bold", size = 14),
        plot.title = element_text(face = "bold", size = 15),
        plot.caption = element_text(size = 9, hjust = 0),
        legend.position = "bottom", plot.margin = margin(10, 10, 10, 10)) +
  guides(fill = guide_legend(nrow = 1))
ggsave(output_map, figure, width = 14, height = 6.8, dpi = 350, bg = "white")
