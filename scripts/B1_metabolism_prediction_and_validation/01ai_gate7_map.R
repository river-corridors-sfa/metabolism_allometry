# Display threshold only. Keep all focal reaches and HUC8s.
library(tidyverse)
# Run with argument 5 for the companion map. Default preserves the original.
args <- commandArgs(trailingOnly = TRUE)
cutoff <- if (length(args)) as.numeric(args[1]) else 10
stopifnot(cutoff %in% c(5, 10))
net <- readRDS("data/processed/01ah_network_coverage.rds")
# Missing retained area is conditional on the fraction covered by hydrography.
huc <- net |>
  group_by(huc8) |>
  summarise(GPP = mean(hydro + (1 - hydro / 100) * GPP_pct),
            ER = mean(hydro + (1 - hydro / 100) * ER_pct)) |>
  pivot_longer(c(GPP, ER), names_to = "process", values_to = "missing") |>
  group_by(process) |>
  mutate(panel = paste0(process, "   ·   ", sum(missing > cutoff), " of ", scales::comma(n()), " HUC8s")) |>
  ungroup() |> mutate(panel = forcats::fct_inorder(panel))
areas <- sf::read_sf("data/processed/04c_huc08_boundaries.gpkg") |>
  sf::st_transform(5070) |> inner_join(huc, by = "huc8", relationship = "one-to-many")
stopifnot(nrow(areas) == nrow(huc), !anyNA(areas$missing))
p <- ggplot(areas) +
  geom_sf(aes(fill = if_else(missing > cutoff, missing, NA_real_)), colour = "white", linewidth = .07) +
  facet_wrap(~panel, nrow = 1) +
  scale_fill_gradientn(colours = c("#fcb45c","#ea6234","#b8223f","#610f42"),
                       limits = c(cutoff, max(30, areas$missing)), na.value = "#dfe5e9",
                       breaks = seq(cutoff,30,5), labels = scales::label_percent(scale = 1),
                       name = "Mean missing area", guide = guide_colourbar(barwidth = 18)) +
  labs(title = paste0("Where more than ", cutoff, "% of upstream area lacks an annual rate"),
       subtitle = "Each HUC8 averages the missing share of total upstream drainage across its reaches.",
       caption = paste0("Grey indicates ", cutoff, "% or less. White areas lie outside the retained HUC8s. Missing area includes routing gaps and unavailable annual rates.")) +
  theme_void(base_size = 13) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold", size = 15),
        plot.title = element_text(face = "bold", size = 19), plot.subtitle = element_text(margin = margin(6,0,16,0)),
        plot.caption = element_text(hjust = 0), plot.margin = margin(20,20,18,20))
ggsave(paste0("figures/B1_metabolism_prediction_and_validation/01ai_gate7_above", cutoff, ".png"), p, width = 13, height = 6.4,
       dpi = 210, bg = "white", device = ragg::agg_png)
