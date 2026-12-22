# Map July HUC8 network fits retained after both 5% area screens.
library(tidyverse)
library(sf)

audit <- read_csv("figures/figure_3_huc8_five_percent_sensitivity.csv",
                  col_types = cols(huc = col_character()), show_col_types = FALSE)
retained <- audit |>
  filter(status == "fit", five_pct_pass) |>
  distinct(huc, process) |>
  count(huc, name = "n_processes") |>
  left_join(audit |> filter(status == "fit", five_pct_pass) |>
              distinct(huc, process) |>
              group_by(huc) |> summarise(process = first(process), .groups = "drop"),
            by = "huc") |>
  mutate(class = if_else(n_processes == 2, "Both", process)) |>
  select(huc, class)

huc8 <- st_read("data/processed/04c_huc08_boundaries.gpkg", quiet = TRUE) |>
  transmute(huc = as.character(huc8)) |>
  left_join(retained, by = "huc") |>
  mutate(class = replace_na(class, "Not included"),
         class = factor(class, levels = c("Both", "GPP", "ER", "Not included"))) |>
  st_transform(5070)
stopifnot(!anyDuplicated(huc8$huc),
          nrow(huc8) == 1894,
          sum(huc8$class != "Not included") == nrow(retained))
print(st_drop_geometry(huc8) |> count(class))

fig <- ggplot(huc8) +
  geom_sf(aes(fill = class), color = "white", linewidth = .08) +
  scale_fill_manual(values = c("Both" = "#744C9E", "GPP" = "#0072B2",
                               "ER" = "#D55E00", "Not included" = "#D7D7D7"),
                    drop = FALSE, name = "Selected network") +
  coord_sf(datum = NA) +
  labs(title = "HUC8 networks included in July allometry",
       subtitle = "Positive predictions on ≥95% of local catchment area; ≤5% upstream area missing at every reach; intact routing",
       caption = "Colors identify retained HUC8 × process fits. Grey HUC8s fail one or more coverage, prediction, or topology checks.") +
  theme_void(base_size = 12) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"),
        plot.caption = element_text(color = "grey35")) +
  guides(fill = guide_legend(nrow = 1))
ggsave("figures/figure_3_huc8_five_percent_inclusion_map.png", fig,
       width = 12, height = 8, dpi = 300, bg = "white")
