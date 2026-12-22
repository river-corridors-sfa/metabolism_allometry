# Compare 5% and 10% area screens for the July HUC8 network analysis.
library(tidyverse)
library(sf)

coverage <- read_csv("figures/figure_3_huc8_coverage.csv",
                     col_types = cols(huc = col_character()), show_col_types = FALSE) |>
  filter(period == "July")
audit <- read_csv("figures/figure_3_huc8_five_percent_sensitivity.csv",
                  col_types = cols(huc = col_character()), show_col_types = FALSE)

# Every fitted network in the existing analysis has all reaches positive,
# hence 100% internal area coverage. Relaxing 95 to 90% cannot create a new
# fit while that complete-reach routing requirement is held fixed.
stopifnot(all(audit$completeness_pct[audit$status == "fit"] >= 100 - 1e-8))
summary <- coverage |>
  group_by(process) |>
  summarise(internal_5pct = sum(completeness_pct >= 95),
            internal_10pct = sum(completeness_pct >= 90), .groups = "drop") |>
  left_join(audit |> filter(status == "fit") |> group_by(process) |>
              summarise(routed_before_upstream = n(),
                        fits_5pct = sum(completeness_pct >= 95 &
                          n_upstream_unchecked == 0 & max_upstream_missing_pct <= 5),
                        fits_10pct = sum(completeness_pct >= 90 &
                          n_upstream_unchecked == 0 & max_upstream_missing_pct <= 10),
                        beta_5pct = median(beta[completeness_pct >= 95 & max_upstream_missing_pct <= 5]),
                        beta_10pct = median(beta[completeness_pct >= 90 & max_upstream_missing_pct <= 10]),
                        r2_5pct = median(r2[completeness_pct >= 95 & max_upstream_missing_pct <= 5]),
                        r2_10pct = median(r2[completeness_pct >= 90 & max_upstream_missing_pct <= 10]),
                        .groups = "drop"), by = "process")
print(summary, width = Inf)
write_csv(summary, "figures/figure_3_huc8_five_vs_ten_percent_summary.csv")

retained <- audit |>
  filter(status == "fit", completeness_pct >= 90,
         n_upstream_unchecked == 0, max_upstream_missing_pct <= 10) |>
  distinct(huc, process) |>
  group_by(huc) |>
  summarise(class = if (n() == 2) "Both" else first(process), .groups = "drop")
huc8 <- st_read("data/processed/04c_huc08_boundaries.gpkg", quiet = TRUE) |>
  transmute(huc = as.character(huc8)) |>
  left_join(retained, by = "huc") |>
  mutate(class = factor(replace_na(class, "Not included"),
                        levels = c("Both", "GPP", "ER", "Not included"))) |>
  st_transform(5070)
stopifnot(sum(huc8$class != "Not included") == nrow(retained))
print(st_drop_geometry(huc8) |> count(class))

fig <- ggplot(huc8) +
  geom_sf(aes(fill = class), color = "white", linewidth = .08) +
  scale_fill_manual(values = c("Both" = "#744C9E", "GPP" = "#0072B2",
                               "ER" = "#D55E00", "Not included" = "#D7D7D7"),
                    drop = FALSE, name = "Selected network") +
  coord_sf(datum = NA) +
  labs(title = "HUC8 networks included with 10% area screens",
       subtitle = "≥90% positive-prediction local area; ≤10% missing upstream area at every reach; intact routing",
       caption = "Same routing and complete-reach prediction requirements as the 5% analysis. Grey HUC8s are not fitted.") +
  theme_void(base_size = 12) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"),
        plot.caption = element_text(color = "grey35")) +
  guides(fill = guide_legend(nrow = 1))
ggsave("figures/figure_3_huc8_ten_percent_inclusion_map.png", fig,
       width = 12, height = 8, dpi = 300, bg = "white")
