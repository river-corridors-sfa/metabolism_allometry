# Continuous-y companion to the Figure 2 threshold heatmap.
source("scripts/261113_er_enrichment_thresholds.R")

curve_for <- function(z, name) {
  b <- z |>
    group_by(bin) |>
    summarise(a = sum(a), m = sum(m), n = sum(n), .groups = "drop") |>
    arrange(bin)
  starts <- ends <- integer(); sw <- sm <- numeric()
  for (i in seq_len(nrow(b))) {
    starts <- c(starts, i); ends <- c(ends, i)
    sw <- c(sw, b$a[i]); sm <- c(sm, b$m[i])
    while (length(sw) > 1 && sm[length(sw)-1]/sw[length(sw)-1] > sm[length(sw)]/sw[length(sw)]) {
      j <- length(sw)
      ends[j-1] <- ends[j]; sw[j-1] <- sw[j-1]+sw[j]
      sm[j-1] <- sm[j-1]+sm[j]
      starts <- starts[-j]; ends <- ends[-j]; sw <- sw[-j]; sm <- sm[-j]
    }
  }
  fitted <- numeric(nrow(b))
  for (j in seq_along(sw)) fitted[starts[j]:ends[j]] <- sm[j]/sw[j]
  b$ecoregion <- name
  b$xmid <- sqrt(edges[b$bin] * edges[b$bin+1])
  b$enrichment <- fitted / (sum(b$m)/sum(b$a))
  b$log2_enrichment <- log2(b$enrichment)
  b
}

curves <- bind_rows(lapply(regions, function(g)
  curve_for(cells[cells$l1_ecoregion == g, ], g)))
pooled <- curve_for(cells, "All ecoregions")
readr::write_csv(bind_rows(curves, pooled), "figures/figure_2_er_enrichment_continuous_curves.csv")

point_data <- out |> filter(ecoregion != "All ecoregions")
fig <- ggplot(curves, aes(x = xmid, y = log2_enrichment, color = ecoregion, group = ecoregion)) +
  geom_hline(yintercept = 0, color = "grey30", linewidth = .5) +
  geom_vline(xintercept = out$threshold_km2[1], linetype = "dashed", color = "black", linewidth = .7) +
  geom_line(linewidth = .85) +
  geom_point(data = point_data, aes(x = threshold_km2, y = 0, color = ecoregion),
             inherit.aes = FALSE, size = 2.5, shape = 21, fill = "white", stroke = 1) +
  scale_x_log10(limits = c(10, 10^5.5), breaks = 10^(1:5), labels = scales::label_number()) +
  scale_y_continuous(breaks = -4:5, labels = function(z) paste0(format(2^z, trim = TRUE), "×")) +
  scale_color_viridis_d(option = "turbo", end = .95) +
  labs(x = "Upstream drainage area (km²)", y = "Fitted ER enrichment",
       color = "Ecoregion", title = "ER enrichment across drainage area",
       subtitle = "July six-component predictions; points mark ecoregion 1× crossings; dashed line marks pooled crossing") +
  coord_cartesian(ylim = c(-3, 4)) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "right")
ggsave("figures/figure_2_er_enrichment_continuous.png", fig,
       width = 15, height = 8, dpi = 300, bg = "white")
