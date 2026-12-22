# Figure 3: local reach metabolism, ordered by upstream drainage area.
# Run from the repository root: Rscript scripts/261113_figure3_where_network_metabolism_occurs.R
library(tidyverse)

rates <- readRDS("data/processed/03_filtered_no_uparea_monthly_metabolism.rds") |>
  as_tibble() |>
  transmute(comid = as.character(comid), month = as.integer(month),
            ER = er_g_o2_m2_d, GPP = gpp_g_o2_m2_d)
attrs <- read_csv("data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv",
                  col_select = c(COMID, lengthkm, merit_width, uparea),
                  col_types = cols(COMID = col_character(), .default = col_double()),
                  show_col_types = FALSE) |>
  transmute(comid = COMID, drainage_km2 = uparea,
            stream_area_m2 = lengthkm * 1000 * merit_width)
regions <- readRDS("data/processed/04c_no_uparea_comid_huc08_key.rds") |>
  as_tibble() |>
  transmute(comid = as.character(comid), ecoregion = l1_ecoregion)
stopifnot(!anyDuplicated(rates[c("comid", "month")]),
          !anyDuplicated(attrs$comid), !anyDuplicated(regions$comid))

days <- c(31,28,31,30,31,30,31,31,30,31,30,31)
monthly <- rates |>
  left_join(attrs, by = "comid", relationship = "many-to-one") |>
  left_join(regions, by = "comid", relationship = "many-to-one") |>
  mutate(valid_area = is.finite(stream_area_m2) & stream_area_m2 > 0,
         valid_drainage = is.finite(drainage_km2) & drainage_km2 > 0,
         valid_ER = is.finite(ER) & ER >= 0,
         valid_GPP = is.finite(GPP) & GPP >= 0,
         valid_region = !is.na(ecoregion))
coverage <- monthly |>
  group_by(comid) |>
  summarise(n_months = n_distinct(month),
            area_ok = all(valid_area), drainage_ok = all(valid_drainage),
            region_ok = all(valid_region), ER_ok = all(valid_ER),
            GPP_ok = all(valid_GPP), .groups = "drop") |>
  mutate(eligible = n_months == 12 & area_ok & drainage_ok & region_ok & ER_ok & GPP_ok)
eligible_ids <- coverage$comid[coverage$eligible]
cat(sprintf("Coverage: %s/%s reaches eligible; %s missing/invalid area; %s missing/invalid drainage; %s missing ecoregion; %s incomplete/negative ER; %s incomplete/negative GPP.\n",
            length(eligible_ids), nrow(coverage), sum(!coverage$area_ok),
            sum(!coverage$drainage_ok), sum(!coverage$region_ok),
            sum(!coverage$ER_ok | coverage$n_months != 12),
            sum(!coverage$GPP_ok | coverage$n_months != 12)))
stopifnot(length(eligible_ids) > 0, all(monthly$month %in% 1:12))

# A reach enters each sum once. Monthly rate x local surface area x days
# produces annual grams O2; no upstream accumulation or routing is used.
annual <- monthly |>
  filter(comid %in% eligible_ids) |>
  group_by(comid, ecoregion, drainage_km2, stream_area_m2) |>
  summarise(ER_g_o2_y = sum(ER * stream_area_m2 * days[month]),
            GPP_g_o2_y = sum(GPP * stream_area_m2 * days[month]),
            .groups = "drop")
stopifnot(nrow(annual) == length(eligible_ids),
          all(annual$ER_g_o2_y >= 0), all(annual$GPP_g_o2_y >= 0))

make_curve <- function(d, label) {
  d <- arrange(d, drainage_km2, comid)
  total_area <- sum(d$stream_area_m2)
  total_ER <- sum(d$ER_g_o2_y)
  total_GPP <- sum(d$GPP_g_o2_y)
  stopifnot(total_area > 0, total_ER > 0, total_GPP > 0)
  x <- c(0, 100 * cumsum(d$stream_area_m2) / total_area)
  er <- c(0, 100 * cumsum(d$ER_g_o2_y) / total_ER)
  gpp <- c(0, 100 * cumsum(d$GPP_g_o2_y) / total_GPP)
  stopifnot(max(abs(c(tail(x,1),tail(er,1),tail(gpp,1))-100)) < 1e-7,
            all(diff(x) >= 0), all(diff(er) >= 0), all(diff(gpp) >= 0))
  metric <- tibble(group = label, n_reaches = nrow(d),
                   area_m2 = total_area, ER_g_o2_y = total_ER,
                   GPP_g_o2_y = total_GPP,
                   ER_largest20_pct = 100 - approx(x, er, xout = 80)$y,
                   GPP_largest20_pct = 100 - approx(x, gpp, xout = 80)$y)
  # Plot at 0.1%-of-area intervals; metrics above use the exact reach curve.
  grid <- seq(0, 100, by = .1)
  lines <- tibble(group = label, area_pct = grid,
                  ER = pmin(100, pmax(0, approx(x, er, xout = grid, rule = 2)$y)),
                  GPP = pmin(100, pmax(0, approx(x, gpp, xout = grid, rule = 2)$y))) |>
    pivot_longer(c(ER, GPP), names_to = "process", values_to = "metabolism_pct")
  list(metric = metric, lines = lines)
}

groups <- c(list(make_curve(annual, "CONUS")),
            lapply(sort(unique(annual$ecoregion)), function(e)
              make_curve(filter(annual, ecoregion == e), e)))
metrics <- bind_rows(lapply(groups, `[[`, "metric"))
lines <- bind_rows(lapply(groups, `[[`, "lines"))
stopifnot(metrics$n_reaches[1] == sum(metrics$n_reaches[-1]),
          abs(metrics$area_m2[1] - sum(metrics$area_m2[-1])) < 1,
          abs(metrics$ER_g_o2_y[1] - sum(metrics$ER_g_o2_y[-1])) < 1,
          abs(metrics$GPP_g_o2_y[1] - sum(metrics$GPP_g_o2_y[-1])) < 1)

dir.create("figures", showWarnings = FALSE)
write_csv(metrics, "figures/figure_3_network_metabolism_metrics.csv")
write_csv(coverage, "figures/figure_3_network_metabolism_coverage.csv")
region_lines <- filter(lines, group != "CONUS")
conus_lines <- filter(lines, group == "CONUS")
fig <- ggplot() +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60", linewidth = .5) +
  geom_line(data = region_lines,
            aes(area_pct, metabolism_pct, color = group, group = group),
            linewidth = .65, alpha = .75) +
  geom_line(data = conus_lines, aes(area_pct, metabolism_pct),
            color = "black", linewidth = 1.2) +
  facet_wrap(~process, nrow = 1) +
  scale_color_viridis_d(option = "turbo", end = .95, name = "Level 1 ecoregion") +
  scale_x_continuous(breaks = seq(0,100,20), limits = c(0,100), expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = seq(0,100,20), limits = c(0,100), expand = expansion(mult = 0)) +
  coord_equal() +
  labs(title = "Figure 3. Where does river network metabolism occur?",
       subtitle = "Reaches ordered from smallest to largest upstream drainage area; black = CONUS",
       x = "Cumulative stream surface area (%)", y = "Cumulative annual metabolism (%)",
       caption = "Jan–Dec nominal months weighted by calendar days; complete-year, jointly valid ER/GPP reaches only. Dashed line = proportional contribution.") +
  theme_classic(base_size = 12) +
  theme(legend.position = "right", legend.key.width = unit(.8,"cm"),
        plot.caption = element_text(color = "grey35", size = 9)) +
  guides(color = guide_legend(ncol = 1))
ggsave("figures/figure_3_where_network_metabolism_occurs.png", fig,
       width = 12.5, height = 7.5, dpi = 300, bg = "white")

cat("\nLargest rivers occupying the final 20% of stream surface area:\n")
print(metrics |> select(group, n_reaches, ER_largest20_pct, GPP_largest20_pct), n = Inf)
cat(sprintf("\nCONUS: ER %.1f%% and GPP %.1f%%; ecoregion ER range %.1f–%.1f%%, GPP range %.1f–%.1f%%. Values are modeled predictions and do not identify a causal mechanism.\n",
            metrics$ER_largest20_pct[1], metrics$GPP_largest20_pct[1],
            min(metrics$ER_largest20_pct[-1]), max(metrics$ER_largest20_pct[-1]),
            min(metrics$GPP_largest20_pct[-1]), max(metrics$GPP_largest20_pct[-1])))
