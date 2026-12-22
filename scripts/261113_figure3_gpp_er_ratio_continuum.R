# Exploratory Figure 3: annual GPP:ER ratio across the river continuum.
# Run from repository root: Rscript scripts/261113_figure3_gpp_er_ratio_continuum.R
library(tidyverse)
library(patchwork)

rates <- readRDS("data/processed/03_filtered_no_uparea_monthly_metabolism.rds") |>
  as_tibble() |>
  transmute(comid = as.character(comid), month = as.integer(month),
            GPP = gpp_g_o2_m2_d, ER = er_g_o2_m2_d)
area <- read_csv("data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv",
                 col_select = c(COMID, uparea),
                 col_types = cols(COMID = col_character(), .default = col_double()),
                 show_col_types = FALSE) |>
  transmute(comid = COMID, drainage_km2 = uparea)
eco <- readRDS("data/processed/04c_no_uparea_comid_huc08_key.rds") |>
  as_tibble() |>
  transmute(comid = as.character(comid), ecoregion = l1_ecoregion)
stopifnot(!anyDuplicated(rates[c("comid", "month")]),
          !anyDuplicated(area$comid), !anyDuplicated(eco$comid),
          all(rates$month %in% 1:12))

monthly <- rates |>
  left_join(area, by = "comid", relationship = "many-to-one") |>
  left_join(eco, by = "comid", relationship = "many-to-one") |>
  mutate(valid = is.finite(GPP) & GPP >= 0 & is.finite(ER) & ER > 0 &
           is.finite(drainage_km2) & drainage_km2 > 0 & !is.na(ecoregion))
coverage <- monthly |>
  group_by(comid) |>
  summarise(n_months = n_distinct(month), complete = n_months == 12 & all(valid),
            bad_GPP = any(!is.finite(GPP) | GPP < 0),
            bad_ER = any(!is.finite(ER) | ER < 0),
            zero_ER = any(is.finite(ER) & ER == 0),
            bad_area = any(!is.finite(drainage_km2) | drainage_km2 <= 0),
            missing_eco = any(is.na(ecoregion)), .groups = "drop")
ids <- coverage$comid[coverage$complete]
cat(sprintf("Coverage: %s/%s complete jointly valid reaches; %s invalid GPP; %s invalid ER; %s zero ER; %s missing/invalid drainage area; %s missing ecoregion (categories overlap).\n",
            length(ids), nrow(coverage), sum(coverage$bad_GPP), sum(coverage$bad_ER),
            sum(coverage$zero_ER), sum(coverage$bad_area), sum(coverage$missing_eco)))
stopifnot(length(ids) > 0)

days <- c(31,28,31,30,31,30,31,31,30,31,30,31)
annual <- monthly |>
  filter(comid %in% ids) |>
  group_by(comid, ecoregion, drainage_km2) |>
  summarise(GPP = weighted.mean(GPP, days[month]),
            ER = weighted.mean(ER, days[month]), .groups = "drop") |>
  mutate(GPP_ER_ratio = GPP / ER, GPP_gt_ER = GPP_ER_ratio > 1)
stopifnot(nrow(annual) == length(ids), all(annual$ER > 0),
          all(is.finite(annual$GPP_ER_ratio)))

# Shared quarter-log10 bins, 10 to 316,228 km2. Omit out-of-range reaches
# explicitly; sparse bins appear as grey ticks below the panel.
breaks <- 10^seq(1, 5.5, by = .25)
annual <- annual |>
  mutate(bin = cut(drainage_km2, breaks, include.lowest = TRUE, labels = FALSE),
         x = if_else(!is.na(bin), sqrt(breaks[bin] * breaks[bin + 1]), NA_real_))
cat(sprintf("Shared bin range: 10 to 316,228 km2; %s/%s complete reaches in range.\n",
            sum(!is.na(annual$bin)), nrow(annual)))
stopifnot(all(annual$drainage_km2[!is.na(annual$bin)] >= breaks[1]),
          all(annual$drainage_km2[!is.na(annual$bin)] <= tail(breaks, 1)))

summarise_bins <- function(d, label) d |>
  filter(!is.na(bin)) |>
  group_by(bin, x) |>
  summarise(n = n(), median_ratio = median(GPP_ER_ratio), q25 = quantile(GPP_ER_ratio, .25),
            q75 = quantile(GPP_ER_ratio, .75), pct_GPP_gt_ER = 100 * mean(GPP_gt_ER),
            .groups = "drop") |>
  mutate(group = label, sufficient = n >= 30)
bins <- bind_rows(summarise_bins(annual, "CONUS"),
                  map_dfr(sort(unique(annual$ecoregion)), ~summarise_bins(
                    filter(annual, ecoregion == .x), .x)))
stopifnot(all(bins$q25 <= bins$median_ratio & bins$median_ratio <= bins$q75),
          all(bins$pct_GPP_gt_ER >= 0 & bins$pct_GPP_gt_ER <= 100))

dir.create("figures", showWarnings = FALSE)
write_csv(bins, "figures/figure_3_gpp_er_ratio_continuum_bins.csv")
write_csv(coverage, "figures/figure_3_gpp_er_ratio_continuum_coverage.csv")

common <- list(
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey45"),
  scale_x_log10(limits = range(breaks), breaks = 10^(1:5),
                labels = scales::label_number()),
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1),
                     breaks = c(0,1,2,5,10,20,50)),
  labs(x = "Upstream drainage area (km²)",
       y = "Annual GPP:ER ratio (unitless)"),
  theme_bw(base_size = 11),
  theme(panel.grid.minor = element_blank())
)
plot_bins <- function(d, color) ggplot(d, aes(x, median_ratio)) +
  geom_ribbon(data = filter(d, sufficient), aes(ymin = q25, ymax = q75),
              fill = color, alpha = .2) +
  geom_line(data = filter(d, sufficient), color = color, linewidth = .9) +
  geom_point(data = filter(d, sufficient), color = color, size = 1.2) +
  geom_point(data = filter(d, !sufficient), aes(x = x, y = 0),
             shape = 4, color = "grey55", size = 1.5, inherit.aes = FALSE) +
  common

a <- plot_bins(filter(bins, group == "CONUS"), "#174A7E") +
  labs(title = "A. CONUS", subtitle = "Median and interquartile range")
b <- plot_bins(filter(bins, group != "CONUS"), "#B65A27") +
  facet_wrap(~group, ncol = 5) +
  labs(title = "B. Level 1 ecoregions",
       subtitle = "Shared area bins and axes; grey × = fewer than 30 reaches") +
  theme(strip.text = element_text(size = 8))
fig <- a / b + plot_layout(heights = c(1, 2.1)) +
  plot_annotation(title = "Figure 3. Does metabolic balance change across the river continuum?",
                  caption = "Six-component modeled predictions; Jan–Dec day-weighted reach rates. Only complete, jointly valid reaches with ER > 0 are included.")
ggsave("figures/figure_3_gpp_er_ratio_continuum.png", fig,
       width = 16, height = 11, dpi = 300, bg = "white")

shape <- function(d) {
  z <- d |> filter(sufficient) |> arrange(x)
  if (nrow(z) < 4) return("insufficient bins")
  smooth <- stats::smooth.spline(log10(z$x), z$median_ratio, spar = .65)
  v <- predict(smooth, log10(z$x))$y
  i <- which.max(v)
  if (i > 1 && i < length(v) && v[i] > 1.2 * max(v[1], tail(v,1))) "hump-shaped"
  else if (v[length(v)] > 1.2 * v[1]) "generally increasing"
  else if (v[1] > 1.2 * v[length(v)]) "generally decreasing"
  else "approximately flat or mixed"
}
cat("Exploratory trajectory descriptions (descriptive, no hypothesis test):\n")
for (g in unique(bins$group)) cat(sprintf("  %s: %s; %d adequately sampled bins.\n",
  g, shape(filter(bins, group == g)), sum(bins$sufficient[bins$group == g])))
cat("Fractions with annual GPP > ER are in the bin CSV. These modeled patterns do not independently validate RCC mechanisms.\n")
