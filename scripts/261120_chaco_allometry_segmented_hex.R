# July Chaco HUC8: routed cumulative metabolism versus watershed area.
# Run from repository root: Rscript scripts/261120_chaco_allometry_segmented_hex.R
library(tidyverse)
library(hexbin)

huc <- "14080106"
key <- readRDS("data/processed/04c_no_uparea_comid_huc08_key.rds") |>
  as_tibble() |> filter(huc8 == huc) |>
  transmute(comid = as.character(comid), unitarea_km2 = unitarea_km2)
lookup <- readRDS("data/processed/merit_data/05_upstream_lookup.rds") |>
  as_tibble() |> filter(downstream_comid %in% key$comid) |>
  distinct(downstream_comid, upstream_comid)
rates <- readRDS("data/processed/03_filtered_no_uparea_monthly_metabolism.rds") |>
  as_tibble() |> filter(month == 7L, as.character(comid) %in% key$comid) |>
  transmute(comid = as.character(comid), ER = er_g_o2_m2_d,
            GPP = gpp_g_o2_m2_d)
surface <- read_csv("data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv",
                    col_select = c(COMID, lengthkm, merit_width),
                    col_types = cols(COMID = col_character(), .default = col_double()),
                    show_col_types = FALSE) |>
  transmute(comid = COMID, surface_m2 = lengthkm * 1000 * merit_width) |>
  filter(comid %in% key$comid)
local <- key |>
  left_join(rates, by = "comid", relationship = "one-to-one") |>
  left_join(surface, by = "comid", relationship = "one-to-one")
stopifnot(nrow(local) == 287L, !anyDuplicated(local$comid),
          !anyDuplicated(lookup),
          all(lookup$upstream_comid %in% local$comid),
          all(is.finite(local$unitarea_km2) & local$unitarea_km2 > 0),
          all(is.finite(local$surface_m2) & local$surface_m2 > 0),
          all(is.finite(local$ER) & local$ER >= 0),
          all(is.finite(local$GPP) & local$GPP >= 0))

# Saved transitive routing lookup includes the focal reach exactly once.
points <- lookup |>
  left_join(local, by = c("upstream_comid" = "comid"),
            relationship = "many-to-one") |>
  group_by(downstream_comid) |>
  summarise(n_upstream = n(),
            cumulative_watershed_km2 = sum(unitarea_km2),
            cumulative_surface_m2 = sum(surface_m2),
            ER_flux = sum(ER * surface_m2),
            GPP_flux = sum(GPP * surface_m2), .groups = "drop") |>
  pivot_longer(c(ER_flux, GPP_flux), names_to = "process",
               values_to = "cumulative_flux_g_o2_d") |>
  mutate(process = factor(process, levels = c("ER_flux", "GPP_flux"),
                          labels = c("ER", "GPP")))
stopifnot(nrow(points) == 2 * nrow(local),
          all(points$cumulative_flux_g_o2_d > 0),
          all(points$cumulative_watershed_km2 > 0),
          max(points$n_upstream) == nrow(local))
outlet <- points |> filter(n_upstream == nrow(local))
stopifnot(nrow(outlet) == 2,
          isTRUE(all.equal(outlet$cumulative_watershed_km2[1],
                           sum(local$unitarea_km2))),
          isTRUE(all.equal(outlet$cumulative_surface_m2[1],
                           sum(local$surface_m2))),
          isTRUE(all.equal(outlet$cumulative_flux_g_o2_d[1],
                           sum(local$ER * local$surface_m2))),
          isTRUE(all.equal(outlet$cumulative_flux_g_o2_d[2],
                           sum(local$GPP * local$surface_m2))))

# Continuous, one-breakpoint hinge regression in log10-log10 space.
# Constrain the breakpoint to the interior 10th–90th percentiles of log-area.
fit_break <- function(d) {
  x <- log10(d$cumulative_watershed_km2)
  y <- log10(d$cumulative_flux_g_o2_d)
  objective <- function(cut) {
    fit <- lm.fit(cbind(1, x, pmax(0, x - cut)), y)
    sum(fit$residuals^2)
  }
  limits <- unname(quantile(x, c(.1, .9)))
  opt <- optimize(objective, interval = limits)
  fit <- lm.fit(cbind(1, x, pmax(0, x - opt$minimum)), y)
  co <- fit$coefficients
  tibble(process = d$process[1], n_reaches = nrow(d),
         breakpoint_km2 = 10^opt$minimum,
         slope_below = co[2], slope_above = co[2] + co[3],
         intercept = co[1], hinge = co[3],
         r2 = 1 - opt$objective / sum((y - mean(y))^2))
}
fits <- points |> group_split(process) |> map_dfr(fit_break)
lines <- fits |> group_split(process) |> map_dfr(function(s) {
  d <- points |> filter(process == s$process[1])
  x <- seq(log10(min(d$cumulative_watershed_km2)),
           log10(max(d$cumulative_watershed_km2)), length.out = 300)
  cut <- log10(s$breakpoint_km2[1])
  tibble(process = s$process[1],
         cumulative_watershed_km2 = 10^x,
         cumulative_flux_g_o2_d = 10^(s$intercept[1] +
           s$slope_below[1] * x + s$hinge[1] * pmax(0, x - cut)))
})
stopifnot(nrow(fits) == 2, all(is.finite(fits$breakpoint_km2)),
          all(is.finite(lines$cumulative_flux_g_o2_d)))

figure <- ggplot(points, aes(cumulative_watershed_km2,
                             cumulative_flux_g_o2_d)) +
  geom_hex(bins = 35) +
  geom_vline(data = fits, aes(xintercept = breakpoint_km2),
             inherit.aes = FALSE, linetype = "dashed",
             color = "#777777", linewidth = .7) +
  geom_line(data = lines, color = "white", linewidth = 2.2) +
  geom_line(data = lines, color = "#C43C39", linewidth = 1.1) +
  facet_wrap(~process, nrow = 1) +
  scale_x_log10(labels = scales::label_number()) +
  scale_y_log10(labels = scales::label_number()) +
  scale_fill_viridis_c(trans = "log10", name = "Reach count") +
  labs(title = "Cumulative upstream metabolic flux by watershed area",
       subtitle = "Chaco HUC8 (14080106); July no-uparea predictions; 100% paired upstream coverage",
       x = expression("Cumulative upstream watershed area (km"^2*")"),
       y = expression("Cumulative upstream flux (g O"[2]*" d"^-1*")"),
       caption = "Red: continuous one-breakpoint log-log fit. Dashed: fitted breakpoint. Each reach contributes local flux and local catchment area once per upstream network.") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold"))
dir.create("figures", showWarnings = FALSE)
ggsave("figures/figure_3_chaco_allometry_segmented_hex.png",
       figure, width = 11, height = 5.8, dpi = 350, bg = "white")
ggsave("figures/figure_3_chaco_allometry_segmented_hex.pdf",
       figure, width = 11, height = 5.8, bg = "white")
cat("Chaco HUC8:", nrow(local), "paired-valid July reaches; two complete 287-point process panels.\n")
cat("Segmented log10(flux) ~ log10(watershed area) fits:\n")
print(fits |> select(process, n_reaches, breakpoint_km2,
                     slope_below, slope_above, r2))
