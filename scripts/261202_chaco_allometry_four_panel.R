# Four-panel Chaco allometry figure, following the supplied slide layout.
# Run from the repository root: Rscript scripts/261202_chaco_allometry_four_panel.R
# Conceptual slopes illustrate F = c A^d (Wollheim et al. 2022,
# https://doi.org/10.1038/s41467-022-28630-z); they are not fitted estimates.

suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(patchwork)
  library(hexbin)
})
source("scripts/261120_fig3_complete_huc8_network_bridge.R")
source("scripts/261120_chaco_allometry_segmented_hex.R")

# Select reaches near the original eight log-spaced watershed areas, favoring
# separate branches when multiple candidate reaches have similar areas.
# Keep the largest, terminal network fixed as number 8.
targets <- selected$watershed_km2
river_xy <- st_coordinates(st_centroid(st_geometry(river)))
candidate_xy <- tibble(downstream_comid = river$comid,
                       map_x = river_xy[, 1], map_y = river_xy[, 2])
network_spatial <- network |>
  left_join(candidate_xy, by = c("downstream_comid" = "downstream_comid"))
stopifnot(nrow(network_spatial) == nrow(network),
          !anyNA(network_spatial$map_x))
map_span <- sqrt(diff(range(network_spatial$map_x))^2 +
                   diff(range(network_spatial$map_y))^2)
chosen <- character(8)
chosen[8] <- selected$downstream_comid[8]
for (i in 7:1) {
  candidates <- network_spatial |>
    filter(!downstream_comid %in% chosen,
           abs(log10(watershed_km2 / targets[i])) <= .18)
  if (!nrow(candidates)) stop("No map candidate near target area ", targets[i])
  already <- network_spatial |>
    filter(downstream_comid %in% chosen)
  candidates$min_spatial_distance <- vapply(seq_len(nrow(candidates)), function(j) {
    min(sqrt((candidates$map_x[j] - already$map_x)^2 +
               (candidates$map_y[j] - already$map_y)^2)) / map_span
  }, numeric(1))
  candidates$selection_score <- candidates$min_spatial_distance -
    .16 * abs(log10(candidates$watershed_km2 / targets[i])) / .18
  chosen[i] <- candidates$downstream_comid[which.max(candidates$selection_score)]
}
selected <- network_spatial |>
  filter(downstream_comid %in% chosen) |>
  mutate(label = as.character(match(downstream_comid, chosen))) |>
  arrange(as.integer(label))
stopifnot(nrow(selected) == 8L,
          all(diff(selected$watershed_km2) > 0))
membership <- lookup |>
  inner_join(selected |> select(downstream_comid, label),
             by = "downstream_comid", relationship = "many-to-one") |>
  group_by(upstream_comid) |>
  summarise(network = min(as.integer(label)), .groups = "drop")
river <- river |>
  select(comid) |>
  left_join(membership, by = c("comid" = "upstream_comid")) |>
  mutate(network = factor(replace_na(as.character(network), "Outside 8"),
                          levels = c("Outside 8", as.character(8:1))))
outlets <- river |>
  filter(comid %in% chosen) |>
  left_join(selected |> select(comid = downstream_comid, label), by = "comid") |>
  mutate(geometry = st_line_sample(geometry, sample = 1))
map <- ggplot() +
  geom_sf(data = boundary, fill = "#F7F8F7", color = "#B8C1C6", linewidth = .5) +
  geom_sf(data = river, aes(color = network), linewidth = 1.2,
          show.legend = FALSE) +
  geom_sf(data = outlets, color = "#202F3A", fill = "white",
          shape = 21, size = 5, stroke = .8) +
  geom_sf_text(data = outlets, aes(label = label), size = 3.2,
               fontface = "bold") +
  scale_color_manual(values = c("Outside 8" = "#D2D9DC",
                                setNames(colorRampPalette(c("#17717E", "#B9D9D2"))(8),
                                         as.character(1:8)))) +
  coord_sf(datum = NA) +
  theme_void(base_size = 11)

# The numbers are the same network identifiers in the map and empirical plots.
highlight <- points |>
  inner_join(selected |> select(downstream_comid, label),
             by = "downstream_comid", relationship = "many-to-one")
stopifnot(nrow(highlight) == 16L)

ink <- "#20343D"
panel_theme <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "#E9EEEF", linewidth = .25),
        plot.title = element_text(face = "bold", size = 13, color = ink),
        axis.title = element_text(size = 10, color = ink),
        plot.margin = margin(9, 11, 9, 11))
area_label <- expression("Cumulative upstream watershed area (km"^2*")")
flux_label <- expression("Cumulative upstream flux (g O"[2]*" d"^-1*")")
x_limits <- c(20, 15000)
y_limits <- c(100, 2e8)

a <- map +
  labs(title = "a  |  Chaco watershed networks", subtitle = NULL,
       caption = NULL) +
  theme(plot.title = element_text(face = "bold", size = 13, color = ink),
        plot.margin = margin(9, 11, 9, 11))

# Equal flux at 1 km2 keeps the three theoretical relationships separated
# across the displayed area range while comparing only their exponents.
theory <- tidyr::crossing(
  area = 10^seq(log10(20), log10(15000), length.out = 220),
  relationship = c("Sublinear", "Linear", "Superlinear")) |>
  mutate(exponent = case_when(relationship == "Sublinear" ~ 0.75,
                              relationship == "Linear" ~ 1,
                              TRUE ~ 1.25),
         flux = 1e3 * area^exponent,
         relationship = factor(relationship,
                               levels = c("Sublinear", "Linear", "Superlinear")))
theory_colors <- c(Sublinear = "#78639B", Linear = "black",
                   Superlinear = "#167E88")
theory_numbers <- tidyr::crossing(
  area = selected$watershed_km2,
  relationship = factor(c("Sublinear", "Linear", "Superlinear"),
                        levels = c("Sublinear", "Linear", "Superlinear"))) |>
  mutate(label = as.character(match(area, selected$watershed_km2)),
         exponent = case_when(relationship == "Sublinear" ~ .75,
                              relationship == "Linear" ~ 1,
                              TRUE ~ 1.25),
         flux = 1e3 * area^exponent)
b <- ggplot(theory, aes(area, flux, color = relationship,
                        linetype = relationship)) +
  geom_line(linewidth = 1.2) +
  geom_point(data = theory_numbers,
             aes(area, flux, fill = relationship), inherit.aes = FALSE,
             shape = 21, color = "white", stroke = .5, size = 3.2,
             show.legend = FALSE) +
  geom_text(data = theory_numbers, aes(area, flux, label = label),
            inherit.aes = FALSE, color = "white", fontface = "bold",
            size = 2.1, show.legend = FALSE) +
  scale_color_manual(values = theory_colors, name = "Scaling") +
  scale_fill_manual(values = theory_colors, guide = "none") +
  scale_linetype_manual(values = c(Sublinear = "dotted", Linear = "dashed",
                                  Superlinear = "solid"), name = "Scaling") +
  scale_x_log10(limits = x_limits, breaks = c(30, 100, 1000, 10000),
                labels = scales::label_number(big.mark = ",")) +
  scale_y_log10(limits = y_limits, breaks = 10^(2:8),
                labels = scales::label_number(scale_cut = scales::cut_si(""))) +
  labs(title = "b  |  Possible scaling relationships",
       x = area_label, y = flux_label) +
  panel_theme +
  theme(legend.position = c(.04, .97), legend.justification = c(0, 1),
        legend.background = element_rect(fill = scales::alpha("white", .9),
                                         color = NA),
        legend.title = element_blank())

make_empirical <- function(process_name, letter, color) {
  d <- filter(points, process == process_name)
  fit_line <- filter(lines, process == process_name)
  fit <- filter(fits, process == process_name)
  chosen <- filter(highlight, process == process_name)
  # Slope-1 reference passes through the segmented fit at its breakpoint.
  anchor <- 10^(fit$intercept + fit$slope_below *
                  log10(fit$breakpoint_km2))
  reference <- tibble(cumulative_watershed_km2 = fit_line$cumulative_watershed_km2,
                      cumulative_flux_g_o2_d = anchor *
                        fit_line$cumulative_watershed_km2 / fit$breakpoint_km2)
  ggplot(d, aes(cumulative_watershed_km2, cumulative_flux_g_o2_d)) +
    geom_hex(bins = 32) +
    geom_line(data = reference, color = "black", linetype = "dashed",
              linewidth = .8) +
    geom_vline(xintercept = fit$breakpoint_km2, linetype = "dashed",
               color = "#8A969B", linewidth = .55) +
    geom_line(data = fit_line, color = "white", linewidth = 2.6) +
    geom_line(data = fit_line, color = color, linewidth = 1.2) +
    geom_point(data = chosen, shape = 21, fill = color, color = "white",
               stroke = .75, size = 4.5) +
    geom_text(data = chosen, aes(label = label), color = "white",
              fontface = "bold", size = 2.7) +
    scale_x_log10(limits = x_limits, breaks = c(30, 100, 1000, 10000),
                  labels = scales::label_number(big.mark = ",")) +
    scale_y_log10(limits = y_limits, breaks = 10^(2:8),
                  labels = scales::label_number(scale_cut = scales::cut_si(""))) +
    scale_fill_viridis_c(trans = "log10", name = "Reach count",
                         option = "C", limits = c(1, 10),
                         guide = guide_colorbar(barheight = grid::unit(28, "mm"))) +
    labs(title = paste0(letter, "  |  ", process_name),
         x = area_label, y = flux_label) +
    panel_theme +
    theme(legend.position = "right")
}
c <- make_empirical("ER", "c", "#CF7241")
d <- make_empirical("GPP", "d", "#287CA1")

figure <- (a | b) / (c | d) +
  plot_layout(heights = c(1.04, 1))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/figure_3_chaco_allometry_four_panel.png", figure,
       width = 13, height = 10.5, dpi = 350, bg = "white")
ggsave("figures/figure_3_chaco_allometry_four_panel.pdf", figure,
       width = 13, height = 10.5, bg = "white")
