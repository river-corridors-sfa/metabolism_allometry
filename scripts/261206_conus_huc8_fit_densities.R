# CONUS distributions of HUC8-specific segmented allometry fits.
# Run from repository root: Rscript scripts/261206_conus_huc8_fit_densities.R
# Each successful pooled-month fit contributes one observation per HUC8/process.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

fit_path <- "figures/figure_3_no_uparea_huc8_breakpoint_fits.csv"
out_path <- "figures/figure_conus_huc8_fit_densities.png"
stopifnot(file.exists(fit_path))
fits <- fread(fit_path, colClasses = list(character = "huc8"))
stopifnot(!anyDuplicated(fits[, .(huc8, metabolism)]),
          all(c("breakpoint_km2", "slope_below", "slope_above", "status") %in%
                names(fits)))
fits <- fits[status == "ok" & is.finite(breakpoint_km2) &
               breakpoint_km2 > 0 & is.finite(slope_below) &
               is.finite(slope_above)]
stopifnot(setequal(fits$metabolism, c("ER", "GPP")))
fits[, metabolism := factor(metabolism, levels = c("ER", "GPP"))]
print(fits[, .(n_huc8 = .N), by = metabolism])

panel_theme <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "#E9EDEF", linewidth = 0.3),
        strip.background = element_rect(fill = "#F2F4F5", color = "#BEC8CC"),
        strip.text = element_text(face = "bold", size = 13),
        axis.title = element_text(size = 11),
        plot.margin = margin(5, 7, 5, 7))

density_row <- function(variable, x_label, reference = NULL, log_x = FALSE) {
  d <- copy(fits)
  d[, value := get(variable)]
  summaries <- d[, .(minimum = min(value), median = median(value),
                     maximum = max(value)), by = metabolism]
  format_value <- if (log_x) {
    function(x) scales::number(x, accuracy = 1, big.mark = ",")
  } else {
    function(x) scales::number(x, accuracy = 0.01)
  }
  summaries[, label := paste0("Min  ", format_value(minimum),
                              "\nMedian  ", format_value(median),
                              "\nMax  ", format_value(maximum))]
  p <- ggplot(d, aes(value)) +
    geom_density(fill = "#2779AC", color = "#175B83", alpha = 0.25,
                 linewidth = 0.85, adjust = 1.05) +
    geom_text(data = summaries, aes(x = Inf, y = Inf, label = label),
              inherit.aes = FALSE, hjust = 1.05, vjust = 1.15,
              lineheight = 1.1, size = 3.3, color = "#24343C") +
    facet_wrap(~metabolism, nrow = 1) +
    labs(x = x_label, y = "Density") +
    panel_theme
  if (!is.null(reference)) {
    p <- p + geom_vline(xintercept = reference, color = "black",
                        linetype = "dashed", linewidth = 0.65)
  }
  if (log_x) {
    p <- p + scale_x_log10(
      breaks = c(20, 50, 100, 200, 500, 1000),
      labels = scales::label_number(big.mark = ","))
  }
  p
}

breakpoint_row <- density_row(
  "breakpoint_km2", expression("Breakpoint area (km"^2*")"), log_x = TRUE
)
lower_row <- density_row("slope_below", "Lower log-log slope", 1)
upper_row <- density_row("slope_above", "Upper log-log slope", 1)

figure <- breakpoint_row / lower_row / upper_row +
  plot_layout(heights = c(1, 1, 1))
ggsave(out_path, figure, width = 10, height = 10, dpi = 350, bg = "white")
