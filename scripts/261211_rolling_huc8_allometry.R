# Rolling HUC8 allometry from the screened input used by segmented fits.
# Run from repository root: Rscript scripts/261211_rolling_huc8_allometry.R
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

input <- "data/processed/07_no_uparea_huc08_allometry_input.rds"
output <- "figures/figure_3_rolling_huc8_allometry.png"
window_width <- 1       # log10(km2)
step_size <- 0.1         # log10(km2)
min_reaches <- 20L
min_area_span <- 0.5     # observed log10 area range inside a window
min_months <- 6L

x <- as.data.table(readRDS(input))[
  , .(huc8 = as.character(huc), month, metabolism = metabolism_metric,
      log_area = log10(cumulative_area_km2),
      log_flux = log10(cumulative_flux_g_o2_d))]
stopifnot(x[, all(is.finite(log_area) & is.finite(log_flux))])

rolling_fit <- function(d) {
  setorder(d, log_area)
  a <- d$log_area; y <- d$log_flux
  centers <- seq(ceiling((min(a) + window_width / 2) / step_size),
                 floor((max(a) - window_width / 2) / step_size)) * step_size
  if (!length(centers)) return(NULL)
  lo <- findInterval(centers - window_width / 2, a, left.open = TRUE)
  hi <- findInterval(centers + window_width / 2, a)
  n <- hi - lo
  ok <- n >= min_reaches
  ok[ok] <- a[hi[ok]] - a[lo[ok] + 1L] >= min_area_span
  if (!any(ok)) return(NULL)
  lo <- lo[ok]; hi <- hi[ok]; n <- n[ok]; centers <- centers[ok]
  sums <- function(z) { s <- c(0, cumsum(z)); s[hi + 1L] - s[lo + 1L] }
  sx <- sums(a); sy <- sums(y)
  xx <- sums(a * a) - sx^2 / n
  yy <- sums(y * y) - sy^2 / n
  xy <- sums(a * y) - sx * sy / n
  valid <- xx > 0 & yy > 0
  data.table(log_center = centers[valid], slope = xy[valid] / xx[valid],
             r2 = pmin(1, pmax(0, xy[valid]^2 / (xx[valid] * yy[valid]))))
}

monthly <- x[, rolling_fit(.SD), by = .(huc8, month, metabolism),
             .SDcols = c("log_area", "log_flux")]
huc <- monthly[, .(slope = median(slope), n_months = .N),
               by = .(huc8, metabolism, log_center)][n_months >= min_months]
conus <- huc[, .(median = median(slope), q25 = quantile(slope, .25),
                 q75 = quantile(slope, .75), n_huc8 = .N),
             by = .(metabolism, log_center)]
stopifnot(nrow(conus) > 0)
huc[, area_km2 := 10^log_center]
conus[, area_km2 := 10^log_center]
setorder(huc, huc8, metabolism, log_center)
huc[, run := cumsum(c(TRUE, diff(log_center) > step_size + 1e-8)),
    by = .(huc8, metabolism)]

# Count labels at the nearest available center to each decade, per facet.
count_labels <- conus[abs(log_center - round(log_center)) < 1e-8]
count_labels[, label := paste0("n=", n_huc8)]
process_colors <- c(GPP = "#187C79", ER = "#B45F35")
figure <- ggplot() +
  geom_hline(yintercept = 1, linetype = "dashed", color = "#666666",
             linewidth = 0.45) +
  geom_ribbon(data = conus, aes(area_km2, ymin = q25, ymax = q75,
                                group = metabolism, fill = metabolism),
              alpha = 0.18, color = NA) +
  geom_line(data = huc, aes(area_km2, slope, group = interaction(huc8, run)),
            color = "#344454", alpha = 0.09, linewidth = 0.35) +
  geom_line(data = conus, aes(area_km2, median, color = metabolism),
            linewidth = 1.25) +
  geom_text(data = count_labels, aes(area_km2, -Inf, label = label),
            vjust = -0.5, size = 2.8, color = "#344454", show.legend = FALSE) +
  facet_wrap(~metabolism, nrow = 1) +
  scale_x_log10(labels = scales::label_number(big.mark = ",")) +
  scale_color_manual(values = process_colors, guide = "none") +
  scale_fill_manual(values = process_colors, guide = "none") +
  labs(x = expression("Upstream watershed area (km"^2*")"),
       y = "Rolling log–log slope",
       caption = "Window: 1 log10 unit; step: 0.1. HUC8 curves: median of ≥6 months. Shading: HUC8 IQR. Labels: contributing HUC8s at decade centers.") +
  theme_classic(base_size = 12) +
  theme(strip.background = element_rect(fill = "#F1F3F3", color = NA),
        strip.text = element_text(face = "bold", size = 13),
        panel.grid.major.y = element_line(color = "#E5E8E9", linewidth = 0.3),
        plot.caption = element_text(hjust = 0, size = 9),
        panel.spacing = grid::unit(1.1, "lines"))
ggsave(output, figure, width = 12, height = 5.6, dpi = 350, bg = "white")
print(conus[, .(n_centers = .N, max_huc8 = max(n_huc8)), by = metabolism])
