# Cluster HUC8 rolling slopes on one fully observed, shared area grid.
# Run from repository root: Rscript scripts/261211_cluster_rolling_huc8_allometry.R
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(cluster)
})

input <- "data/processed/07_no_uparea_huc08_allometry_input.rds"
output <- "figures/figure_3_rolling_huc8_trajectory_clusters.png"
window_width <- 1; step_size <- 0.1; min_reaches <- 20L
min_area_span <- 0.5; min_months <- 6L
min_grid_points <- 11L

# Same screened input, window rule, and monthly median as the rolling analysis.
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
  xy <- sums(a * y) - sx * sy / n
  data.table(grid = round(centers[xx > 0] / step_size),
             slope = xy[xx > 0] / xx[xx > 0])
}
monthly <- x[, rolling_fit(.SD), by = .(huc8, month, metabolism),
             .SDcols = c("log_area", "log_flux")]
huc <- monthly[, .(slope = median(slope), n_months = .N),
               by = .(huc8, metabolism, grid)][n_months >= min_months]

# Choose the contiguous grid maximizing complete HUC8 coverage across both
# processes; require at least one full decade of window centers.
wide <- dcast(huc, huc8 + metabolism ~ grid, value.var = "slope")
grid <- sort(as.integer(setdiff(names(wide), c("huc8", "metabolism"))))
choices <- rbindlist(lapply(seq_len(length(grid) - min_grid_points + 1L), function(i) {
  ends <- which(grid >= grid[i] + min_grid_points - 1L)
  if (!length(ends)) return(NULL)
  rbindlist(lapply(ends, function(j) {
    g <- grid[i:j]
    if (length(g) != g[length(g)] - g[1] + 1L) return(NULL)
    columns <- as.character(g)
    complete <- rowSums(!is.na(as.matrix(wide[, ..columns]))) == length(g)
    n <- wide[complete, .N, by = metabolism]
    if (nrow(n) != 2L) return(NULL)
    data.table(first = g[1], last = g[length(g)],
               n_min = min(n$N), n_total = sum(n$N))
  }))
}))
stopifnot(nrow(choices) > 0)
chosen <- choices[order(-n_min, -n_total, -(last - first))][1]
selected_grid <- seq(chosen$first, chosen$last)
huc <- huc[grid %in% selected_grid]
huc <- huc[huc[, .N, by = .(huc8, metabolism)][N == length(selected_grid)],
           on = .(huc8, metabolism)]
stopifnot(huc[, all(.N == length(selected_grid)), by = .(huc8, metabolism)]$V1)
message(sprintf("Shared centers: %.1f–%.1f log10(km2); complete HUC8s: ER %d, GPP %d",
                min(selected_grid) * step_size, max(selected_grid) * step_size,
                uniqueN(huc[metabolism == "ER"]$huc8),
                uniqueN(huc[metabolism == "GPP"]$huc8)))

cluster_one <- function(process) {
  w <- dcast(huc[metabolism == process], huc8 ~ grid, value.var = "slope")
  z <- as.matrix(w[, -"huc8"])
  distance <- dist(z)
  tree <- hclust(distance, method = "ward.D2")
  ks <- 2:min(6L, nrow(z) - 1L)
  scores <- sapply(ks, function(k)
    mean(silhouette(cutree(tree, k), distance)[, "sil_width"]))
  list(huc8 = w$huc8, tree = tree,
       scores = data.table(metabolism = process, k = ks, silhouette = scores))
}
fits <- lapply(c("ER", "GPP"), cluster_one)
scores <- rbindlist(lapply(fits, `[[`, "scores"))
selection <- scores[, .(mean_silhouette = mean(silhouette)), by = k][
  order(-mean_silhouette, k)][1]
k <- selection$k
message("Mean silhouette by k:")
print(scores[, .(mean_silhouette = mean(silhouette)), by = k][order(k)])
message("Selected k = ", k)
members <- rbindlist(lapply(seq_along(fits), function(i) {
  fit <- fits[[i]]
  data.table(huc8 = fit$huc8, metabolism = c("ER", "GPP")[i],
             cluster = cutree(fit$tree, k))
}))
huc <- merge(huc, members, by = c("huc8", "metabolism"))
huc[, `:=`(area_km2 = 10^(grid * step_size),
           cluster = factor(cluster, levels = seq_len(k)))]
summary <- huc[, .(median = median(slope), q25 = quantile(slope, .25),
                   q75 = quantile(slope, .75)),
               by = .(metabolism, cluster, grid, area_km2)]
sizes <- unique(huc[, .(huc8, metabolism, cluster)])[
  , .(n = .N), by = .(metabolism, cluster)]
sizes[, label := sprintf("n = %s (%.1f%%)", n,
                         100 * n / sum(n)), by = metabolism]
summary <- merge(summary, sizes, by = c("metabolism", "cluster"))
labels <- summary[grid == min(selected_grid)]
colors <- setNames(grDevices::hcl.colors(k, "Dark 3"), as.character(seq_len(k)))
figure <- ggplot() +
  geom_hline(yintercept = 1, linetype = "dashed", color = "#666666",
             linewidth = 0.4) +
  geom_ribbon(data = summary, aes(area_km2, ymin = q25, ymax = q75,
                                  fill = cluster), alpha = 0.22) +
  geom_line(data = huc, aes(area_km2, slope, group = huc8),
            color = "#344454", alpha = 0.1, linewidth = 0.35) +
  geom_line(data = summary, aes(area_km2, median, color = cluster),
            linewidth = 1.25) +
  geom_text(data = labels, aes(area_km2, Inf, label = label),
            hjust = -0.05, vjust = 1.35, size = 3, color = "#28343B") +
  facet_grid(cluster ~ metabolism) +
  scale_x_log10(labels = scales::label_number(big.mark = ",")) +
  scale_color_manual(values = colors, guide = "none") +
  scale_fill_manual(values = colors, guide = "none") +
  labs(x = expression("Upstream watershed area (km"^2*")"),
       y = "Rolling log–log slope",
       caption = sprintf("Ward.D2 on raw slopes; shared %.1f–%.1f log10(km²) centers, complete coverage. k=%d maximizes mean silhouette (%.2f); clusters describe continuous trajectories, not proven discrete types.",
                         min(selected_grid) * step_size, max(selected_grid) * step_size,
                         k, selection$mean_silhouette)) +
  theme_classic(base_size = 11) +
  theme(strip.background = element_rect(fill = "#F1F3F3", color = NA),
        strip.text = element_text(face = "bold"),
        panel.grid.major.y = element_line(color = "#E7EAEB", linewidth = .3),
        plot.caption = element_text(hjust = 0, size = 8),
        panel.spacing = grid::unit(.8, "lines"))
ggsave(output, figure, width = 11, height = 2.35 * k + 1.4,
       dpi = 350, bg = "white")
