# Standalone ER/GPP correlation matrices for HUC8 segmented-fit parameters.
# Run from repository root: Rscript scripts/261202_no_uparea_huc8_breakpoint_slope_correlations.R
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

input_path <- "figures/figure_3_no_uparea_huc8_breakpoint_fits.csv"
out_base <- "figures/figure_3_no_uparea_huc8_breakpoint_slope_correlations"
stopifnot(file.exists(input_path))
fits <- fread(input_path, colClasses = list(character = "huc8"))[
  status == "ok" & is.finite(breakpoint_km2) &
    is.finite(slope_below) & is.finite(slope_above),
  .(huc8, metabolism, breakpoint_km2, slope_below, slope_above)]
stopifnot(setequal(fits$metabolism, c("ER", "GPP")),
          !anyDuplicated(fits[, .(huc8, metabolism)]))

variables <- c("breakpoint_km2", "slope_below", "slope_above")
labels <- c(breakpoint_km2 = "Breakpoint area",
            slope_below = "Slope below",
            slope_above = "Slope above")
matrices <- rbindlist(lapply(c("ER", "GPP"), function(metric) {
  d <- fits[metabolism == metric]
  r <- cor(as.matrix(d[, ..variables]), method = "spearman")
  out <- as.data.table(as.table(r))
  setnames(out, c("V1", "V2", "N"),
           c("row_variable", "column_variable", "rho"))
  out[, `:=`(metabolism = metric, n_huc8 = nrow(d))]
  out
}))
setcolorder(matrices, c("metabolism", "row_variable", "column_variable",
                       "rho", "n_huc8"))
fwrite(matrices, paste0(out_base, ".csv"))

matrices[, row_label := factor(labels[row_variable],
                               levels = rev(unname(labels)))]
matrices[, column_label := factor(labels[column_variable],
                                  levels = unname(labels))]
matrices[, metabolism := factor(metabolism, levels = c("ER", "GPP"))]

figure <- ggplot(matrices, aes(column_label, row_label, fill = rho)) +
  geom_tile(color = "white", linewidth = 1.2) +
  geom_text(aes(label = sprintf("%.2f", rho)),
            size = 6, fontface = "bold", color = "#22313A") +
  facet_wrap(~metabolism, nrow = 1) +
  scale_fill_gradient2(low = "#477DA8", mid = "#F5F5F2",
                       high = "#C46D48", midpoint = 0,
                       limits = c(-1, 1), name = "Spearman rho") +
  coord_equal() +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(),
        strip.text = element_text(face = "bold", size = 15),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 11),
        axis.text.y = element_text(size = 11),
        plot.margin = margin(8, 8, 8, 8),
        legend.position = "right")

ggsave(paste0(out_base, ".png"), figure,
       width = 10.5, height = 4.8, dpi = 350, bg = "white")
ggsave(paste0(out_base, ".pdf"), figure,
       width = 10.5, height = 4.8, bg = "white")
print(matrices[row_variable != column_variable &
                 as.integer(row_label) < as.integer(column_label),
               .(metabolism, row_variable, column_variable, rho, n_huc8)])
