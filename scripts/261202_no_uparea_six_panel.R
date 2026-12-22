# Six-panel pooled allometry plus monthly Level I ecoregion fit distributions.
# Run from repository root: Rscript scripts/261202_no_uparea_six_panel.R
suppressPackageStartupMessages({
  library(data.table)
  library(segmented)
  library(ggplot2)
  library(patchwork)
  library(hexbin)
})

input_path <- "data/processed/07_no_uparea_huc08_allometry_input.rds"
key_path <- "data/processed/04c_no_uparea_comid_huc08_key.rds"
fit_path <- "figures/12_no_uparea_er_gpp_area_segmented_fit.csv"
monthly_path <- "figures/figure_3_no_uparea_monthly_l1_segmented_fits.csv"
out_base <- "figures/figure_3_no_uparea_six_panel"
stopifnot(file.exists(input_path), file.exists(key_path), file.exists(fit_path))

raw <- as.data.table(readRDS(input_path))
obs <- raw[, .(comid = as.character(downstream_comid), month,
               metabolism = metabolism_metric, area = cumulative_area_km2,
               flux = cumulative_flux_g_o2_d,
               pct_area_missing, pct_metabolism_missing)]
rm(raw)
stopifnot(obs[, all(is.finite(area) & area > 0 & is.finite(flux) & flux > 0)],
          obs[, all(pct_area_missing < 10 & pct_metabolism_missing < 10)],
          !anyDuplicated(obs[, .(comid, month, metabolism)]))
key <- as.data.table(readRDS(key_path))[, .(comid = as.character(comid),
                                            ecoregion = l1_ecoregion)]
stopifnot(!anyDuplicated(key$comid))
obs <- merge(obs, key, by = "comid", all.x = TRUE, sort = FALSE)
obs[, `:=`(log_area = log10(area), log_flux = log10(flux))]

# Each density observation is one monthly fit within a Level I ecoregion.
# Refit from the same full no-uparea observations used in the pooled hex panels.
if (file.exists(monthly_path)) {
  monthly <- fread(monthly_path)
} else {
  fit_month <- function(p) {
    answer <- data.table(month = p$month[1], metabolism = p$metabolism[1],
                         ecoregion = p$ecoregion[1], n = nrow(p),
                         breakpoint_km2 = NA_real_, slope_above = NA_real_,
                         status = "ok")
    if (nrow(p) < 30L || uniqueN(p$log_area) < 10L) {
      answer$status <- "insufficient_data"
      return(answer)
    }
    fit <- tryCatch(suppressWarnings(segmented(
      lm(log_flux ~ log_area, data = p), seg.Z = ~ log_area,
      psi = list(log_area = median(p$log_area)))), error = function(e) NULL)
    if (is.null(fit)) {
      answer$status <- "fit_failed"
      return(answer)
    }
    bp <- 10^unname(fit$psi[1, "Est."])
    slopes <- as.numeric(slope(fit)$log_area[, "Est."])
    if (!is.finite(bp) || length(slopes) != 2L || any(!is.finite(slopes))) {
      answer$status <- "invalid_fit"
      return(answer)
    }
    above <- p$area > bp
    if (sum(above) < 10L || sum(!above) < 10L ||
        uniqueN(p$area[above]) < 5L || uniqueN(p$area[!above]) < 5L) {
      answer$status <- "insufficient_side_data"
      return(answer)
    }
    answer$breakpoint_km2 <- bp
    answer$slope_above <- slopes[2]
    answer
  }
  eligible <- obs[!is.na(ecoregion) & nzchar(ecoregion) & month %in% 1:12]
  groups <- split(eligible, by = c("metabolism", "ecoregion", "month"),
                  keep.by = TRUE)
  monthly <- rbindlist(lapply(groups, fit_month), use.names = TRUE)
  fwrite(monthly, monthly_path)
}
valid <- monthly[status == "ok" & is.finite(slope_above) &
                   is.finite(breakpoint_km2) & breakpoint_km2 > 0]
stopifnot(valid[, uniqueN(metabolism)] == 2L)
message("Monthly fits: ", nrow(valid), " successful of ", nrow(monthly))
print(valid[, .N, by = .(metabolism, ecoregion)][order(metabolism, ecoregion)])

pooled <- fread(fit_path)
stopifnot(setequal(pooled$metabolism, c("ER", "GPP")))
pooled[, metabolism := factor(metabolism, levels = c("ER", "GPP"))]
obs[, metabolism := factor(metabolism, levels = c("ER", "GPP"))]
valid[, metabolism := factor(metabolism, levels = c("ER", "GPP"))]
regions <- sort(unique(valid$ecoregion))
region_colors <- setNames(scales::hue_pal(l = 55, c = 100)(length(regions)), regions)

base_theme <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#E7EBED", linewidth = .25),
        plot.title = element_text(face = "bold", size = 12),
        plot.margin = margin(7, 9, 7, 9))

top_panel <- function(metric, tag) {
  p <- obs[metabolism == metric]
  f <- pooled[metabolism == metric]
  bp_log <- log10(f$breakpoint_km2)
  hinge <- pmax(0, p$log_area - bp_log)
  intercept <- mean(p$log_flux - f$slope_below_breakpoint * p$log_area -
                      (f$slope_above_breakpoint - f$slope_below_breakpoint) * hinge)
  xs <- seq(min(p$log_area), max(p$log_area), length.out = 400)
  fitted <- data.table(area = 10^xs,
                       flux = 10^(intercept + f$slope_below_breakpoint * xs +
                         (f$slope_above_breakpoint - f$slope_below_breakpoint) *
                         pmax(0, xs - bp_log)))
  anchor <- 10^(intercept + f$slope_below_breakpoint * bp_log)
  reference <- data.table(area = 10^xs,
                          flux = anchor * 10^xs / f$breakpoint_km2)
  ggplot(p, aes(area, flux)) +
    geom_hex(bins = 65) +
    geom_line(data = reference, aes(area, flux), inherit.aes = FALSE,
              color = "black", linetype = "dashed", linewidth = .65) +
    geom_vline(xintercept = f$breakpoint_km2, linetype = "dashed",
               color = "grey70", linewidth = .65) +
    geom_line(data = fitted, aes(area, flux), inherit.aes = FALSE,
              color = "white", linewidth = 1.7) +
    geom_line(data = fitted, aes(area, flux), inherit.aes = FALSE,
              color = "#253746", linewidth = .85) +
    annotate("text", x = f$breakpoint_km2 * 1.08,
             y = as.numeric(quantile(p$flux, .90)),
             label = paste0(round(f$breakpoint_km2), " km²"),
             hjust = 0, size = 3.2, color = "#454545") +
    scale_x_log10(labels = scales::label_number_auto()) +
    scale_y_log10(labels = scales::label_number_auto()) +
    scale_fill_viridis_c(option = "D", trans = "log10",
                         name = "Reach-month count") +
    labs(title = paste0(tag, "  |  ", metric),
         x = expression("Cumulative upstream area (km"^2*")"),
         y = expression("Cumulative flux (g O"[2]*" d"^-1*")")) +
    base_theme + theme(legend.position = if (metric == "GPP") "right" else "none")
}

density_panel <- function(metric, variable, tag, show_legend = FALSE) {
  d <- valid[metabolism == metric]
  counts <- d[, .N, by = ecoregion]
  d <- d[ecoregion %in% counts[N >= 3L, ecoregion]]
  stopifnot(nrow(d) > 0L)
  d[, plot_value := if (variable == "breakpoint_km2") log10(breakpoint_km2)
                   else slope_above]
  plot <- ggplot(d, aes(plot_value, colour = ecoregion, fill = ecoregion)) +
    geom_density(alpha = .13, linewidth = .7, adjust = 1.1) +
    scale_colour_manual(values = region_colors, name = "Level I ecoregion") +
    scale_fill_manual(values = region_colors, name = "Level I ecoregion") +
    labs(title = paste0(tag, "  |  ", if (variable == "breakpoint_km2")
                        "Breakpoint area" else "Slope above breakpoint"),
         x = if (variable == "breakpoint_km2")
           expression("Breakpoint area (km"^2*")")
           else "Log-log slope above breakpoint",
         y = "Density") +
    base_theme +
    theme(legend.position = if (show_legend) "right" else "none")
  if (variable == "breakpoint_km2") {
    plot <- plot + scale_x_continuous(
      limits = log10(c(20, 300)),
      breaks = log10(c(30, 50, 75, 100, 150, 200)),
      labels = c(30, 50, 75, 100, 150, 200))
  } else {
    plot <- plot + geom_vline(xintercept = 1, linetype = "dashed",
                              color = "#555555", linewidth = .5)
  }
  plot
}

figure <- (top_panel("ER", "a") | top_panel("GPP", "b")) /
  (density_panel("ER", "slope_above", "c") |
     density_panel("GPP", "slope_above", "d", TRUE)) /
  (density_panel("ER", "breakpoint_km2", "e") |
     density_panel("GPP", "breakpoint_km2", "f")) +
  plot_layout(heights = c(2, 1, 1)) +
  plot_annotation(caption = paste(
    "Top: full 07 no-uparea input; <10% missing upstream area and metabolism coverage.",
    "Black dashed: log–log slope 1, anchored at each pooled breakpoint.",
    "Lower rows: one fit per ecoregion and month; density uses successful fits only."))
ggsave(paste0(out_base, ".png"), figure, width = 15.5, height = 12,
       dpi = 300, bg = "white")
ggsave(paste0(out_base, ".pdf"), figure, width = 15.5, height = 12,
       bg = "white")
