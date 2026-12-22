# HUC8-specific pooled-month segmented breakpoints from the full no-uparea 07
# input. Run from repository root: Rscript scripts/261202_no_uparea_huc8_breakpoint_maps.R
suppressPackageStartupMessages({
  library(data.table)
  library(sf)
  library(ggplot2)
  library(rnaturalearth)
})

input_path <- "data/processed/07_no_uparea_huc08_allometry_input.rds"
boundary_path <- "data/processed/04c_huc08_boundaries.gpkg"
fit_path <- "figures/figure_3_no_uparea_huc8_breakpoint_fits.csv"
out_base <- "figures/figure_3_no_uparea_huc8_breakpoint_conus_maps"
stopifnot(file.exists(input_path), file.exists(boundary_path))

if (file.exists(fit_path)) {
  fits <- fread(fit_path, colClasses = list(character = "huc8"))
} else {
  x <- as.data.table(readRDS(input_path))[
    , .(huc8 = as.character(huc), metabolism = metabolism_metric,
        area = cumulative_area_km2, flux = cumulative_flux_g_o2_d,
        pct_area_missing, pct_metabolism_missing)]
  stopifnot(x[, all(is.finite(area) & area > 0 &
                      is.finite(flux) & flux > 0 &
                      pct_area_missing < 10 & pct_metabolism_missing < 10)])
  x[, `:=`(log_area = log10(area), log_flux = log10(flux))]
  x[, c("pct_area_missing", "pct_metabolism_missing") := NULL]

  # One continuous hinge in log-log space. The searched breakpoint stays
  # inside the central 10-90% of observed areas and must have observations
  # on both sides. This is the same model family as the pooled figure.
  fit_one <- function(p) {
    ans <- data.table(huc8 = p$huc8[1], metabolism = p$metabolism[1],
                      n_reach_months = nrow(p),
                      n_distinct_areas = uniqueN(p$log_area),
                      breakpoint_km2 = NA_real_, slope_below = NA_real_,
                      slope_above = NA_real_, n_below = NA_integer_,
                      n_above = NA_integer_, status = "ok")
    if (nrow(p) < 30L || ans$n_distinct_areas < 10L ||
        diff(range(p$log_area)) < 1) {
      ans$status <- "insufficient_total_data"
      return(ans)
    }
    xx <- p$log_area
    yy <- p$log_flux
    objective <- function(cut) {
      fit <- lm.fit(cbind(1, xx, pmax(0, xx - cut)), yy)
      sum(fit$residuals^2)
    }
    limits <- unname(quantile(xx, c(.1, .9)))
    if (diff(limits) <= 0) {
      ans$status <- "no_breakpoint_range"
      return(ans)
    }
    opt <- tryCatch(optimize(objective, interval = limits),
                    error = function(e) NULL)
    if (is.null(opt)) {
      ans$status <- "fit_failed"
      return(ans)
    }
    cut <- opt$minimum
    below <- xx <= cut
    ans$n_below <- sum(below)
    ans$n_above <- sum(!below)
    if (ans$n_below < 10L || ans$n_above < 10L ||
        uniqueN(xx[below]) < 5L || uniqueN(xx[!below]) < 5L) {
      ans$status <- "insufficient_side_data"
      return(ans)
    }
    fit <- lm.fit(cbind(1, xx, pmax(0, xx - cut)), yy)
    co <- fit$coefficients
    if (any(!is.finite(co))) {
      ans$status <- "invalid_fit"
      return(ans)
    }
    ans$breakpoint_km2 <- 10^cut
    ans$slope_below <- co[2]
    ans$slope_above <- co[2] + co[3]
    ans
  }
  groups <- split(x, by = c("huc8", "metabolism"), keep.by = TRUE)
  fits <- rbindlist(lapply(groups, fit_one), use.names = TRUE)
  setorder(fits, huc8, metabolism)
  fwrite(fits, fit_path)
}

boundaries <- st_read(boundary_path, quiet = TRUE) |>
  dplyr::mutate(huc8 = as.character(huc8)) |>
  dplyr::select(huc8) |>
  st_transform(5070)
stopifnot(!anyDuplicated(boundaries$huc8),
          all(fits$huc8 %in% boundaries$huc8))
map_values <- data.table::CJ(huc8 = boundaries$huc8,
                             metabolism = c("ER", "GPP"))
map_values <- merge(map_values,
                    fits[, .(huc8, metabolism, breakpoint_km2, status)],
                    by = c("huc8", "metabolism"), all.x = TRUE, sort = FALSE)
map_values[is.na(status), status := "no_observations"]
mapped <- merge(boundaries, as.data.frame(map_values), by = "huc8",
                all.x = TRUE, sort = FALSE)
mapped$metabolism <- factor(mapped$metabolism, levels = c("ER", "GPP"))

conus <- rnaturalearth::ne_states(
  country = "United States of America", returnclass = "sf") |>
  dplyr::filter(!postal %in% c("AK", "HI", "PR")) |>
  st_transform(5070) |>
  dplyr::summarise(geometry = st_union(geometry))
extent <- st_bbox(conus)
range_ok <- range(fits$breakpoint_km2[fits$status == "ok"])
message("Successful HUC8 fits by process:")
print(fits[, .(n_ok = sum(status == "ok"), n_attempted = .N), by = metabolism])

figure <- ggplot() +
  geom_sf(data = conus, fill = "#F0F2F1", color = NA) +
  geom_sf(data = mapped, aes(fill = breakpoint_km2),
          color = "#E3E8E6", linewidth = .04) +
  geom_sf(data = conus, fill = NA, color = "#5E6A70", linewidth = .3) +
  facet_wrap(~metabolism, nrow = 1) +
  scale_fill_viridis_c(option = "C", direction = -1, trans = "log10",
                       limits = range_ok, na.value = "#D5D9D7",
                       labels = scales::label_number(big.mark = ","),
                       name = expression("HUC8 breakpoint (km"^2*")")) +
  coord_sf(crs = st_crs(5070), xlim = extent[c("xmin", "xmax")],
           ylim = extent[c("ymin", "ymax")], expand = FALSE, datum = NA) +
  labs(title = "HUC8-specific breakpoint area across CONUS",
       caption = paste(
         "One pooled-month log-log segmented fit per HUC8 and process from the full no-uparea 07 input.",
         "Gray HUC8s lack a supported fit. Color uses a shared log scale.")) +
  theme_void(base_size = 11) +
  theme(strip.text = element_text(face = "bold", size = 15),
        plot.title = element_text(face = "bold", size = 15),
        plot.caption = element_text(size = 9, hjust = 0),
        plot.margin = margin(10, 10, 10, 10), legend.position = "bottom") +
  guides(fill = guide_colorbar(barwidth = grid::unit(85, "mm"),
                               barheight = grid::unit(5, "mm")))
ggsave(paste0(out_base, ".png"), figure, width = 15, height = 6.7,
       dpi = 350, bg = "white")
ggsave(paste0(out_base, ".pdf"), figure, width = 15, height = 6.7,
       bg = "white")
