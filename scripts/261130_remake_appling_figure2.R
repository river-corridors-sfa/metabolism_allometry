# Remake Figure 2 from Appling et al. (2018), Scientific Data 5:180292.
# Run from the repository root:
#   Rscript scripts/261130_remake_appling_figure2.R
#
# Sources: https://doi.org/10.1038/sdata.2018.292
#          https://doi.org/10.5066/F70864KX
# Figure method: https://github.com/aappling-usgs/stream_metab_usa/blob/master/4_manuscript/code/fig_site_description.R
# The source script has an undefined `year_breaks` in cut(); bins below use
# the intended day breaks and explicitly retain the 61-day modeled site.

suppressPackageStartupMessages({
  library(sf)
  library(ggplot2)
  library(rnaturalearth)
  library(viridisLite)
})

raw_dir <- "data/raw/appling_source_assessments"
out_dir <- "figures/appling_paper_figure2"
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

site_path <- file.path(raw_dir, "site_data.tsv")
count_path <- file.path(raw_dir, "figure2_site_daily_counts.csv")
site_url <- paste0(
  "https://www.sciencebase.gov/catalog/file/get/59bff64be4b091459a5e098b?f=",
  "__disk__01%2F7a%2Fb0%2F017ab098602c222607bff7e3eb2b957063e032d9"
)
daily_url <- paste0(
  "https://www.sciencebase.gov/catalog/file/get/59eb9c0ae4b0026a55ffe389?f=",
  "__disk__d5%2F18%2Fb2%2Fd518b2568af904b39e6a50ad7dac81d168c07d82"
)

if (!file.exists(site_path)) {
  message("Downloading official USGS site data...")
  download.file(site_url, site_path, mode = "wb", quiet = TRUE)
}
sites <- read.delim(site_path, stringsAsFactors = FALSE)
stopifnot(nrow(sites) == 602L, !anyDuplicated(sites$site_name),
          !anyNA(sites$lat), !anyNA(sites$lon))

# The small count cache is included in this workspace. On a fresh checkout,
# derive it from the official 101 MB daily_predictions.zip release.
if (!file.exists(count_path)) {
  zip_path <- tempfile(fileext = ".zip")
  message("Downloading official USGS daily predictions (101 MB)...")
  download.file(daily_url, zip_path, mode = "wb", quiet = TRUE)
  stopifnot("daily_predictions.tsv" %in% unzip(zip_path, list = TRUE)$Name)
  con <- unz(zip_path, "daily_predictions.tsv", open = "r")
  header <- readLines(con, n = 1L, warn = FALSE)
  stopifnot(startsWith(header, "site_name\t"))
  n_daily <- integer(nrow(sites))
  repeat {
    lines <- readLines(con, n = 20000L, warn = FALSE)
    if (!length(lines)) break
    site_idx <- match(sub("\t.*$", "", lines), sites$site_name)
    if (anyNA(site_idx)) stop("Daily predictions contain an unknown site ID")
    n_daily <- n_daily + tabulate(site_idx, nbins = nrow(sites))
  }
  close(con)
  counts <- data.frame(site_name = sites$site_name,
                       n_daily_estimates = n_daily)
  write.csv(counts, count_path, row.names = FALSE)
  unlink(zip_path)
}
counts <- read.csv(count_path, colClasses = c("character", "integer"))
stopifnot(!anyDuplicated(counts$site_name),
          setequal(counts$site_name, sites$site_name))
sites$n_daily_estimates <- counts$n_daily_estimates[
  match(sites$site_name, counts$site_name)]
stopifnot(!anyNA(sites$n_daily_estimates),
          sum(sites$n_daily_estimates > 0L) == 356L,
          sum(sites$n_daily_estimates == 0L) == 246L,
          sum(sites$n_daily_estimates) == 490907L,
          min(sites$n_daily_estimates[sites$n_daily_estimates > 0L]) == 61L,
          max(sites$n_daily_estimates) == 3296L)

sites$modeled <- sites$n_daily_estimates > 0L
sites$region <- ifelse(sites$lat > 50 & sites$lon < -130, "AK",
                       ifelse(sites$lat < 25, "PR", "CONUS"))
bin_labels <- c("0", "61 to 365", "366 to 1096", "1097 to 1926",
                "1927 to 2557", "2558 to 3296")
sites$estimate_bin <- ifelse(
  sites$modeled,
  as.character(cut(sites$n_daily_estimates,
                   breaks = c(0, 365, 1096, 1926, 2557, Inf),
                   labels = bin_labels[-1], right = TRUE)),
  "0"
)
sites$estimate_bin <- factor(sites$estimate_bin, levels = bin_labels)
stopifnot(!anyNA(sites$estimate_bin))

site_export <- sites[c("site_name", "nwis_id", "nhdplus_id", "long_name",
                       "lat", "lon", "coord_datum", "region", "modeled",
                       "n_daily_estimates", "estimate_bin")]
write.csv(site_export, file.path(out_dir, "all_602_candidate_sites.csv"),
          row.names = FALSE, na = "")
write.csv(site_export[site_export$modeled, ],
          file.path(out_dir, "modeled_356_sites.csv"),
          row.names = FALSE, na = "")
write.csv(data.frame(estimate_bin = bin_labels,
                     n_sites = as.integer(table(sites$estimate_bin))),
          file.path(out_dir, "estimate_bin_counts.csv"), row.names = FALSE)
conus_export <- site_export[site_export$region == "CONUS", ]
stopifnot(nrow(conus_export) == 598L, sum(conus_export$modeled) == 355L)
write.csv(conus_export,
          file.path(out_dir, "conus_598_candidate_sites.csv"),
          row.names = FALSE, na = "")
write.csv(conus_export[conus_export$modeled, ],
          file.path(out_dir, "conus_355_modeled_sites.csv"),
          row.names = FALSE, na = "")
write.csv(data.frame(
  estimate_bin = bin_labels,
  n_sites = as.integer(table(factor(conus_export$estimate_bin,
                                     levels = bin_labels)))),
  file.path(out_dir, "conus_estimate_bin_counts.csv"), row.names = FALSE)

# The Lambert azimuthal equal-area projection follows the authors' original
# spatial_plotting.R; this version shows only contiguous U.S. sites.
laea <- "+proj=laea +lat_0=45 +lon_0=-100 +x_0=0 +y_0=0 +a=6370997 +b=6370997 +units=m +no_defs"
state_sf <- rnaturalearth::ne_states(
  country = "United States of America", returnclass = "sf")
conus <- st_transform(state_sf[!state_sf$postal %in% c("AK", "HI"), ], laea)
site_sf <- st_as_sf(sites[sites$region == "CONUS", ],
                    coords = c("lon", "lat"), crs = 4326,
                    remove = FALSE)
plot_sites <- st_transform(site_sf, laea)
plot_sites <- plot_sites[order(plot_sites$modeled), ]
stopifnot(nrow(plot_sites) == 598L)
triangle_size <- 1.55
circle_size <- triangle_size * 1.25
plot_sites$point_size <- ifelse(plot_sites$modeled,
                                circle_size, triangle_size)

colors <- c("0" = "grey60",
            setNames(viridisLite::viridis(5, direction = -1),
                     bin_labels[-1]))
shapes <- c("0" = 2L, setNames(rep(16L, 5L), bin_labels[-1]))

make_site_map <- function(flowlines = NULL) {
  p <- ggplot() +
    geom_sf(data = conus, fill = "#F2F2F2", color = "#D7D7D7",
            linewidth = 0.22)
  if (!is.null(flowlines)) {
    p <- p +
      geom_sf(data = flowlines,
              color = "#397FC0", alpha = 0.58, linewidth = 0.12,
              show.legend = FALSE)
  }
  p +
    geom_sf(data = plot_sites,
            aes(color = estimate_bin, shape = estimate_bin,
                size = point_size), stroke = 0.4,
            show.legend = c(color = TRUE, shape = TRUE,
                            linetype = FALSE, size = FALSE)) +
    scale_size_identity() +
    scale_color_manual(
      name = "Number of daily\nmetabolism estimates",
      values = colors, breaks = bin_labels, drop = FALSE) +
    scale_shape_manual(
      name = "Number of daily\nmetabolism estimates",
      values = shapes, breaks = bin_labels, drop = FALSE) +
    coord_sf(crs = st_crs(laea), xlim = c(-2100000, 2600000),
             ylim = c(-2180000, 800000), expand = FALSE, datum = NA) +
    labs(caption = if (!is.null(flowlines)) {
      "Blue lines: 163,956 Maavara-matched MERIT reaches before GPP/ER filtering."
    } else NULL) +
    guides(color = guide_legend(override.aes = list(
      size = c(triangle_size, rep(circle_size, 5L))))) +
    theme_void(base_size = 11) +
    theme(legend.position = "right",
          legend.title = element_text(size = 11, lineheight = 0.95),
          legend.text = element_text(size = 9.5),
          legend.key.height = grid::unit(0.28, "in"),
          plot.caption = element_text(size = 8.5, color = "#555555",
                                      hjust = 0),
          plot.margin = margin(8, 8, 8, 8))
}

fig <- make_site_map()

ggsave(file.path(out_dir, "figure_2_remade.png"), fig,
       width = 10, height = 4.8, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "figure_2_remade.pdf"), fig,
       width = 10, height = 4.8, bg = "white")

# Stage 03 is the spatially retained MERIT network: Maavara-matched reach IDs
# after catchment/HUC screens, before any GPP or ER value filters.
flowline_path <- paste0(
  "data/processed/merit_data/",
  "03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"
)
raw_maavara_path <- "data/processed/01_assembled_maavara_monthly_metabolism.rds"
if (!file.exists(flowline_path) || !file.exists(raw_maavara_path)) {
  warning("MERIT or Maavara inputs unavailable; skipped network underlay")
} else {
  flowline_layer <- tools::file_path_sans_ext(basename(flowline_path))
  flowlines <- st_read(
    flowline_path,
    query = sprintf('SELECT comid FROM "%s"', flowline_layer),
    quiet = TRUE)
  flowline_ids <- as.character(flowlines$comid)
  maavara_ids <- unique(as.character(
    readRDS(raw_maavara_path)[["comid"]]))
  stopifnot(nrow(flowlines) == 163956L,
            !anyNA(flowline_ids), !anyDuplicated(flowline_ids),
            all(flowline_ids %in% maavara_ids))
  flowlines <- st_transform(flowlines, laea)
  fig_with_merit <- make_site_map(flowlines)
  ggsave(file.path(out_dir, "figure_2_with_merit_flowlines.png"),
         fig_with_merit, width = 10, height = 4.8,
         dpi = 300, bg = "white")
  ggsave(file.path(out_dir, "figure_2_with_merit_flowlines.pdf"),
         fig_with_merit, width = 10, height = 4.8,
         bg = "white")
  message("Rendered ", format(nrow(flowlines), big.mark = ","),
          " Maavara-matched MERIT reaches beneath CONUS Appling sites")
}
message("Wrote site lists and Figure 2 maps to ", out_dir)
