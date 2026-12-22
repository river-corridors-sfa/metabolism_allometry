# Run from project root. Inputs from 261113_huc8_selected_networks_hex.R
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(sf)
  library(ggplot2)
  library(patchwork)
})
read_huc <- function(path) read_csv(path, col_types = cols(huc = col_character(), .default = col_guess()))
eligible <- read_huc("figures/figure_3_huc8_network_allometry.csv") |>
  filter(period == "July", status == "fit", topology == "valid",
         n_reaches_positive == n_reaches_total) |>
  group_by(huc, n_reaches_total) |>
  filter(setequal(process, c("GPP", "ER"))) |>
  ungroup() |> distinct(huc, n_reaches_total)
pts <- read_huc("figures/figure_3_huc8_selected_networks_flux_hex_points.csv") |>
  filter(process == "GPP") |> inner_join(eligible, by = "huc")
stopifnot(setequal(pts$huc, eligible$huc), !anyDuplicated(pts$comid))
fits <- pts |> group_by(huc) |> group_modify(function(d, key) {
  stopifnot(nrow(d) == unique(d$n_reaches_total))
  m <- lm(log10(cumulative_stream_area_m2) ~ log10(cumulative_watershed_km2), data = d)
  tibble(n = nrow(d), slope = coef(m)[2], r2 = summary(m)$r.squared)
}) |> ungroup() |> arrange(slope)
chosen <- slice(fits, 1, ceiling(n()/2), n())
bd <- st_read("data/processed/04c_huc08_boundaries.gpkg", quiet = TRUE) |>
  filter(huc8 %in% chosen$huc) |> st_transform(5070)
rv <- st_read("data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp", quiet = TRUE) |>
  mutate(huc = as.character(huc), comid = as.character(comid)) |>
  filter(huc %in% chosen$huc) |> st_transform(5070)
rates <- readRDS("data/processed/03_filtered_no_uparea_monthly_metabolism.rds") |>
  as_tibble() |> mutate(comid = as.character(comid)) |>
  filter(month == 7, comid %in% rv$comid)
positive <- function(x) all(is.finite(x) & x > 0)
stopifnot(!anyDuplicated(rates$comid), setequal(rv$comid, rates$comid),
          positive(rates$gpp_g_o2_m2_d), positive(rates$er_g_o2_m2_d))
rv <- left_join(rv, mutate(pts, comid = as.character(comid)), by = c("huc","comid"))
stopifnot(positive(rv$cumulative_stream_area_m2))
maps <- lapply(seq_len(nrow(chosen)), function(i) {
  id <- chosen$huc[i]
  b <- filter(bd, huc8 == id)
  r <- filter(rv, huc == id)
  stopifnot(nrow(b)==1, nrow(r)==chosen$n[i])
  ggplot() +
    geom_sf(data=b, fill="#F2F6F5", color="#516773", linewidth=.4) +
    geom_sf(data=r, aes(color=cumulative_stream_area_m2/1e6), linewidth=.9, lineend="round") +
    scale_color_viridis_c("Cumulative upstream stream area (km²)", trans="log10",
      limits=range(rv$cumulative_stream_area_m2/1e6), labels=function(x) format(x, scientific=FALSE, trim=TRUE, drop0trailing=TRUE), option="C", end=.86,
      guide=guide_colorbar(direction="horizontal", title.position="top",
                           barwidth=grid::unit(80,"mm"), barheight=grid::unit(4,"mm"))) +
    coord_sf(datum=NA) + theme_void(base_size=13) +
    labs(title=paste("HUC8",id), subtitle=sprintf("Stream area slope = %.2f", chosen$slope[i])) +
    theme(plot.title=element_text(face="bold",hjust=.5), plot.subtitle=element_text(hjust=.5),
          plot.margin=margin(12,12,6,12))
})
theme_update(legend.position="bottom")
fig <- wrap_plots(maps,nrow=1,guides="collect")
prefix <- "figures/huc8_stream_area_range"
write_csv(mutate(fits, mapped = huc %in% chosen$huc),paste0(prefix,".csv"))
for(ext in c(".png",".pdf")) ggsave(paste0(prefix,ext),fig,width=13,height=5.3,dpi=300,bg="white")
print(chosen)
