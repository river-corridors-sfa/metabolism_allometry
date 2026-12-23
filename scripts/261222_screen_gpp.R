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
source("scripts/261222_gpp_break.R")
fits <- pts |> group_by(huc) |> group_modify(function(d,key) {
  stopifnot(nrow(d)==unique(d$n_reaches_total))
  f <- fit_break(log10(d$cumulative_watershed_km2),log10(d$cumulative_flux_g_o2_d))
  tibble(lo=sum(f$below),hi=sum(!f$below),area=10^f$k,lower=f$slopes[2],upper=f$slopes[3],r2=f$scores[3],r2_overall=f$scores[1],r2_below=f$scores[2])
}) |> ungroup() |> arrange(upper)
write_csv(fits,"figures/figure_1_gpp_screen.csv")
