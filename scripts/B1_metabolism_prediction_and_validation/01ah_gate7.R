# Gate 7. Preserve raw D and all network nodes. Only rates change.
library(tidyverse)
options(pillar.sigfig = 4)
root <- "data/processed"
merit <- file.path(root, "merit_data")
annual <- readRDS(file.path(root, "01ag_gate6_annual.rds")) |>
  mutate(D_final = if_else(missing_months > 0 | zero_months == 12, NA_real_, D))
stopifnot(!anyDuplicated(annual[c("COMID","process")]), nrow(annual) == 350232,
          all(annual$D_final > 0, na.rm = TRUE))
saveRDS(annual, file.path(root, "01ah_annual_final.rds"))
rates <- annual |> select(COMID, process, D_final) |>
  pivot_wider(names_from = process, values_from = D_final)
source_area <- read_csv("data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv",
                        col_select = c(COMID, unitarea, lengthkm, merit_width),
                        show_col_types = FALSE)
key <- readRDS(file.path(root, "04c_no_uparea_comid_huc08_key.rds")) |>
  transmute(COMID = as.numeric(comid), huc8, point_huc8, uparea = uparea_km2, legacy = unitarea_km2)
read_layer <- function(type) {
  foreign::read.dbf(Sys.glob(file.path(merit, paste0("03_", type, "*.dbf"))), as.is = TRUE)
}
riv <- read_layer("riv")
cats <- read_layer("cat")
edges <- readRDS(file.path(merit, "05_edges_downstream.rds"))
id <- as.numeric(riv$comid)
to <- match(riv$nxt_dw, id)
stopifnot(!anyDuplicated(id), setequal(id, key$COMID), all(id %in% rates$COMID),
          !anyDuplicated(edges$from_comid), sum(!is.na(to)) == nrow(edges),
          all(id[to[match(edges$from_comid,id)]] == as.numeric(edges$to_comid)))
# Upstream pointers identify actual breaks independently of area rounding.
parents <- as.matrix(riv[paste0("up",1:4)])
# foreign::read.dbf introduces sub-micro-unit noise in integer COMIDs.
stopifnot(max(abs(parents - round(parents))) < 1e-6)
parents <- round(parents)
idx <- match(parents, id)
child <- rep(seq_along(id), ncol(parents))
stopifnot(sum(!is.na(idx)) == nrow(edges), all(to[idx[!is.na(idx)]] == child[!is.na(idx)]))
gaps <- tabulate(child[is.na(idx) & parents != 0], nbins = length(id))
z <- tibble(COMID = id, gaps) |> left_join(key, by = "COMID") |>
  left_join(source_area, by = "COMID") |> left_join(rates, by = "COMID") |>
  mutate(huc2 = substr(huc8, 1, 2), decade = floor(log10(uparea)))
stopifnot(nrow(z) == length(id), all(z$point_huc8 == riv$huc), isTRUE(all.equal(z$uparea, riv$uparea)),
          all(z$unitarea > 0), all(z$lengthkm > 0 & z$merit_width > 0),
          max(abs(z$legacy - z$unitarea), na.rm = TRUE) < 1e-7)
z <- z |> mutate(unitarea = coalesce(legacy, unitarea))
print(table(z$huc8 == cats$huc[match(id,cats$comid)], useNA = "always"))
print(c(cuts = sum(gaps), exits = sum(is.na(to) & riv$nxt_dw != "0"),
        cross_huc = sum(z$huc8 != z$huc8[to], na.rm = TRUE)))
print(annual |> mutate(routed = COMID %in% id) |> count(process, routed, missing = is.na(D_final)))

# Propagate support only, including the focal reach, without resetting at HUC boundaries.
graph <- igraph::make_empty_graph(length(id), directed = TRUE) |>
  igraph::add_edges(as.vector(rbind(which(!is.na(to)), to[!is.na(to)])))
stopifnot(igraph::is_dag(graph))
totals <- z |> transmute(n_up = 1, breaks = gaps, represented = unitarea,
                         legacy_area = coalesce(legacy, 0), no_polygon = is.na(legacy),
                         n_gpp = is.na(GPP), n_er = is.na(ER),
                         gpp_area = unitarea * is.na(GPP), er_area = unitarea * is.na(ER),
                         legacy_er_loss = coalesce(legacy, 0) * is.na(ER)) |> as.matrix()
for (i in as.integer(igraph::topo_sort(graph, mode = "out"))) {
  j <- to[i]
  if (!is.na(j)) totals[j, ] <- totals[j, ] + totals[i, ]
}
# Keep signed discrepancies and the legacy estimate. No screen is applied.
net <- bind_cols(z, as_tibble(totals)) |>
  mutate(residual = 100 * (1 - represented / uparea),
         hydro = pmax(0, residual), legacy_hydro = pmax(0, 100 * (1 - legacy_area / uparea)),
         legacy_ER = 100 * legacy_er_loss / na_if(legacy_area, 0),
         GPP_pct = 100 * gpp_area / represented, ER_pct = 100 * er_area / represented,
         upstream_ER = n_er > as.integer(is.na(ER)))
stopifnot(all(net$GPP_pct >= 0 & net$GPP_pct <= 100),
          all(net$ER_pct >= 0 & net$ER_pct <= 100 + 1e-10))
saveRDS(net, file.path(root, "01ah_network_coverage.rds"))
print(net |> group_by(broken = breaks > 0) |>
        summarise(n = n(), min = min(residual), med = median(residual), max = max(residual),
                  surplus = sum(residual < 0), legacy_undefined = sum(legacy_area == 0),
                  polygon_gap = sum(no_polygon > 0), legacy_mean = mean(legacy_hydro),
                  hydro_mean = mean(hydro), legacy_ER_mean = mean(legacy_ER, na.rm = TRUE)), width = Inf)
coverage <- function(data, ...) {
  data |> group_by(...) |>
    summarise(n = n(), hydro_gap = sum(breaks > 0), hydro_mean_pct = mean(hydro),
              GPP_local_NA = sum(is.na(GPP)), ER_local_NA = sum(is.na(ER)),
              GPP_affected = sum(n_gpp > 0), ER_affected = sum(n_er > 0),
              ER_downstream_valid = sum(upstream_ER & !is.na(ER)),
              ER_affected_pct = 100 * mean(n_er > 0),
              GPP_mean_pct = mean(GPP_pct), ER_mean_pct = mean(ER_pct),
              ER_p95_pct = quantile(ER_pct, .95), .groups = "drop")
}
huc <- coverage(net, huc8)
saveRDS(huc, file.path(root, "01ah_huc8_coverage.rds"))
# Rebuild spatial inputs without overwriting the original Gate 7 report and maps.
if ("--data-only" %in% commandArgs(trailingOnly = TRUE)) quit(save = "no")
report <- bind_rows(coverage(net) |> mutate(group = "Network"),
                    coverage(net, decade) |> mutate(group = paste0("Area 1e", decade, " to <1e", decade+1)),
                    coverage(net, huc2) |> mutate(group = paste("HUC2", huc2))) |>
  select(group, everything(), -decade, -huc2)
write_csv(report, "figures/B1_metabolism_prediction_and_validation/01ah_gate7.csv")
print(huc |> summarise(hucs = n(), gap = sum(hydro_gap > 0), local = sum(ER_local_NA > 0),
                       affected = sum(ER_affected > 0), downstream_only = sum(ER_local_NA == 0 & ER_affected > 0),
                       median_ER = median(ER_mean_pct), max_ER = max(ER_mean_pct)), width = Inf)
print(huc |> slice_max(ER_mean_pct, n = 3), width = Inf)

# Group by the focal flowline. Upstream support crosses HUC boundaries.
library(patchwork)
boundaries <- sf::read_sf(file.path(root, "04c_huc08_boundaries.gpkg")) |>
  sf::st_transform(5070) |> inner_join(huc, by = "huc8", relationship = "one-to-one") |>
  mutate(hydro_pct = 100 * hydro_gap / n)
stopifnot(nrow(boundaries) == nrow(huc))
map_metric <- function(field, title, high) {
  ggplot(boundaries) + geom_sf(aes(fill = .data[[field]]), colour = NA) +
    scale_fill_gradient(low = "#E1E7EA", high = high, transform = "sqrt",
                        limits = c(0, NA), name = NULL) +
    labs(title = title) + theme_void() +
    theme(legend.position = "bottom", plot.title = element_text(size = 12))
}
maps <- (map_metric("hydro_pct", "Reaches with an upstream routing gap (%)", "#174886") +
           map_metric("ER_affected_pct", "Reaches with any missing ER (%)", "#A23912")) /
  (map_metric("hydro_mean_pct", "Mean drainage area absent (%)", "#174886") +
     map_metric("ER_mean_pct", "Mean retained area without ER (%)", "#A23912")) +
  plot_annotation(title = "Upstream coverage by focal HUC8",
                  caption = "Each reach has equal weight. Scales vary by panel. White areas are outside the retained HUC8s. GPP is available throughout the retained network.")
ggsave("figures/B1_metabolism_prediction_and_validation/01ah_gate7_huc8.png", maps, width = 12, height = 9, dpi = 190,
       bg = "white", device = ragg::agg_png)

size <- coverage(net, decade) |>
  transmute(decade, Hydrography = 100 * hydro_gap / n, ER = ER_affected_pct,
            GPP = 100 * GPP_affected / n, hydro_mean_pct, ER_mean_pct, GPP_mean_pct)
plot_size <- function(data, title) {
  data |> pivot_longer(-decade) |>
    ggplot(aes(decade, value, colour = name)) +
    geom_line(linewidth = 1) + geom_point(size = 2.6) +
    scale_colour_manual(NULL, values = c(ER = "#B34218", GPP = "#188065", Hydrography = "#174886")) +
    scale_x_continuous(breaks = 1:6, labels = scales::label_math(10^.x)) +
    labs(title = title, x = "Area band lower bound (km²)", y = NULL) +
    theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
}
plots <- plot_size(select(size, decade, Hydrography, ER, GPP), "Reaches with any gap (%)") +
  plot_size(select(size, decade, Hydrography = hydro_mean_pct, ER = ER_mean_pct,
                   GPP = GPP_mean_pct), "Mean upstream area missing (%)") +
  plot_layout(guides = "collect") +
  plot_annotation(caption = "Each band spans a factor of ten. Hydrography uses full MERIT drainage area. ER and GPP use retained area only.",
                  theme = theme(legend.position = "bottom"))
ggsave("figures/B1_metabolism_prediction_and_validation/01ah_gate7_size.png", plots, width = 11, height = 5, dpi = 190,
       bg = "white", device = ragg::agg_png)
