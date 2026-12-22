# Exploratory HUC8 network allometry from existing six-component predictions.
# Run from repository root: Rscript scripts/261113_huc8_nearly_complete_network_allometry.R
library(tidyverse)
library(sf)

root <- "data/processed"
cat <- st_read(file.path(root, "merit_data/03_cat_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"), quiet = TRUE) |>
  st_drop_geometry() |> as_tibble() |>
  transmute(comid = as.character(comid), huc = as.character(huc), unitarea = as.numeric(unitarea))
riv <- st_read(file.path(root, "merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"), quiet = TRUE) |>
  st_drop_geometry() |> as_tibble() |>
  transmute(comid = as.character(comid), huc_riv = as.character(huc), nxt_dw = as.character(nxt_dw))
attrs <- read_csv("data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv",
                  col_select = c(COMID, lengthkm, merit_width),
                  col_types = cols(COMID = col_character(), .default = col_double()),
                  show_col_types = FALSE) |>
  transmute(comid = COMID, stream_area_m2 = lengthkm * 1000 * merit_width)
eco <- read_csv(file.path(root, "04b_huc08_l1_ecoregion_lookup.csv"),
                col_types = cols(huc = col_character()), show_col_types = FALSE) |>
  select(huc, ecoregion = l1_ecoregion)
rates <- readRDS(file.path(root, "03_filtered_no_uparea_monthly_metabolism.rds")) |>
  as_tibble() |>
  transmute(comid = as.character(comid), month = as.integer(month),
            ER = er_g_o2_m2_d, GPP = gpp_g_o2_m2_d)
stopifnot(!anyDuplicated(cat$comid), !anyDuplicated(riv$comid),
          !anyDuplicated(attrs$comid), !anyDuplicated(eco$huc),
          !anyDuplicated(rates[c("comid", "month")]),
          all(is.finite(cat$unitarea) & cat$unitarea > 0))

base <- cat |>
  left_join(riv |> select(comid, nxt_dw), by = "comid", relationship = "one-to-one") |>
  left_join(attrs, by = "comid", relationship = "one-to-one") |>
  left_join(eco, by = "huc", relationship = "many-to-one")
stopifnot(nrow(base) == nrow(cat), !anyDuplicated(base$comid))
cat("Unique local catchments: ", nrow(base), "; mapped local area: ",
    sum(base$unitarea), " km2.\n", sep = "")

days <- c(31,28,31,30,31,30,31,31,30,31,30,31)
annual <- rates |>
  group_by(comid) |>
  summarise(n_months = n_distinct(month),
            ER_valid_months = sum(is.finite(ER) & ER > 0),
            GPP_valid_months = sum(is.finite(GPP) & GPP > 0),
            ER = if (n_months == 12 && ER_valid_months == 12)
              weighted.mean(ER, days[month]) else NA_real_,
            GPP = if (n_months == 12 && GPP_valid_months == 12)
              weighted.mean(GPP, days[month]) else NA_real_,
            .groups = "drop")
july <- rates |> filter(month == 7) |> select(comid, ER, GPP)
period_data <- list(July = july, Annual = annual |> select(comid, ER, GPP))

coverage_for <- function(d, period) {
  b <- base |> left_join(d, by = "comid", relationship = "one-to-one")
  b |> pivot_longer(c(ER, GPP), names_to = "process", values_to = "rate") |>
    group_by(huc, process) |>
    summarise(total_area_km2 = sum(unitarea),
              positive_area_km2 = sum(unitarea[is.finite(rate) & rate > 0]),
              n_reaches_total = n(),
              n_reaches_positive = sum(is.finite(rate) & rate > 0),
              completeness_pct = 100 * positive_area_km2 / total_area_km2,
              .groups = "drop") |>
    mutate(period = period)
}
coverage <- bind_rows(lapply(names(period_data), function(p)
  coverage_for(period_data[[p]], p)))
choice <- coverage |> filter(completeness_pct >= 95) |>
  count(period, name = "eligible_combinations") |>
  complete(period = c("July", "Annual"), fill = list(eligible_combinations = 0))
chosen <- choice$period[which.max(choice$eligible_combinations)]
cat("At >=95% local-catchment-area coverage: ",
    paste(choice$period, choice$eligible_combinations, collapse = "; "),
    ". Selected ", chosen, ".\n", sep = "")
cat("Annual temporal gaps: ", sum(annual$ER_valid_months < 12),
    " ER reaches and ", sum(annual$GPP_valid_months < 12),
    " GPP reaches with fewer than 12 positive months.\n", sep = "")

# Topology is checked on all mapped HUC reaches before process exclusions.
# A HUC is intact only if every reach drains to one outlet, no mapped reach
# outside the HUC flows into it, and every internal edge has both endpoints.
check_topology <- function(d, all_riv) {
  ids <- d$comid; next_id <- d$nxt_dw
  inside <- next_id %in% ids
  external_in <- sum(all_riv$nxt_dw %in% ids & !(all_riv$comid %in% ids))
  terminal <- which(!inside)
  if (anyNA(next_id)) return(tibble(topology = "missing_downstream", n_outlets = length(terminal), external_in))
  if (length(terminal) != 1) return(tibble(topology = "disconnected_or_multiple_outlets", n_outlets = length(terminal), external_in))
  if (external_in > 0) return(tibble(topology = "boundary_truncated", n_outlets = 1L, external_in))
  parent <- match(next_id, ids); parent[!inside] <- 0L
  state <- integer(length(ids))
  for (i in seq_along(ids)) {
    j <- i; trail <- integer()
    while (j > 0L && state[j] == 0L) {
      state[j] <- 1L; trail <- c(trail, j); j <- parent[j]
    }
    if (j > 0L && state[j] == 1L) return(tibble(topology = "cycle", n_outlets = 1L, external_in))
    state[trail] <- 2L
  }
  tibble(topology = "valid", n_outlets = 1L, external_in)
}
topology <- base |> group_by(huc) |> group_split() |>
  map_dfr(~bind_cols(tibble(huc = .x$huc[1]), check_topology(.x, riv)))

# Route local contributions in topological order, including each focal reach.
fit_network <- function(d, process) {
  n <- nrow(d); parent <- match(d$nxt_dw, d$comid); parent[is.na(parent)] <- 0L
  incoming <- tabulate(parent[parent > 0L], nbins = n)
  flux <- d$rate * d$stream_area_m2; surface <- d$stream_area_m2
  queue <- which(incoming == 0L); head <- 1L; visited <- 0L
  while (head <= length(queue)) {
    i <- queue[head]; head <- head + 1L; visited <- visited + 1L
    j <- parent[i]
    if (j > 0L) {
      flux[j] <- flux[j] + flux[i]; surface[j] <- surface[j] + surface[i]
      incoming[j] <- incoming[j] - 1L
      if (incoming[j] == 0L) queue <- c(queue, j)
    }
  }
  if (visited != n) return(tibble(status = "routing_cycle", beta = NA_real_, r2 = NA_real_, n_fit = 0L))
  good <- is.finite(flux) & flux > 0 & is.finite(surface) & surface > 0
  if (sum(good) < 3 || length(unique(surface[good])) < 3)
    return(tibble(status = "insufficient_variation", beta = NA_real_, r2 = NA_real_, n_fit = sum(good)))
  m <- lm(log10(flux[good]) ~ log10(surface[good]))
  tibble(status = "fit", beta = unname(coef(m)[2]), r2 = summary(m)$r.squared, n_fit = sum(good))
}

selected <- coverage |> filter(period == chosen, completeness_pct >= 95) |>
  left_join(topology, by = "huc") |>
  left_join(base |> distinct(huc, ecoregion), by = "huc")
selected_rates <- period_data[[chosen]]
results <- selected |> group_split(huc, process) |> map_dfr(function(s) {
  h <- s$huc[1]; proc <- s$process[1]
  d <- base |> filter(huc == h) |>
    left_join(selected_rates |> select(comid, rate = all_of(proc)), by = "comid")
  reason <- if (s$topology[1] != "valid") s$topology[1]
            else if (any(!is.finite(d$rate) | d$rate <= 0)) "incomplete_reach_set"
            else if (any(!is.finite(d$stream_area_m2) | d$stream_area_m2 <= 0)) "missing_stream_area"
            else NA_character_
  fit <- if (is.na(reason)) fit_network(d, proc)
         else tibble(status = reason, beta = NA_real_, r2 = NA_real_, n_fit = 0L)
  bind_cols(s, fit)
})
dir.create("figures", showWarnings = FALSE)
write_csv(coverage, "figures/figure_3_huc8_coverage.csv")
write_csv(topology, "figures/figure_3_huc8_topology.csv")
write_csv(results, "figures/figure_3_huc8_network_allometry.csv")

cat("Topology and fit outcomes among >=95% combinations:\n")
print(results |> count(process, status), n = Inf)
cat("Fitted slope and R2 summaries:\n")
print(results |> filter(status == "fit") |> group_by(process) |>
        summarise(n = n(), median_completeness = median(completeness_pct),
                  median_beta = median(beta), median_r2 = median(r2), .groups = "drop"))

plot_data <- results |> filter(status == "fit", !is.na(ecoregion))
if (nrow(plot_data) == 0) stop("No intact, fully predicted HUC8 networks qualify; audit CSVs were written.")
long <- plot_data |>
  pivot_longer(c(beta, r2), names_to = "metric", values_to = "value") |>
  mutate(ecoregion = factor(ecoregion, levels = rev(sort(unique(ecoregion)))))
counts <- long |> count(process, metric, ecoregion)
fig <- ggplot(long, aes(x = value, y = ecoregion, fill = process)) +
  geom_vline(data = tibble(metric = "beta", x = 1), aes(xintercept = x),
             linetype = "dashed", color = "grey45", inherit.aes = FALSE) +
  geom_boxplot(outlier.size = .5, width = .65) +
  geom_text(data = counts, aes(x = Inf, y = ecoregion, label = paste0("n=", n)),
            inherit.aes = FALSE, hjust = 1.1, size = 2.5, color = "grey35") +
  facet_grid(process ~ metric, scales = "free_x") +
  scale_fill_manual(values = c(ER = "#D55E00", GPP = "#0072B2")) +
  labs(title = "Figure 3. Network-resolved metabolism allometry",
       subtitle = paste0(chosen, " six-component predictions; HUC8 local-area completeness ≥95%; intact networks"),
       x = "Slope β or R²", y = "Level 1 ecoregion") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none", panel.grid.minor = element_blank())
ggsave("figures/figure_3_huc8_network_allometry.png", fig, width = 12, height = 9, dpi = 300, bg = "white")
