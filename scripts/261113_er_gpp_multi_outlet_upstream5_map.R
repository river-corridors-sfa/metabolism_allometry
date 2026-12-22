# Both processes, independent outlet trees, 10% internal and 5% upstream screens.
# Uses the companion GPP tree script for shared routing and fitting functions.
source("scripts/261113_gpp_multi_outlet_huc8_selection.R")

coverage_all <- read_csv("figures/figure_3_huc8_coverage.csv",
                         col_types = cols(huc = col_character()), show_col_types = FALSE) |>
  filter(period == "July")
upstream_huc <- flow |>
  select(huc, max_upstream_missing_pct, n_upstream_unchecked)

# Four ER candidate HUC8s lack a GPP 90%-screen upstream check. Calculate
# their reach checks from the existing retained-upstream lookup.
er_candidates <- coverage_all |>
  filter(process == "ER", completeness_pct >= 90) |> pull(huc)
missing_hucs <- setdiff(er_candidates,
                        upstream_huc$huc[is.finite(upstream_huc$max_upstream_missing_pct)])
if (length(missing_hucs)) {
  huc_reaches <- riv |> filter(huc %in% missing_hucs) |>
    left_join(st_read("data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp", quiet = TRUE) |>
                st_drop_geometry() |>
                transmute(comid = as.character(comid), uparea = as.numeric(uparea)), by = "comid")
  lookup <- data.table::as.data.table(readRDS("data/processed/merit_data/05_upstream_lookup.rds"))
  lookup[, downstream_comid := as.character(downstream_comid)]
  lookup[, upstream_comid := as.character(upstream_comid)]
  lookup <- lookup[downstream_comid %in% huc_reaches$comid]
  areas <- data.table::as.data.table(cat |> select(upstream_comid = comid, unitarea))
  lookup <- merge(lookup, areas, by = "upstream_comid", all.x = TRUE)
  rebuilt <- lookup[, .(retained_area = sum(unitarea, na.rm = TRUE)), by = downstream_comid] |>
    as_tibble() |>
    transmute(comid = downstream_comid, retained_area) |>
    right_join(huc_reaches, by = "comid") |>
    mutate(pct_missing = pmax(0, 1 - retained_area / uparea) * 100) |>
    group_by(huc) |>
    summarise(max_upstream_missing_pct = if (all(!is.finite(pct_missing))) NA_real_
                else max(pct_missing, na.rm = TRUE),
              n_upstream_unchecked = sum(!is.finite(pct_missing)), .groups = "drop")
  upstream_huc <- upstream_huc |> filter(!(huc %in% missing_hucs)) |>
    bind_rows(rebuilt)
}
stopifnot(!anyDuplicated(upstream_huc$huc))

run_process <- function(proc) {
  candidates <- coverage_all |>
    filter(process == proc, completeness_pct >= 90) |>
    left_join(upstream_huc, by = "huc") |>
    filter(n_upstream_unchecked == 0, is.finite(max_upstream_missing_pct),
           max_upstream_missing_pct <= 5) |> pull(huc)
  d <- riv |> filter(huc %in% candidates) |>
    left_join(cat |> select(comid, unitarea), by = "comid") |>
    left_join(attrs, by = "comid") |>
    left_join(readRDS("data/processed/03_filtered_no_uparea_monthly_metabolism.rds") |>
                as_tibble() |> filter(month == 7) |>
                transmute(comid = as.character(comid),
                          rate = .data[[if (proc == "GPP") "gpp_g_o2_m2_d" else "er_g_o2_m2_d"]]),
              by = "comid")
  t <- d |> group_by(huc) |> group_split() |> map_dfr(split_huc) |>
    filter(!is.na(tree))
  status <- t |> group_by(huc, tree) |>
    summarise(n_reaches = n(), external_in = any(comid %in% external_by_huc),
              missing_downstream = any(is.na(nxt_dw)),
              positive = all(is.finite(rate) & rate > 0),
              valid_stream_area = all(is.finite(stream_area_m2) & stream_area_m2 > 0),
              .groups = "drop") |>
    mutate(topology_ok = !external_in & !missing_downstream,
           complete = topology_ok & positive & valid_stream_area)
  fitted <- status |> filter(complete) |> group_split(huc, tree) |>
    map_dfr(function(s) bind_cols(s, fit_tree(t |>
      filter(huc == s$huc[1], tree == s$tree[1]))))
  status |> left_join(fitted |> select(huc, tree, status, beta, r2),
                     by = c("huc", "tree")) |>
    mutate(process = proc, status = case_when(
      !topology_ok ~ "external_or_missing_link",
      !positive ~ "nonpositive_or_missing_rate",
      !valid_stream_area ~ "invalid_stream_area",
      !is.na(status) ~ status, TRUE ~ "not_fit"))
}

all_trees <- bind_rows(run_process("GPP"), run_process("ER"))
selected <- all_trees |> filter(status == "fit") |> distinct(huc, process)
classes <- selected |> group_by(huc) |>
  summarise(class = if (n() == 2) "Both" else first(process), .groups = "drop")
total <- nrow(flow)
counts <- tibble(class = c("Both", "GPP", "ER", "Not included")) |>
  left_join(bind_rows(classes |> count(class),
                      tibble(class = "Not included", n = total - nrow(classes))), by = "class") |>
  mutate(percent = 100 * n / total)
stopifnot(sum(counts$n) == total)
print(counts)
cat("Fitted outlet trees by process:\n")
print(all_trees |> filter(status == "fit") |> count(process))
write_csv(counts, "figures/figure_3_multi_outlet_upstream5_category_counts.csv")
write_csv(all_trees, "figures/figure_3_multi_outlet_upstream5_tree_audit.csv")
write_csv(classes, "figures/figure_3_multi_outlet_upstream5_huc_list.csv")

huc8 <- st_read("data/processed/04c_huc08_boundaries.gpkg", quiet = TRUE) |>
  transmute(huc = as.character(huc8)) |>
  left_join(classes, by = "huc") |>
  mutate(class = factor(replace_na(class, "Not included"),
                        levels = c("Both", "GPP", "ER", "Not included"))) |>
  st_transform(5070)
fig <- ggplot(huc8) +
  geom_sf(aes(fill = class), color = "white", linewidth = .08) +
  scale_fill_manual(values = c("Both" = "#744C9E", "GPP" = "#0072B2",
                               "ER" = "#D55E00", "Not included" = "#D7D7D7"),
                    drop = FALSE, name = "Selected network") +
  coord_sf(datum = NA) +
  labs(title = "July HUC8s with fitted GPP or ER outlet trees",
       subtitle = "≥90% positive-prediction local area; ≤5% upstream area missing at every reach; multiple outlets allowed",
       caption = "Color means at least one intact, fully predicted outlet tree with a successful fit for that process.") +
  theme_void(base_size = 12) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold")) +
  guides(fill = guide_legend(nrow = 1))
ggsave("figures/figure_3_multi_outlet_upstream5_huc_map.png", fig,
       width = 12, height = 8, dpi = 300, bg = "white")
