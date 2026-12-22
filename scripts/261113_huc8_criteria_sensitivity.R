# One-decision-at-a-time sensitivity for distinct HUC8s with a fitted tree.
# Baseline: July, >=90% internal area, <=5% upstream missing at every reach,
# multiple outlet trees, no external input or missing link, all tree rates >0.
source("scripts/261113_er_gpp_multi_outlet_upstream5_map.R")

stopifnot(nrow(upstream_huc) == 1894, !anyDuplicated(upstream_huc$huc))
all_rates <- readRDS("data/processed/03_filtered_no_uparea_monthly_metabolism.rds") |>
  as_tibble() |>
  transmute(comid = as.character(comid), month = as.integer(month),
            GPP = gpp_g_o2_m2_d, ER = er_g_o2_m2_d)
days <- c(31,28,31,30,31,30,31,31,30,31,30,31)
annual_rates <- all_rates |>
  group_by(comid) |>
  summarise(n_months = n_distinct(month),
            GPP = if (n_months == 12 && all(is.finite(GPP) & GPP > 0))
              weighted.mean(GPP, days[month]) else NA_real_,
            ER = if (n_months == 12 && all(is.finite(ER) & ER > 0))
              weighted.mean(ER, days[month]) else NA_real_, .groups = "drop") |>
  select(comid, GPP, ER)
july_rates <- all_rates |> filter(month == 7) |> select(comid, GPP, ER)

# Derive HUC8 outlet trees once, independent of prediction and area screens.
all_nodes <- riv |>
  left_join(cat |> select(comid, unitarea), by = "comid") |>
  left_join(attrs, by = "comid") |>
  filter(!is.na(huc))
nodes <- all_nodes |> group_by(huc) |> group_split() |> map_dfr(split_huc) |>
  filter(!is.na(tree))
tree_base <- nodes |>
  group_by(huc, tree) |>
  summarise(n_reaches = n(), external_in = any(comid %in% external_by_huc),
            missing_link = any(is.na(nxt_dw)),
            valid_stream_area = all(is.finite(stream_area_m2) & stream_area_m2 > 0),
            .groups = "drop")
topology_huc <- tree_base |>
  group_by(huc) |>
  summarise(n_trees = n(), all_trees_intact = all(!external_in & !missing_link),
            one_tree = n() == 1, .groups = "drop")

make_tree_rates <- function(rate_data, period, proc) {
  d <- nodes |>
    left_join(rate_data |> select(comid, rate = all_of(proc)), by = "comid")
  status <- d |>
    group_by(huc, tree) |>
    summarise(all_positive = all(is.finite(rate) & rate > 0),
              positive_fraction = mean(is.finite(rate) & rate > 0),
              .groups = "drop") |>
    left_join(tree_base, by = c("huc", "tree"))
  # Fit all complete trees, including boundary-truncated trees, so that
  # the impact of that single routing decision can be counted explicitly.
  fitted <- status |> filter(all_positive, valid_stream_area) |>
    group_split(huc, tree) |>
    map_dfr(function(s) bind_cols(s |> select(huc, tree),
      fit_tree(d |> filter(huc == s$huc[1], tree == s$tree[1]))))
  status |>
    left_join(fitted |> select(huc, tree, fit_status = status, beta, r2),
              by = c("huc", "tree")) |>
    mutate(period = period, process = proc,
           fitted = fit_status == "fit")
}
tree_rates <- bind_rows(
  make_tree_rates(july_rates, "July", "GPP"),
  make_tree_rates(july_rates, "July", "ER"),
  make_tree_rates(annual_rates, "Annual", "GPP"),
  make_tree_rates(annual_rates, "Annual", "ER")) |>
  left_join(topology_huc, by = "huc") |>
  left_join(upstream_huc, by = "huc") |>
  left_join(coverage_all |> select(huc, process, completeness_pct),
            by = c("huc", "process"))
annual_coverage <- read_csv("figures/figure_3_huc8_coverage.csv",
                            col_types = cols(huc = col_character()), show_col_types = FALSE) |>
  filter(period == "Annual") |> select(huc, process, annual_completeness_pct = completeness_pct)
tree_rates <- tree_rates |> left_join(annual_coverage, by = c("huc", "process")) |>
  mutate(period_completeness = if_else(period == "July", completeness_pct,
                                       annual_completeness_pct))

select_hucs <- function(period = "July", internal_min = 90, upstream_max = 5,
                        topology = "intact_tree", min_reaches = 3,
                        require_all_trees = FALSE) {
  x <- tree_rates |>
    filter(.data$period == .env$period,
           period_completeness >= internal_min,
           n_upstream_unchecked == 0,
           is.finite(max_upstream_missing_pct),
           max_upstream_missing_pct <= upstream_max,
           fitted, n_reaches >= min_reaches)
  if (topology == "intact_tree") x <- x |> filter(!external_in, !missing_link)
  if (topology == "allow_external") x <- x |> filter(!missing_link)
  if (topology == "allow_missing_link") x <- x |> filter(!external_in)
  if (topology == "single_outlet") x <- x |>
    filter(!external_in, !missing_link, one_tree)
  if (require_all_trees) x <- x |> filter(all_trees_intact)
  x |> distinct(huc, process)
}

scenarios <- tribble(
  ~scenario, ~period, ~internal_min, ~upstream_max, ~topology, ~min_reaches, ~require_all_trees,
  "Baseline", "July", 90, 5, "intact_tree", 3, FALSE,
  "Internal area >=95%", "July", 95, 5, "intact_tree", 3, FALSE,
  "Internal area >=80%", "July", 80, 5, "intact_tree", 3, FALSE,
  "Internal area >=70%", "July", 70, 5, "intact_tree", 3, FALSE,
  "Upstream missing <=2%", "July", 90, 2, "intact_tree", 3, FALSE,
  "Upstream missing <=10%", "July", 90, 10, "intact_tree", 3, FALSE,
  "Upstream missing <=20%", "July", 90, 20, "intact_tree", 3, FALSE,
  "Single HUC8 outlet", "July", 90, 5, "single_outlet", 3, FALSE,
  "Allow external upstream input", "July", 90, 5, "allow_external", 3, FALSE,
  "Allow missing downstream link", "July", 90, 5, "allow_missing_link", 3, FALSE,
  "All outlet trees intact", "July", 90, 5, "intact_tree", 3, TRUE,
  "Minimum 10 reaches per tree", "July", 90, 5, "intact_tree", 10, FALSE,
  "Minimum 20 reaches per tree", "July", 90, 5, "intact_tree", 20, FALSE,
  "Complete-year annual rates", "Annual", 90, 5, "intact_tree", 3, FALSE)

summary <- scenarios |> pmap_dfr(function(scenario, period, internal_min,
                                    upstream_max, topology, min_reaches,
                                    require_all_trees) {
  h <- select_hucs(period, internal_min, upstream_max, topology,
                   min_reaches, require_all_trees)
  tibble(scenario = scenario, ER = sum(h$process == "ER"),
         GPP = sum(h$process == "GPP"),
         Both = sum(table(h$huc) == 2),
         Either = n_distinct(h$huc))
}) |>
  mutate(ER_change = ER - ER[scenario == "Baseline"],
         GPP_change = GPP - GPP[scenario == "Baseline"],
         Either_change = Either - Either[scenario == "Baseline"])
stopifnot(summary$GPP[1] == 1014, summary$ER[1] == 607)
print(summary, n = Inf, width = Inf)
write_csv(summary, "figures/figure_3_huc8_criteria_sensitivity.csv")
write_csv(tree_rates, "figures/figure_3_huc8_criteria_tree_audit.csv")

plot_data <- summary |> filter(scenario != "Baseline") |>
  select(scenario, ER_change, GPP_change) |>
  pivot_longer(c(ER_change, GPP_change), names_to = "process", values_to = "change") |>
  mutate(process = recode(process, ER_change = "ER", GPP_change = "GPP"),
         scenario = factor(scenario, levels = rev(summary$scenario[-1])))
fig <- ggplot(plot_data, aes(x = change, y = scenario, fill = process)) +
  geom_vline(xintercept = 0, color = "grey45") +
  geom_col(position = position_dodge(width = .7), width = .65) +
  scale_fill_manual(values = c(ER = "#D55E00", GPP = "#0072B2")) +
  labs(title = "HUC8 selection sensitivity to one criterion at a time",
       subtitle = "Change in distinct HUC8s with at least one fitted July outlet tree, relative to baseline",
       x = "Change in included HUC8s", y = NULL, fill = NULL,
       caption = "External-input and missing-link scenarios fit boundary-truncated trees and are diagnostic only. Annual scenario changes period.") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave("figures/figure_3_huc8_criteria_sensitivity.png", fig,
       width = 11, height = 7.5, dpi = 300, bg = "white")
