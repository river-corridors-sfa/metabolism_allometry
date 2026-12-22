# July GPP: allow multiple independent outlet trees per HUC8.
library(tidyverse)
library(sf)

flow <- read_csv("figures/figure_3_gpp_huc8_selection_flow_audit.csv",
                 col_types = cols(huc = col_character()), show_col_types = FALSE)
candidate_hucs <- flow$huc[flow$upstream %in% TRUE]
riv <- st_read("data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp", quiet = TRUE) |>
  st_drop_geometry() |>
  transmute(comid = as.character(comid), nxt_dw = as.character(nxt_dw))
cat <- st_read("data/processed/merit_data/03_cat_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp", quiet = TRUE) |>
  st_drop_geometry() |>
  transmute(comid = as.character(comid), huc = as.character(huc),
            unitarea = as.numeric(unitarea))
riv <- riv |> left_join(cat |> select(comid, huc), by = "comid")
attrs <- read_csv("data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv",
                  col_select = c(COMID, lengthkm, merit_width),
                  col_types = cols(COMID = col_character(), .default = col_double()),
                  show_col_types = FALSE) |>
  transmute(comid = COMID, stream_area_m2 = lengthkm * 1000 * merit_width)
gpp <- readRDS("data/processed/03_filtered_no_uparea_monthly_metabolism.rds") |>
  as_tibble() |> filter(month == 7) |>
  transmute(comid = as.character(comid), rate = gpp_g_o2_m2_d)
network <- riv |>
  filter(huc %in% candidate_hucs) |>
  left_join(cat |> select(comid, unitarea), by = "comid") |>
  left_join(attrs, by = "comid") |>
  left_join(gpp, by = "comid")
stopifnot(!anyDuplicated(riv$comid), !anyDuplicated(network$comid))
external_targets <- riv |> filter(!(huc %in% candidate_hucs)) |>
  select(nxt_dw) |> filter(!is.na(nxt_dw)) |> distinct() |> pull(nxt_dw)
# Also count mapped input from another candidate HUC8.
external_by_huc <- riv |>
  select(source_huc = huc, nxt_dw) |>
  inner_join(riv |> select(nxt_dw = comid, target_huc = huc), by = "nxt_dw") |>
  filter(source_huc != target_huc) |>
  distinct(nxt_dw) |> pull(nxt_dw)
external_targets <- union(external_targets, external_by_huc)

split_huc <- function(d) {
  ids <- d$comid; n <- length(ids)
  parent <- match(d$nxt_dw, ids)
  parent[is.na(parent)] <- 0L
  roots <- rep(NA_integer_, n); cyclic <- rep(FALSE, n)
  for (i in seq_len(n)) {
    if (!is.na(roots[i]) || cyclic[i]) next
    trail <- integer(); j <- i
    while (j > 0L && is.na(roots[j]) && !(j %in% trail)) {
      trail <- c(trail, j); j <- parent[j]
    }
    if (j > 0L && j %in% trail) { cyclic[trail] <- TRUE; next }
    root <- if (j == 0L) tail(trail, 1) else roots[j]
    roots[trail] <- root
  }
  d$tree <- ifelse(is.na(roots), NA_character_, ids[roots])
  d$cyclic <- cyclic
  d
}
trees <- network |> group_by(huc) |> group_split() |> map_dfr(split_huc)
stopifnot(nrow(trees) == nrow(network))

tree_status <- trees |>
  filter(!is.na(tree)) |>
  group_by(huc, tree) |>
  summarise(n_reaches = n(), local_area_km2 = sum(unitarea),
            external_in = any(comid %in% external_targets),
            missing_downstream = any(is.na(nxt_dw)),
            positive_GPP = all(is.finite(rate) & rate > 0),
            valid_stream_area = all(is.finite(stream_area_m2) & stream_area_m2 > 0),
            .groups = "drop") |>
  mutate(usable_topology = !external_in & !missing_downstream,
         complete = usable_topology & positive_GPP & valid_stream_area)

fit_tree <- function(d) {
  n <- nrow(d)
  parent <- match(d$nxt_dw, d$comid); parent[is.na(parent)] <- 0L
  incoming <- tabulate(parent[parent > 0L], nbins = n)
  flux <- d$rate * d$stream_area_m2
  surface <- d$stream_area_m2
  queue <- which(incoming == 0L); head <- 1L
  while (head <= length(queue)) {
    i <- queue[head]; head <- head + 1L
    j <- parent[i]
    if (j > 0L) {
      flux[j] <- flux[j] + flux[i]; surface[j] <- surface[j] + surface[i]
      incoming[j] <- incoming[j] - 1L
      if (incoming[j] == 0L) queue <- c(queue, j)
    }
  }
  if (head - 1L != n || n < 3 || n_distinct(surface) < 3)
    return(tibble(status = "insufficient_variation", beta = NA_real_, r2 = NA_real_))
  stopifnot(sum(parent == 0L) == 1,
            abs(sum(flux[parent == 0L]) - sum(d$rate * d$stream_area_m2)) <
              1e-6 * sum(d$rate * d$stream_area_m2))
  m <- lm(log10(flux) ~ log10(surface))
  tibble(status = "fit", beta = unname(coef(m)[2]), r2 = summary(m)$r.squared)
}
fits <- tree_status |> filter(complete) |> group_split(huc, tree) |>
  map_dfr(function(s) bind_cols(s, fit_tree(trees |>
    filter(huc == s$huc[1], tree == s$tree[1]))))
tree_status <- tree_status |>
  left_join(fits |> select(huc, tree, status, beta, r2), by = c("huc", "tree")) |>
  mutate(status = case_when(!usable_topology ~ "external_or_missing_link",
                            !positive_GPP ~ "nonpositive_or_missing_GPP",
                            !valid_stream_area ~ "invalid_stream_area",
                            !is.na(status) ~ status,
                            TRUE ~ "not_fit"))

by_huc <- flow |>
  left_join(tree_status |> group_by(huc) |>
              summarise(n_trees = n(), n_topology_ok = sum(usable_topology),
                        n_complete = sum(complete), n_fitted = sum(status == "fit"),
                        .groups = "drop"), by = "huc") |>
  mutate(across(c(n_trees, n_topology_ok, n_complete, n_fitted), ~replace_na(.x, 0L)))
stages <- tibble(stage = c("All mapped HUC8s", "≥90% internal GPP area",
                           "≤10% upstream area missing at every reach",
                           "At least one intact outlet tree",
                           "At least one complete positive-GPP tree",
                           "At least one fitted outlet tree"),
                 n_huc8 = c(nrow(by_huc), sum(by_huc$internal, na.rm = TRUE),
                            sum(by_huc$upstream, na.rm = TRUE),
                            sum(by_huc$n_topology_ok > 0),
                            sum(by_huc$n_complete > 0), sum(by_huc$n_fitted > 0)))
stopifnot(all(diff(stages$n_huc8) <= 0))
dir.create("figures", showWarnings = FALSE)
write_csv(stages, "figures/figure_3_gpp_multi_outlet_flow.csv")
write_csv(by_huc, "figures/figure_3_gpp_multi_outlet_huc_audit.csv")
write_csv(tree_status, "figures/figure_3_gpp_multi_outlet_tree_audit.csv")
print(stages, n = Inf)
cat("Fitted outlet trees: ", sum(tree_status$status == "fit"),
    "; distinct HUC8s: ", sum(by_huc$n_fitted > 0), ".\n", sep = "")
print(tree_status |> count(status), n = Inf)

mapped <- st_read("data/processed/04c_huc08_boundaries.gpkg", quiet = TRUE) |>
  transmute(huc = as.character(huc8)) |>
  left_join(by_huc |> select(huc, n_fitted), by = "huc") |>
  mutate(class = if_else(n_fitted > 0, "At least one fitted GPP tree", "Not included")) |>
  st_transform(5070)
fig <- ggplot(mapped) +
  geom_sf(aes(fill = class), color = "white", linewidth = .08) +
  scale_fill_manual(values = c("At least one fitted GPP tree" = "#0072B2",
                               "Not included" = "#D7D7D7"), name = NULL) +
  coord_sf(datum = NA) +
  labs(title = "July GPP HUC8s with at least one eligible outlet tree",
       subtitle = "10% internal and upstream area screens; multiple HUC8 outlets allowed",
       caption = "Blue indicates at least one intact, fully predicted tree with a successful allometric fit.") +
  theme_void(base_size = 12) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
ggsave("figures/figure_3_gpp_multi_outlet_huc_map.png", fig,
       width = 12, height = 8, dpi = 300, bg = "white")
