# Annual mean daily rates (g O2 m^-2 d^-1), using a non-leap climatological year.
library(tidyverse)
library(patchwork)
cache <- "data/processed/01ad_gate5"
days <- c(31,28,31,30,31,30,31,31,30,31,30,31)
sites <- read_csv("data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv",
                  col_select = c(COMID, uparea), show_col_types = FALSE)
stopifnot(nrow(sites) == 175116, !anyDuplicated(sites$COMID), all(sites$uparea > 0))

annual <- function(process) {
  m <- read_csv(file.path(cache, paste0(process, ".csv")), col_types = "ddldd")
  stopifnot(!nrow(problems(m)), nrow(m) == 12 * nrow(sites),
            all(m$COMID %in% sites$COMID), all(m$month %in% 1:12),
            !anyDuplicated(m[c("COMID", "month")]), identical(m$D, pmax(0, m$A)),
            !any(is.infinite(m$A)))
  # Missing months propagate through both sums. Only D* drops zero days.
  a <- m |> mutate(w = days[month]) |>
    group_by(COMID) |>
    summarise(process = process, missing_months = sum(is.na(D)),
              zero_months = sum(D == 0, na.rm = TRUE),
              positive_days = sum(w * (D > 0)),
              numerator = sum(w * D),
              A = sum(w * A) / 365, D = numerator / 365,
              D_star = numerator / na_if(positive_days, 0),
              .groups = "drop") |>
    select(-numerator)
  stopifnot(identical(is.na(a$A), a$missing_months > 0),
            identical(is.na(a$D), is.na(a$A)),
            identical(is.na(a$D_star), is.na(a$D) | a$zero_months == 12),
            all(a$D >= 0 & a$D >= a$A, na.rm = TRUE),
            all(a$D_star >= a$D, na.rm = TRUE))
  a
}
rates <- map_dfr(c("GPP", "ER"), annual) |> left_join(sites, by = "COMID")
saveRDS(rates, "data/processed/01ag_gate6_annual.rds")

# Compare treatments on paired reaches. D* is conditional on positive months.
d <- rates |> filter(missing_months == 0) |>
  mutate(floor_gain = D - A, exclusion_gain = D_star - D,
         decade = floor(log10(uparea)), process = factor(process, c("GPP", "ER")))
summary <- d |> group_by(process) |>
  summarise(n_A = sum(!is.na(A)), n_D = sum(!is.na(D)), n_D_star = sum(!is.na(D_star)),
            negative_A = sum(A < 0), any_zero = sum(zero_months > 0),
            six_plus = sum(zero_months >= 6), all_zero = sum(zero_months == 12),
            mean_A = mean(A), mean_D = mean(D), mean_D_paired = mean(D[!is.na(D_star)]),
            mean_D_star = mean(D_star, na.rm = TRUE), mean_D_minus_A = mean(floor_gain),
            mean_star_minus_D = mean(exclusion_gain, na.rm = TRUE),
            floor_gain_affected = mean(floor_gain[zero_months > 0]),
            exclusion_gain_affected = mean(exclusion_gain[zero_months > 0], na.rm = TRUE))
write_csv(summary, "figures/B1_metabolism_prediction_and_validation/01ag_gate6.csv")
print(count(d, process, zero_months), n = Inf)

patterns <- function(data, ...) {
  data |> group_by(process, ...) |>
    summarise(n = n(), any_zero = 100 * mean(zero_months > 0),
              persistent = 100 * mean(zero_months >= 6),
              all_zero = 100 * mean(zero_months == 12),
              floor_gain = mean(floor_gain), exclusion_gain = mean(exclusion_gain, na.rm = TRUE),
              .groups = "drop")
}
area <- patterns(d, decade)
print(area, width = Inf)
grid <- d |> left_join(readRDS(file.path(cache, "locations.rds")), by = "COMID",
                      relationship = "many-to-one") |>
  mutate(across(c(x, y), ~ floor(.x / 1e5) * 1e5 + 5e4)) |>
  patterns(x, y)
stopifnot(!anyNA(grid[c("x","y")]))
hot <- grid |> filter(n >= 100) |> group_by(process) |>
  filter(floor_gain == max(floor_gain) | exclusion_gain == max(exclusion_gain) |
           all_zero == max(all_zero) & all_zero > 0)
print(hot |> sf::st_as_sf(coords = c("x", "y"), crs = 5070) |> sf::st_transform(4326), width = Inf)

theme_set(theme_minimal(base_size = 12) +
            theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
                  legend.position = "bottom"))
lines_by_area <- function(cols, labels, title) {
  area |> pivot_longer(all_of(cols)) |>
    ggplot(aes(decade, value, colour = factor(name, levels = cols))) +
    geom_line(linewidth = 1) + geom_point(size = 2.5) +
    facet_wrap(~process, scales = "free_y") +
    scale_y_continuous(limits = c(0, NA)) +
    scale_x_continuous(breaks = 1:6, labels = scales::label_math(10^.x)) +
    scale_colour_manual(NULL, values = c("#165C83", "#CC521C", "#713788"), labels = labels) +
    labs(title = title, x = NULL, y = NULL)
}
zeros <- lines_by_area(c("any_zero", "persistent", "all_zero"),
                       c("At least one month", "Six or more months", "All year"),
                       "Reaches with zero rates under D (%)")
gains <- lines_by_area(c("floor_gain", "exclusion_gain"),
                       c("D minus A", "D* minus D on paired reaches"),
                       "Mean increase in annual rate (g O₂ m⁻² d⁻¹)") +
  labs(x = "Lower bound of upstream area band (km²)")
fig <- zeros / gains + plot_annotation(
  caption = "Each area band spans one power of ten. Vertical scales differ by process. D* omits zero months.")
ggsave("figures/B1_metabolism_prediction_and_validation/01ag_gate6_area.png", fig, width = 11, height = 8, dpi = 200,
       bg = "white", device = ragg::agg_png)

# Use separate colour scales to reveal the smaller changes in GPP.
maps <- function(p) {
  grid |> filter(process == p) |>
    pivot_longer(c(floor_gain, exclusion_gain)) |>
    mutate(metric = if_else(name == "floor_gain", "D minus A", "D* minus D")) |>
    ggplot(aes(x, y, fill = value)) +
    geom_tile(width = 1e5, height = 1e5) + coord_equal() +
    facet_wrap(~metric) + labs(title = p) +
    scale_fill_viridis_c(NULL, option = "magma", direction = -1, transform = "sqrt",
                         limits = c(0, NA), na.value = "grey70") +
    theme_void(base_size = 12) + theme(plot.title = element_text(face = "bold"))
}
fig <- maps("GPP") / maps("ER") + plot_annotation(
  title = "Mean increase in annual rate by 100 km cell (g O₂ m⁻² d⁻¹)",
  caption = "Scales differ by process. D* minus D excludes all-zero reaches. Grey indicates no paired estimate.")
ggsave("figures/B1_metabolism_prediction_and_validation/01ag_gate6_map.png", fig, width = 11, height = 8, dpi = 200,
       bg = "white", device = ragg::agg_png)
