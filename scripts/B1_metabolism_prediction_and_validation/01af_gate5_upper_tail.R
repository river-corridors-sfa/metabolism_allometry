# B1.5a. Compare uncapped monthly rates with the full daily source distribution.
library(tidyverse)
library(patchwork)
raw <- "data/raw/dryad_data"
cache <- "data/processed/01ad_gate5"
daily <- read_csv(file.path(raw, "appling_data_06202024.csv"),
                  col_select = c(GPP, ER), show_col_types = FALSE) |>
  mutate(ER = -ER)
sites <- read_csv(file.path(raw, "scaling_dataset_Qmonth_06082024.csv"),
                  col_select = c(COMID, uparea), show_col_types = FALSE) |>
  inner_join(readRDS(file.path(cache, "locations.rds")), by = "COMID",
             relationship = "one-to-one") |>
  mutate(decade = floor(log10(uparea)),
         across(c(x, y), ~ floor(.x / 1e5) * 1e5 + 5e4))
stopifnot(nrow(daily) == 490358, nrow(sites) == 175116, !anyNA(sites))

compare <- function(process) {
  train <- daily[[process]]
  cutoff <- quantile(train, .99, names = FALSE)
  prefix <- paste0("scaling_", process, "_pred")
  og <- map_dfr(1:12, function(i) {
    path <- file.path(raw, prefix, paste0(prefix, "_", month.abb[i], ".csv"))
    read_csv(path, col_types = "dd") |> set_names(c("COMID", "OG")) |> mutate(month = i)
  })
  pairs <- read_csv(file.path(cache, paste0(process, ".csv")), col_types = "ddldd") |>
    inner_join(og, by = c("COMID", "month"), relationship = "one-to-one",
               unmatched = "error") |>
    left_join(sites, by = "COMID", relationship = "many-to-one")
  stopifnot(nrow(pairs) == 12 * nrow(sites), all(pairs$month %in% 1:12),
            !anyNA(pairs), all(is.finite(train)), all(is.finite(pairs$OG)),
            all(is.finite(pairs$D)), all(pairs$D == pmax(0, pairs$A)), cutoff > 0)
  rates <- list(Daily = train, OG = pairs$OG, D = pairs$D)
  summary <- imap_dfr(rates, function(v, source) {
    tibble(process, source, n = length(v), p95 = quantile(v, .95),
           p99 = quantile(v, .99), p999 = quantile(v, .999), maximum = max(v),
           above_daily_p99 = sum(v > cutoff), pct_above = 100 * mean(v > cutoff))
  })
  # Log spacing gives the rarest quantiles room without treating maxima as equal percentiles.
  tail_pct <- 10^seq(log10(5), -3, length.out = 200)
  curves <- imap_dfr(rates, function(v, source) {
    tibble(process, source, tail_pct, rate = quantile(v, 1 - tail_pct / 100), cutoff)
  })

  # Count crossings in both directions, including changes masked by the net difference.
  crossings <- function(...) {
    pairs |> group_by(...) |>
      summarise(process = process, n = n(), OG_pct = 100 * mean(OG > cutoff),
                D_pct = 100 * mean(D > cutoff),
                gained = sum(D > cutoff & OG <= cutoff),
                lost = sum(D <= cutoff & OG > cutoff),
                net = gained - lost, pp = 100 * net / n, .groups = "drop")
  }
  print(crossings(), width = Inf)
  print(crossings(month), width = Inf)
  area <- crossings(decade)
  print(area, width = Inf)
  grid <- crossings(x, y)
  cells <- grid |> filter(n >= 1200) |>
    sf::st_as_sf(coords = c("x", "y"), crs = 5070) |> sf::st_transform(4326)
  print(cells |> arrange(desc(pp)) |> slice(c(1:4, (n()-2):n())), width = Inf)
  list(summary = summary, curves = curves, grid = grid)
}
results <- map(c("GPP", "ER"), compare) |> list_transpose() |> map(bind_rows)
write_csv(results$summary, "figures/B1_metabolism_prediction_and_validation/01af_gate5_upper_tail.csv")

# Common scales across processes. Dashed references use the daily estimates.
theme_set(theme_minimal(base_size = 12) +
            theme(strip.text = element_text(face = "bold", size = 13),
                  panel.grid.minor = element_blank(), legend.position = "bottom"))
panels <- facet_wrap(~factor(process, levels = c("GPP", "ER")), nrow = 1)
curves <- ggplot(results$curves, aes(-log10(tail_pct), rate, colour = source)) +
  geom_hline(data = distinct(results$curves, process, cutoff),
             aes(yintercept = cutoff), linetype = 2, colour = "grey45") +
  geom_line(linewidth = 1.1) + panels +
  scale_colour_manual(NULL, values = c(Daily = "#555963", OG = "#176DA0", D = "#BD471A"),
                      breaks = c("Daily", "OG", "D"),
                      labels = c("Daily training estimates", "OG monthly", "D monthly")) +
  scale_x_continuous(breaks = -log10(c(5, 1, .1, .01, .001)),
                     labels = c("95", "99", "99.9", "99.99", "99.999")) +
  labs(x = "Percentile", y = "Rate (g O₂ m⁻² d⁻¹)",
       subtitle = "Dashed lines mark the daily 99th percentile for each process.")
maps <- ggplot(results$grid, aes(x, y, fill = pp)) +
  geom_tile(width = 1e5, height = 1e5) + coord_equal() + panels +
  scale_fill_gradientn(NULL, colours = c("#23639A", "#EBEEF1", "#F5AB62", "#A22B18"),
                       values = scales::rescale(c(-5, 0, 5, 30)), limits = c(-5, 30),
                       breaks = c(-5, 0, 5, 10, 20, 30), oob = scales::squish,
                       guide = guide_colourbar(barwidth = 18)) +
  labs(subtitle = "Change in the share above the daily threshold (D minus OG, percentage points)") +
  theme(axis.title = element_blank(), axis.text = element_blank(), panel.grid = element_blank())
fig <- curves / maps + plot_annotation(
  title = "Model D predicts more high rates, especially in the Southwest",
  caption = "Each 100 km cell compares the same reach-months. Daily estimates and monthly conditions differ in temporal support.",
  theme = theme(plot.title = element_text(face = "bold", size = 17)))
ggsave("figures/B1_metabolism_prediction_and_validation/01af_gate5_upper_tail.png", fig, width = 11, height = 9,
       dpi = 200, bg = "white", device = ragg::agg_png)
