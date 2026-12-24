# B1.2 | Run from the repository root before making eligibility decisions.
library(tidyverse)

# Read the responses, reported bounds and six predictors per process from 01a.
training <- read_csv(
  "data/raw/dryad_data/appling_data_06202024.csv",
  col_select = c(site_name, GPP:GPP.upper, ER:ER.upper, doy, temp.water,
                 discharge, shortwave, TCC_mean, uparea_prop_shrubs, uparea_prop_wet),
  col_types = cols(.default = col_double(), site_name = col_character())
)

# Reverse the ER endpoints as well as their signs. Keep land cover process-specific.
rates <- bind_rows(
  training |> transmute(process = "GPP", site_name, rate = GPP,
    lower = GPP.lower, upper = GPP.upper, doy, temp.water, discharge,
    shortwave, TCC_mean, land = uparea_prop_shrubs),
  training |> transmute(process = "ER", site_name, rate = -ER,
    lower = -ER.upper, upper = -ER.lower, doy, temp.water, discharge,
    shortwave, TCC_mean, land = uparea_prop_wet)
) |> mutate(process = factor(process, levels = c("GPP", "ER")))

# Reconcile with 00a before any subsets. Missing values would change denominators.
print(count(rates, process, sign(rate)))
stopifnot(!anyNA(rates), all(rates$lower <= rates$upper),
          all(rates$rate != 0), nrow(training) == 490358,
          sum(training$GPP < 0) == 50461, sum(training$ER > 0) == 43010)

# 1. Dryad README describes percentiles for prediction scenarios, but does not
# explicitly define the coverage of these training bounds. Use them as supplied.
# Compare distance to zero with distance to the upper endpoint, allowing asymmetry.
negative <- rates |>
  filter(rate < 0) |>
  mutate(overlap = lower <= 0 & upper >= 0, reach = upper - rate,
         ratio = abs(rate) / reach)
stopifnot(all(negative$reach > 0))
intervals <- negative |>
  group_by(process) |>
  summarise(n = n(), crossing = sum(overlap), fraction = mean(overlap),
            magnitude = median(abs(rate)), upper_distance = median(reach),
            median_ratio = median(ratio), outside = sum(rate < lower | rate > upper))
print(intervals, width = Inf)

style <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "bottom", plot.title = element_text(face = "bold"))

uncertainty <- ggplot(negative, aes(ratio)) +
  stat_ecdf(pad = FALSE, colour = "#087D80", linewidth = 1) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_text(data = intervals, aes(x = 0.0005, y = 0.78,
    label = paste0(scales::percent(fraction, accuracy = 0.1), "\ninclude zero")),
    hjust = 0.5) +
  facet_wrap(~process) +
  scale_x_log10(breaks = c(.0001, .01, 1, 10), labels = c("0.0001", "0.01", "1", "10")) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "How often do negative estimates have intervals that include zero?",
       subtitle = "At or below 1, the reported upper bound reaches zero or higher. ER is sign-adjusted.",
       x = "Absolute estimate / distance from estimate to upper bound (log scale)",
       y = "Cumulative share of negative estimates") + style
ggsave("figures/B1_metabolism_prediction_and_validation/00b_uncertainty.png", uncertainty, width = 11, height = 5, dpi = 160)

# 2. Compare within-site fractions and keep sample sizes visible.
sites <- rates |>
  group_by(process, site_name) |>
  summarise(days = n(), negatives = sum(rate < 0), fraction = negatives / days,
            .groups = "drop") |>
  group_by(process) |>
  mutate(overall = sum(negatives) / sum(days),
         # Total variation measures how much site weight shifts after exclusion.
         shift = (days - negatives) / sum(days - negatives) - days / sum(days))
print(sites |> summarise(sites = n(), lost = sum(days == negatives),
  q25 = quantile(fraction, .25), median = median(fraction), q75 = quantile(fraction, .75),
  maximum = max(fraction), site_tv = sum(abs(shift)) / 2))
print(sites |> slice_max(negatives, n = 5))
print(sites |> slice_max(fraction, n = 3))

spatial <- ggplot(sites, aes(days, fraction)) +
  geom_hline(data = distinct(sites, process, overall), aes(yintercept = overall),
             linetype = 2, colour = "#B54C24") +
  geom_point(alpha = .6, colour = "#145E74", size = 2) +
  facet_wrap(~process) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "How often are rates negative at each monitoring site?",
       subtitle = "Each point represents one site. Dashed lines show the pooled fraction across observations. ER is sign-adjusted.",
       x = "Observations at site", y = "Negative observations / site total") + style
ggsave("figures/B1_metabolism_prediction_and_validation/00b_sites.png", spatial, width = 11, height = 5, dpi = 160)

# 3. Compare empirical cumulative distributions at each distinct predictor value.
# Group ties first. Each population has its own denominator, including for land cover.
predictors <- rates |>
  pivot_longer(doy:land, names_to = "predictor", values_to = "value") |>
  group_by(process, predictor, value) |>
  summarise(full = n(), positive = sum(rate > 0), .groups = "drop") |>
  arrange(process, predictor, value) |>
  group_by(process, predictor) |>
  mutate(full_cdf = cumsum(full) / sum(full),
         positive_cdf = cumsum(positive) / sum(positive),
         gap = 100 * (positive_cdf - full_cdf))
# Maximum absolute gap (KS distance in percentage points), with sign and threshold.
# Descriptive only: the samples overlap and observations repeat within sites.
peaks <- predictors |> slice_max(abs(gap), n = 1, with_ties = FALSE)
print(peaks |> select(process, predictor, value, full_cdf, positive_cdf, gap), n = Inf)

# Plot the difference so small shifts remain visible. Use full-population
# cumulative share on x to keep skewed predictors and tied values on a common scale.
environment <- ggplot(predictors, aes(full_cdf, gap)) +
  geom_hline(yintercept = 0, colour = "grey65") +
  geom_line(colour = "#087D80", linewidth = .7) +
  geom_point(data = peaks, colour = "#B54C24") +
  geom_text(data = peaks, aes(x = .98, y = Inf, label = sprintf("%+.2f pp", gap)),
            hjust = 1, vjust = 1.2, size = 3.4) +
  facet_grid(process ~ predictor) +
  scale_x_continuous(breaks = c(0, .5, 1), labels = scales::percent) +
  scale_y_continuous(expand = expansion(mult = c(.08, .22))) +
  labs(title = "How does positive-only selection change predictor distributions?",
       subtitle = "Positive values mean more weight below a threshold after exclusion. Dots mark the largest absolute gaps.",
       x = "Full sample at or below each predictor threshold",
       y = "Positive-only minus full cumulative share (pp)",
       caption = "Land = upstream shrub fraction for GPP and wetland fraction for sign-adjusted ER. Lines connect observed thresholds.") + style
ggsave("figures/B1_metabolism_prediction_and_validation/00b_predictors.png", environment, width = 14, height = 6, dpi = 160)
