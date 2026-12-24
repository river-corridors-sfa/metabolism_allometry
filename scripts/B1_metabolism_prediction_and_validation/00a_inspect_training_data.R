# B1.1 | Inspect Maavara responses before any eligibility rule or train/test split.
# Run from the repository root with Rscript scripts/B1_metabolism_prediction_and_validation/00a_inspect_training_data.R
source("scripts/00_setup.R")

# Read only the two daily rates. Keep every row, including unusual signs.
training <- read_csv("data/raw/dryad_data/appling_data_06202024.csv",
  col_select = c(GPP, ER),
  col_types = cols(GPP = col_double(), ER = col_double()))

# Match 01a: negate ER so oxygen consumption is positive. abs() would hide reversals.
rates <- training |>
  mutate(ER = -ER) |>
  pivot_longer(everything(), names_to = "process", values_to = "rate") |>
  mutate(
    process = factor(process, levels = c("GPP", "ER"), labels = c("GPP", "ER (−raw ER)")),
    sign = factor(sign(rate), levels = -1:1, labels = c("Negative", "Zero", "Positive"))
  )

# Keep empty sign classes in the summary. Percentages use all rows per process.
counts <- rates |>
  count(process, sign, .drop = FALSE) |>
  group_by(process) |>
  mutate(percent = 100 * n / sum(n)) |>
  ungroup()
print(counts)
ranges <- rates |> group_by(process) |> summarise(minimum = min(rate), maximum = max(rate))
print(ranges)

# Put exact counts above each distribution, independent of histogram bin width.
headers <- counts |>
  group_by(process) |>
  summarise(label = paste(sign, scales::comma(n), sprintf("(%.2f%%)", percent),
                          collapse = "     •     "))

# Align bin edges at zero. A square-root count scale makes sparse tails visible.
base <- ggplot(rates, aes(rate, fill = sign)) +
  facet_wrap(~ process, ncol = 1) +
  scale_fill_manual(values = c(Negative = "#C25428", Zero = "#454555", Positive = "#087D80"),
                    drop = FALSE) +
  scale_y_sqrt(labels = scales::comma, expand = expansion(mult = c(0, 0.16))) +
  labs(x = NULL, y = "Observations per bin", fill = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.text = element_text(face = "bold", hjust = 0),
        strip.background = element_rect(fill = "#EDF2F4", colour = NA))

full <- base +
  geom_histogram(binwidth = 1, boundary = 0, position = "identity", show.legend = TRUE) +
  geom_vline(xintercept = 0, linewidth = 0.35) +
  geom_label(fill = "white", linewidth = 0, data = headers, aes(x = -50, y = Inf, label = label),
            inherit.aes = FALSE, hjust = 0, vjust = 1, size = 3.4) +
  geom_point(data = ranges, aes(minimum, 0), inherit.aes = FALSE, colour = "#C25428") +
  geom_point(data = ranges, aes(maximum, 0), inherit.aes = FALSE, colour = "#087D80") +
  scale_x_continuous(breaks = seq(-40, 120, 20)) +
  labs(title = "Full range", subtitle = "Bin width 1  •  Dots mark the minimum and maximum")

# Zoom after binning so the close-up does not change the training population.
near_zero <- base +
  geom_histogram(binwidth = 0.05, boundary = 0, position = "identity", show.legend = TRUE) +
  geom_vline(xintercept = 0, linewidth = 0.35) +
  coord_cartesian(xlim = c(-1, 1)) +
  labs(title = "Near zero", subtitle = "Bin width 0.05", y = NULL)

diagnostic <- (full | near_zero) +
  plot_layout(widths = c(1.6, 1), guides = "collect") +
  plot_annotation(
    title = "Maavara training rates before eligibility screening",
    subtitle = "Daily rate (g O₂ m⁻² d⁻¹)    •    ER sign reversed    •    Square-root count axes"
  )

ggsave("figures/B1_metabolism_prediction_and_validation/00a_training_distributions.png", diagnostic,
       width = 13, height = 8, dpi = 180, bg = "white")
