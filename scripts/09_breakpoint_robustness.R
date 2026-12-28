# B4.2. Compare annual fits without independent-reach significance tests.
library(dplyr)
library(ggplot2)
library(tidyr)

annual <- readRDS("data/processed/07_annual_allometry_input.rds") |>
  transmute(process, huc2, huc8, x = log10(represented_area_km2),
            y = log10(cumulative_flux_g_o2_d))
stopifnot(all(is.finite(annual$x + annual$y)))
regions <- sort(unique(annual$huc2))
out <- "figures"
# Keep the B4.1 floor and vary support per segment independently of slopes.
rules <- data.frame(n = c(10, 15, 20, 10), span = c(.25, .25, .25, .50))

# Gate 8 profile: for each observed knot, residualize the hinge against
# the straight line. Cumulative sums avoid fitting thousands of regressions.
profile_knots <- function(d) {
  d <- d[order(d$x), ]
  x <- d$x
  u <- unique(x)
  if (length(u) < 20 || diff(range(x)) < 1) return(NULL)
  k <- u[between(u, quantile(x, .1), quantile(x, .9))]
  left <- match(k, u)
  j <- findInterval(k, x) + 1L
  right <- function(v) rev(cumsum(rev(v)))[j]
  r <- lm.fit(cbind(1, x), d$y)$residuals
  sx <- right(x)
  sh <- sx - k * (length(x) - j + 1)
  sxh <- right(x*x) - k*sx
  ss <- sxh - k*sh - sh^2/length(x) - (sxh - mean(x)*sh)^2/sum((x - mean(x))^2)
  gain <- (right(r*x) - k*right(r))^2 / ss
  data.frame(k, gain, n = pmin(left, length(u) - left),
             span = pmin(k - min(x), max(x) - u[left + 1]))
}

# Count distinct areas and observed span separately on x <= knot and x > knot.
candidates <- function(p, rule = 1) {
  keep <- p$n >= rules$n[rule] & p$span >= rules$span[rule]
  p[which(keep), ]
}
support <- function(p) {
  if (is.null(p)) return(rep(NA_real_, nrow(rules)))
  vapply(seq_len(nrow(rules)), function(i) {
    a <- candidates(p, i)
    if (!nrow(a)) return(NA_real_)
    best <- which.max(a$gain)
    if (best == 1 || best == nrow(a)) return(0)
    10^a$k[best]
  }, numeric(1))
}

# Compare the fitted shapes on the same held-out focal observations.
compare_models <- function(train, test) {
  a <- candidates(profile_knots(train))
  i <- which.max(a$gain)
  stopifnot(i > 1, i < nrow(a))
  k <- a$k[i]
  line <- lm(y ~ x, train)
  hinge <- lm(y ~ x + I(pmax(0, x - k)), train)
  smooth <- lm(y ~ splines::ns(x, df = 5), train)
  stopifnot(abs(deviance(line) - deviance(hinge) - a$gain[i]) < 1e-5)
  predict_all <- function(d) data.frame(OLS = predict(line, d), Hinge = predict(hinge, d),
                                       Smooth = predict(smooth, d))
  rmse <- sqrt(colMeans((as.matrix(predict_all(test)) - test$y)^2))
  stats <- data.frame(km2 = 10^k, single = unname(coef(line)[2]),
                      below = unname(coef(hinge)[2]), above = sum(coef(hinge)[2:3]), t(rmse))
  list(stats = stats, predict = predict_all, profile = a, intercept = unname(coef(line)[1]))
}

# A local search can stop at the closest peak. Check three starting ranks
# against the full profile, which requires no initialization.
local_peak <- function(a, fraction) {
  i <- round(1 + fraction * (nrow(a) - 1))
  repeat {
    neighbours <- unique(c(i, max(1, i-1), min(nrow(a), i+1)))
    best <- neighbours[which.max(a$gain[neighbours])]
    if (best == i) return(10^a$k[i])
    i <- best
  }
}

audit <- function(d) {
  full <- compare_models(d, d)
  folds <- bind_rows(lapply(regions, function(h) {
    fit <- compare_models(d[d$huc2 != h, ], d[d$huc2 == h, ])
    mutate(fit$stats, omitted = h)
  }))
  print(full$stats)
  print(sapply(c(.1, .5, .9), function(f) local_peak(full$profile, f)))
  print(support(profile_knots(d)))
  print(summarise(folds, min_km2 = min(km2), max_km2 = max(km2),
                  beats_line = sum(Hinge < OLS), beats_smooth = sum(Hinge < Smooth),
                  across(c(OLS,Hinge,Smooth), mean)))
  profiles <- lapply(split(d, d$huc8), profile_knots)
  local <- vapply(profiles, support, numeric(nrow(rules)))
  # How often do the three local starts all recover the global interior knot?
  interior_ids <- which(local[1, ] > 0)
  recovered <- vapply(interior_ids, function(i) {
    a <- candidates(profiles[[i]])
    starts <- sapply(c(.1, .5, .9), function(f) local_peak(a, f))
    all(starts == local[1, i])
  }, logical(1))
  print(c(all_starts_agree = sum(recovered), interior_fits = length(recovered)))
  counts <- mutate(rules, supported = rowSums(!is.na(local)), interior = rowSums(local > 0, na.rm = TRUE))
  counts$same_knot <- rowSums(local > 0 & sweep(local, 2, local[1, ], "=="), na.rm = TRUE)
  print(counts)
  grid <- data.frame(x = sort(c(seq(min(d$x), max(d$x), length.out = 500), log10(full$stats$km2))))
  curves <- bind_cols(grid, full$predict(grid))
  list(folds = folds, counts = counts, curves = curves, stats = mutate(full$stats, intercept = full$intercept), local = local)
}
# Use --ranges-only to skip the earlier continental cross-validation and figures.
if (!"--ranges-only" %in% commandArgs(TRUE)) {
  results <- lapply(split(annual, annual$process), function(d) {
    message(d$process[1])
    audit(d)
  })

  # Remove the fitted straight line from all three curves to make curvature visible.
  combine <- function(field) bind_rows(lapply(results, "[[", field), .id = "process")
  shared <- intersect(colnames(results$GPP$local), colnames(results$ER$local))
  print(c(interior_both = sum(results$GPP$local[1, shared] > 0 &
                                results$ER$local[1, shared] > 0, na.rm = TRUE)))
  stats <- combine("stats")
  curves <- combine("curves")
  bins <- annual |>
    mutate(bin = floor(x * 10)) |>
    summarise(x = mean(x), y = mean(y), n = n(), .by = c(process, bin))
  bins <- bins |>
    left_join(stats, by = "process") |>
    mutate(deviation = y - intercept - single*x)
  style <- theme_minimal(base_size = 13) +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
          legend.position = "top", strip.text = element_text(face = "bold"),
          plot.caption = element_text(hjust = 0), plot.margin = margin(14,18,14,14))
  shape <- ggplot(curves, aes(10^x)) +
    geom_hline(yintercept = 0, colour = "grey45", linetype = 2) +
    geom_vline(data = stats, aes(xintercept = km2), colour = "#D38151", linetype = 3) +
    geom_point(data = bins, aes(y = deviation, size = n), colour = "#475468", alpha = .65) +
    geom_line(aes(y = Hinge - OLS, colour = "Two segments"), linewidth = 1) +
    geom_line(aes(y = Smooth - OLS, colour = "Smooth curve"), linewidth = 1) +
    facet_wrap(~process) +
    scale_x_log10(breaks = 10^(2:6), labels = scales::label_log()) +
    scale_colour_manual(values = c("Two segments" = "#C05117", "Smooth curve" = "#007C83")) +
    scale_size_area(max_size = 4, guide = "none") +
    labs(title = "A smooth curve tracks the bend in annual flux",
         subtitle = "The dashed baseline is the single-slope fit. Dotted lines mark the best hinge in each panel.",
         x = "Metabolism-represented watershed area (km²)", y = "Log₁₀ flux minus straight-line fit",
         colour = NULL, caption = "Points show mean log₁₀ flux departures in 0.1-decade bins. Larger points represent more reaches. Fits use individual reaches.") +
    style
  ggsave(file.path(out, "B4_2_shape.png"), shape, width = 11, height = 5.4, dpi = 200, bg = "white")

  counts <- combine("counts") |>
    mutate(rule = paste(n, "areas /", span, "decades"), rule = factor(rule, levels = rev(unique(rule))),
           Boundary = supported - interior, Interior = interior)
  bars <- counts |> pivot_longer(c(Boundary, Interior))
  support_plot <- ggplot(bars, aes(value, rule, fill = name)) +
    geom_col(width = .65) +
    geom_text(data = counts, aes(x = interior, y = rule, label = scales::comma(interior)),
              inherit.aes = FALSE, colour = "white", fontface = "bold", hjust = 1.2) +
    facet_wrap(~process) +
    scale_fill_manual(values = c(Interior = "#16616E", Boundary = "#E8C394"), breaks = c("Interior","Boundary")) +
    scale_x_continuous(limits = c(0,1898), breaks = c(0,500,1000,1500,1898)) +
    labs(title = "How many HUC8s support a breakpoint away from the search limits?",
         subtitle = "Each rule applies separately below and above the knot. Labels count interior fits.",
         x = "HUC8s out of 1,898 per process", y = NULL, fill = NULL,
         caption = "Unfilled space indicates insufficient support. An interior optimum alone does not establish a transition.") +
    style
  ggsave(file.path(out, "B4_2_support.png"), support_plot, width = 11, height = 4.6, dpi = 200, bg = "white")
}

# B4.2b. Compare segment spans on the same profile, retaining both endpoints.
fit_ranges <- function(d) {
  p <- profile_knots(d)
  if (is.null(p)) return(NULL)
  u <- sort(unique(d$x))
  bind_rows(lapply(c(0, .10, .25, .50), function(limit) {
    a <- p[p$n >= 10 & p$span >= limit, ]
    if (!nrow(a)) return(NULL)
    i <- which.max(a$gain)
    k <- a$k[i]
    position <- if (nrow(a) == 1) "only" else if (i == 1) "lower" else
      if (i == nrow(a)) "upper" else "interior"
    b <- lm.fit(cbind(1, d$x, pmax(0, d$x - k)), d$y)$coefficients
    lo <- u[u <= k]
    hi <- u[u > k]
    data.frame(min_span = limit, position, knot_km2 = 10^k, below = b[2], above = b[2]+b[3],
               n_below = length(lo), n_above = length(hi), span_below = diff(range(lo)),
               span_above = diff(range(hi)), reaches = nrow(d), median_km2 = 10^median(d$x),
               max_km2 = 10^max(d$x))
  }))
}
fit_hucs <- function(d) {
  groups <- split(d, d$huc8)
  bind_rows(lapply(groups, fit_ranges), .id = "huc8")
}
fits <- bind_rows(lapply(split(annual, annual$process), fit_hucs), .id = "process") |>
  as_tibble() |>
  mutate(huc2 = substr(huc8, 1, 2), boundary = position != "interior")
stopifnot(!anyDuplicated(fits[c("process","huc8","min_span")]),
          all(fits$n_below >= 10 & fits$n_above >= 10),
          all(fits$span_below >= fits$min_span & fits$span_above >= fits$min_span),
          all(is.finite(fits$below + fits$above)))
# Fix outer fences from all baseline fits for each process, never use them to filter.
outer_tail <- function(x, reference) {
  q <- quantile(reference, c(.25, .75))
  x < q[1] - 3*diff(q) | x > q[2] + 3*diff(q)
}
fits <- fits |>
  mutate(low_tail = outer_tail(below, below[min_span == 0]),
         high_tail = outer_tail(above, above[min_span == 0]), .by = process)
base <- filter(fits, min_span == 0)
populations <- bind_rows(mutate(base, group = "All"),
                         mutate(base, group = if_else(boundary, "Boundary", "Interior")))
summary_table <- bind_rows(mutate(fits, group = "All"), filter(populations, group != "All")) |>
  summarise(hucs = n(), interior = sum(!boundary), boundary_count = sum(boundary),
            lower = sum(position == "lower"), upper = sum(position == "upper"),
            only = sum(position == "only"), regions = n_distinct(huc2),
            across(c(knot_km2, below, above), list(median = median, iqr = IQR)),
            extreme_below = sum(low_tail), extreme_above = sum(high_tail),
            max_abs_below = max(abs(below)), max_abs_above = max(abs(above)),
            .by = c(process, min_span, group)) |> arrange(process, min_span, group)
# Reproduce the earlier quarter-decade results and track the narrowest segments.
quarter <- filter(summary_table, min_span == .25) |> arrange(process)
stopifnot(all(quarter$hucs == c(1858,1871)), all(quarter$interior == c(1151,1221)))
print(summarise(base, narrow = sum(pmin(span_below,span_above) < .10),
                narrow_interior = sum(!boundary & pmin(span_below,span_above) < .10), .by = process))
print(summarise(base, across(c(knot_km2, below, above), median), .by = c(process,position)))
saveRDS(fits, "data/processed/09_huc8_breakpoint_sensitivity.rds")
readr::write_csv(summary_table, file.path(out, "B4_2b_sensitivity.csv"))

# Compare refits with the baseline restricted to the identical set of IDs.
matched <- inner_join(fits, select(base, process, huc8, knot_km2, below, above),
                      by = c("process","huc8"), suffix = c("", "_base"), relationship = "many-to-one")
stopifnot(nrow(matched) == nrow(fits))
print(as.data.frame(summarise(matched, changed = sum(knot_km2 != knot_km2_base),
  across(c(knot_km2_base, below_base, above_base), median),
  .by = c(process,min_span))), digits = 5)
print(summarise(populations, across(c(reaches,median_km2,max_km2), median),
                .by = c(process,group)))
representation <- fits |>
  summarise(total = n(), boundary_pct = 100*mean(boundary), .by = c(process,huc2,min_span)) |>
  group_by(process,huc2) |> mutate(lost = total[min_span == 0] - total) |> ungroup()
print(representation |> filter(min_span == 0) |> arrange(process,boundary_pct), n = 36)
print(representation |> group_by(process,min_span) |> slice_max(lost,n=1,with_ties=FALSE))

# All fits enter the empirical distributions. Zoom only after computing shares.
library(cowplot)
populations <- populations |>
  mutate(process = factor(process, c("GPP", "ER")),
         group = factor(group, c("Boundary", "Interior", "All")))
panel <- function(metric, label, limits, show_headers = FALSE) {
  p <- ggplot(populations, aes(.data[[metric]], colour = group, linetype = group)) +
    stat_ecdf(linewidth = .9, pad = FALSE) +
    facet_wrap(~process, nrow = 1) +
    coord_cartesian(xlim = limits, expand = FALSE) +
    scale_y_continuous(labels = scales::label_percent(), breaks = (0:4)/4) +
    scale_colour_manual(values = c(Boundary = "#C75122", Interior = "#007D80", All = "#243149")) +
    scale_linetype_manual(values = c(Boundary = "solid", Interior = "solid", All = "dashed")) +
    labs(x = label, y = "Share at or below", colour = NULL, linetype = NULL) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none", panel.grid.minor = element_blank(), panel.spacing = grid::unit(2, "lines"),
          strip.text = if (show_headers) element_text(face = "bold", size = 14) else element_blank(),
          axis.title.x = element_text(face = "bold"), legend.key.width = grid::unit(2, "lines"))
  if (metric == "knot_km2") p <- p + scale_x_log10(breaks = c(30,50,100,200,400))
  p
}
pdf(NULL)  # Build the shared legend without writing a default Rplots.pdf.
top <- panel("knot_km2", "Breakpoint area (km², log scale)", c(24,450), TRUE)
g <- ggplotGrob(top + theme(legend.position = "bottom"))
legend <- g$grobs[[match("guide-box-bottom", g$layout$name)]]
plots <- plot_grid(top, panel("below", "Slope below the breakpoint", c(0,16)),
                   panel("above", "Slope above the breakpoint", c(.65,2.05)),
                   ncol = 1, align = "v", rel_heights = c(1.12,1,1))
sizes <- populations |> count(process, group) |> pivot_wider(names_from = group, values_from = n)
labels <- with(sizes, paste(process, scales::comma(Interior), "interior +", Boundary, "boundary"))
comparison <- ggdraw() +
  draw_label("Boundary fits tend to place the bend at smaller watershed areas",
             x = .025, y = .96, hjust = 0, size = 17, fontface = "bold") +
  draw_label(paste("No minimum segment span", paste(labels, collapse = "    |    "), sep = "    •    "),
             x = .025, y = .92, hjust = 0, size = 12) +
  draw_plot(legend, 0, .85, 1, .06) +
  draw_plot(plots, .015, .055, .96, .79) +
  draw_label("Each HUC8 counts once per group. Axes zoom in on the distributions. All fits enter the percentages.",
             x = .025, y = .025, hjust = 0, size = 11)
ggsave(file.path(out, "B4_2b_boundary.png"), comparison, width = 11, height = 9, dpi = 200, bg = "white")
invisible(dev.off())
