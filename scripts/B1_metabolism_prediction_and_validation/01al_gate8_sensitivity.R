# Compare inclusive screens on routed reaches. No HUC-wide exclusion.
library(tidyverse)
d <- readRDS("data/processed/01ak_gate8_routed.rds")
limits <- c(5, 10, 15)

# One continuous hinge. Profile every observed knot in the 10–90% range
# using cumulative cross-products, then refine near the best knot.
fit_curve <- function(area, flux) {
  i <- order(area)
  x <- log10(area[i])
  y <- log10(flux[i])
  n <- length(x)
  linear <- lm.fit(cbind(1, x), y)
  r <- linear$residuals
  bounds <- quantile(x, c(.1, .9))
  k <- sort(unique(c(bounds, x[between(x, bounds[1], bounds[2])])))
  j <- findInterval(k, x) + 1
  right <- function(v) rev(cumsum(rev(v)))[j]
  # Reduction in squared error from adding the hinge to the straight line.
  sx <- right(x)
  sxh <- right(x*x) - k*sx
  sh <- sx - k*(n-j+1)
  variance <- sxh - k*sh - sh^2/n - (sxh - mean(x)*sh)^2/sum((x-mean(x))^2)
  gain <- (right(r*x) - k*right(r))^2 / variance
  best <- which.max(gain)
  model <- function(t) lm.fit(cbind(1, x, pmax(0, x-t)), y)
  loss <- function(t) sum(model(t)$residuals^2)
  interval <- k[c(max(1,best-1), min(length(k),best+1))]
  knot <- optimize(loss, interval, tol = 1e-9)$minimum
  b <- model(knot)$coefficients
  stopifnot(abs(loss(k[best]) - (sum(r^2)-max(gain))) < 1e-5,
            loss(knot) <= loss(k[best]) + 1e-6)
  tibble(exponent = linear$coefficients[2], breakpoint_km2 = 10^knot,
         below = b[2], above = b[2]+b[3], boundary = min(abs(bounds-knot)) < 1e-5)
}

analyze <- function(process_id, limit) {
  z <- filter(d, process == process_id) |> mutate(keep = worst <= limit)
  a <- filter(z, keep)
  stopifnot(all(a$flux > 0 & a$valid_land > 0),
            all(z$keep == (z$hydro <= limit & z$terrestrial <= limit & z$aquatic <= limit)))
  # HUC8 fit support follows the previous H2 rule on the primary axis.
  huc <- z |> group_by(huc8) |>
    summarise(n = n(), retained = sum(keep), pct = 100*mean(keep),
              eligible = n_distinct(valid_land[keep]) >= 20 &&
                diff(range(log10(valid_land[keep]))) >= 1, .groups = "drop")
  counts <- tibble(reaches = nrow(a), retained_pct = 100*mean(z$keep),
                   huc8_any = sum(huc$retained > 0), huc8_eligible = sum(huc$eligible),
                   median_km2 = median(a$uparea), p95_km2 = quantile(a$uparea,.95),
                   fail_hydro = sum(z$hydro > limit), fail_land = sum(z$terrestrial > limit),
                   fail_water = sum(z$aquatic > limit),
                   water_only = sum(z$aquatic > limit & z$terrestrial <= limit & z$hydro <= limit))
  primary <- fit_curve(a$valid_land, a$flux)
  full <- fit_curve(a$uparea, a$flux) |> rename_with(~paste0("full_", .x))
  by_group <- function(group) {
    z |> group_by(group = .data[[group]]) |>
      summarise(n = n(), retained = sum(keep), pct = 100*mean(keep), .groups = "drop")
  }
  list(summary = bind_cols(counts, primary, full), huc = huc,
       size = by_group("decade"), region = by_group("huc2")) |>
    map(~mutate(.x, process = process_id, threshold = limit, .before = 1))
}
res <- expand_grid(process_id = c("GPP", "ER"), limit = limits) |>
  pmap(analyze) |> list_transpose() |> map(bind_rows)
stopifnot(all(res$huc |> group_by(process, huc8) |>
                summarise(ok = all(diff(retained) >= 0), .groups = "drop") |> pull(ok)))
saveRDS(res, "data/processed/01al_gate8_sensitivity.rds")
res$summary |>
  select(process, threshold, reaches, retained_pct, huc8_any, huc8_eligible,
         median_km2, p95_km2, water_only, exponent, breakpoint_km2, below, above,
         full_exponent, full_breakpoint_km2, full_below, full_above) |>
  mutate(across(where(is.double), ~round(.x, 5))) |>
  write_csv("figures/B1_metabolism_prediction_and_validation/01al_gate8.csv")
# Inspect support gained at each relaxation, independent of fit outcomes.
print(d |> filter(worst <= 15) |>
        group_by(process, band = cut(worst, c(-1, limits))) |>
        summarise(n = n(), local_missing = sum(!local_valid),
                  across(c(hydro, terrestrial, aquatic), mean), .groups = "drop"))
print(res$region |> group_by(process, threshold) |> slice_min(pct, n = 2))
print(res$size |> select(-n) |> pivot_wider(names_from = threshold, values_from = c(retained,pct)))
