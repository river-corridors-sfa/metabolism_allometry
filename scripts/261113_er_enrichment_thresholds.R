# Run from repository root. Uses the exact Figure 2 companion population.
source("scripts/261113_er_ecoregion_area_100bins.R")
library(dplyr)

# Isotonic regression is the least-squares nondecreasing rate curve. Binning
# only compresses identical x coordinates; sums preserve surface-area weights.
cells <- dat |>
  group_by(l1_ecoregion, huc, bin) |>
  summarise(a = sum(stream_area_m2), m = sum(ER * stream_area_m2),
            n = n(), .groups = "drop")

threshold <- function(z) {
  b <- z |>
    group_by(bin) |>
    summarise(a = sum(a), m = sum(m), n = sum(n), .groups = "drop") |>
    arrange(bin)
  if (nrow(b) < 5 || sum(b$a) <= 0 || sum(b$m) <= 0) return(NA_real_)
  # Area weighted PAVA; each block is pooled until fitted rates increase.
  w <- b$a; y <- b$m / w
  starts <- ends <- numeric(0); sw <- sm <- numeric(0)
  for (i in seq_along(y)) {
    starts <- c(starts, i); ends <- c(ends, i)
    sw <- c(sw, w[i]); sm <- c(sm, b$m[i])
    while (length(sw) > 1 && sm[length(sw)-1]/sw[length(sw)-1] > sm[length(sw)]/sw[length(sw)]) {
      j <- length(sw)
      ends[j-1] <- ends[j]; sw[j-1] <- sw[j-1]+sw[j]
      sm[j-1] <- sm[j-1]+sm[j]
      starts <- starts[-j]; ends <- ends[-j]; sw <- sw[-j]; sm <- sm[-j]
    }
  }
  fit <- numeric(length(y))
  for (j in seq_along(sw)) fit[starts[j]:ends[j]] <- sm[j]/sw[j]
  target <- sum(b$m)/sum(b$a)
  below <- which(fit < target)
  above <- which(fit > target)
  if (!length(below) || !length(above)) return(NA_real_)
  lo <- max(below); hi <- min(above)
  # The midpoint between adjacent fitted plateaus is the boundary.
  10^mean(log10(c(edges[b$bin[lo]+1], edges[b$bin[hi]])))
}

regions <- sort(unique(cells$l1_ecoregion))
groups <- c("All ecoregions", regions)
set.seed(261113)
out <- lapply(groups, function(g) {
  z <- if (g == "All ecoregions") cells else cells[cells$l1_ecoregion == g, ]
  point <- threshold(z)
  ids <- unique(z$huc)
  reps <- replicate(200, {
    picked <- sample(ids, length(ids), replace = TRUE)
    mult <- table(picked)
    zz <- z[match(z$huc, names(mult), nomatch = 0) > 0, ]
    k <- as.numeric(mult[match(zz$huc, names(mult))])
    zz$a <- zz$a * k; zz$m <- zz$m * k
    threshold(zz)
  })
  data.frame(ecoregion = g, n_reaches = sum(z$n), n_huc8 = length(ids),
             threshold_km2 = point, ci_low = unname(quantile(reps, .025, na.rm = TRUE)),
             ci_high = unname(quantile(reps, .975, na.rm = TRUE)),
             bootstrap_valid = sum(is.finite(reps)))
}) |> bind_rows()
readr::write_csv(out, "figures/figure_2_er_enrichment_thresholds.csv")

reg_points <- out |> filter(ecoregion != "All ecoregions")
p2 <- p +
  geom_vline(xintercept = out$threshold_km2[1], linetype = "dashed", color = "black", linewidth = .7) +
  geom_point(data = reg_points, aes(x = threshold_km2, y = ecoregion),
             inherit.aes = FALSE, shape = 21, size = 3, stroke = .8,
             fill = "white", color = "black") +
  labs(subtitle = "White dots: ecoregion crossings; dashed line: pooled crossing (area-weighted isotonic fit)")
ggsave("figures/figure_2_er_ecoregion_area_thresholds.png", p2,
       width = 17, height = 6.5, dpi = 300, bg = "white")
print(out)
