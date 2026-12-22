# Gaussian HMMs for rolling allometry along increasing watershed area.
# Run from repository root: Rscript scripts/261211_hmm_rolling_huc8_allometry.R
suppressPackageStartupMessages({
  library(data.table)
  library(depmixS4)
  library(ggplot2)
  library(patchwork)
})

input <- "data/processed/07_no_uparea_huc08_allometry_input.rds"
output <- "figures/figure_3_rolling_huc8_hmm.png"
window_width <- 1; step_size <- 0.1; min_reaches <- 20L
min_area_span <- 0.5; min_months <- 6L
n_starts <- 3L; max_states <- 4L
set.seed(1211)

# Reproduce the screened rolling slopes of exploration #1.
x <- as.data.table(readRDS(input))[
  , .(huc8 = as.character(huc), month, metabolism = metabolism_metric,
      log_area = log10(cumulative_area_km2),
      log_flux = log10(cumulative_flux_g_o2_d))]
stopifnot(x[, all(is.finite(log_area) & is.finite(log_flux))])
rolling_fit <- function(d) {
  setorder(d, log_area)
  a <- d$log_area; y <- d$log_flux
  centers <- seq(ceiling((min(a) + window_width / 2) / step_size),
                 floor((max(a) - window_width / 2) / step_size)) * step_size
  if (!length(centers)) return(NULL)
  lo <- findInterval(centers - window_width / 2, a, left.open = TRUE)
  hi <- findInterval(centers + window_width / 2, a)
  n <- hi - lo
  ok <- n >= min_reaches
  ok[ok] <- a[hi[ok]] - a[lo[ok] + 1L] >= min_area_span
  if (!any(ok)) return(NULL)
  lo <- lo[ok]; hi <- hi[ok]; n <- n[ok]; centers <- centers[ok]
  sums <- function(z) { s <- c(0, cumsum(z)); s[hi + 1L] - s[lo + 1L] }
  sx <- sums(a); sy <- sums(y)
  xx <- sums(a * a) - sx^2 / n
  xy <- sums(a * y) - sx * sy / n
  data.table(grid = round(centers[xx > 0] / step_size),
             slope = xy[xx > 0] / xx[xx > 0])
}
monthly <- x[, rolling_fit(.SD), by = .(huc8, month, metabolism),
             .SDcols = c("log_area", "log_flux")]
huc <- monthly[, .(slope = median(slope), n_months = .N),
               by = .(huc8, metabolism, grid)][n_months >= min_months]
rm(x, monthly)

prepare_sequences <- function(d, stride = 1L) {
  d <- copy(d[grid %% stride == 0L])
  setorder(d, huc8, grid)
  d[, run := cumsum(c(TRUE, diff(grid) != stride)), by = huc8]
  d[, sequence := .GRP, by = .(huc8, run)]
  d <- d[d[, .N, by = sequence][N >= 2L], on = "sequence"]
  setorder(d, sequence, grid)
  d
}

fit_models <- function(d, stride) {
  d <- prepare_sequences(d, stride)
  lengths <- d[, .N, by = sequence]$N
  message("Fitting ", unique(d$metabolism), " stride ", stride,
          ": ", uniqueN(d$huc8), " HUC8s, ", length(lengths), " segments")
  fits <- vector("list", max_states)
  bic <- rep(Inf, max_states)
  for (k in seq_len(max_states)) {
    for (start in seq_len(n_starts)) {
      model <- depmix(slope ~ 1, data = as.data.frame(d), nstates = k,
                      family = gaussian(), ntimes = lengths)
      fit <- tryCatch(suppressWarnings(fit(model, verbose = FALSE,
                                          emcontrol = em.control(maxit = 150))),
                      error = function(e) NULL)
      if (!is.null(fit) && is.finite(BIC(fit)) && BIC(fit) < bic[k]) {
        fits[[k]] <- fit; bic[k] <- BIC(fit)
      }
    }
    message("  k=", k, " best BIC=", round(bic[k], 1))
  }
  stopifnot(all(is.finite(bic)))
  selected <- which.min(bic)
  list(data = d, model = fits[[selected]], k = selected, bic = bic,
       delta_bic = bic[1] - bic[selected])
}

# Main grid and a coarser 0.3-log10-unit grid to check overlap sensitivity.
processes <- c("ER", "GPP")
results <- lapply(processes, function(p) fit_models(huc[metabolism == p], 1L))
coarse <- lapply(processes, function(p) fit_models(huc[metabolism == p], 3L))

describe_fit <- function(result, process) {
  model <- result$model; d <- copy(result$data)
  pars <- getpars(model)
  means <- sapply(seq_len(result$k), function(s)
    as.numeric(getpars(model@response[[s]][[1]])[1]))
  variances <- sapply(seq_len(result$k), function(s)
    as.numeric(getpars(model@response[[s]][[1]])[2])^2)
  order_by_mean <- order(means)
  state_map <- match(seq_len(result$k), order_by_mean)
  decoded <- posterior(model, type = "viterbi")$state
  d[, state := factor(state_map[decoded], levels = seq_len(result$k))]
  d[, area_km2 := 10^(grid * step_size)]
  # Transition probabilities from the fitted model, reordered by state mean.
  transition <- matrix(1, result$k, result$k)
  if (result$k > 1L) {
    transition <- t(sapply(seq_len(result$k), function(s)
      as.numeric(predict(model@transition[[s]]))))
  }
  transition <- transition[order_by_mean, order_by_mean, drop = FALSE]
  message(process, " selected k=", result$k, ", BIC improvement=",
          round(result$delta_bic, 1), "; state means=",
          paste(round(means[order_by_mean], 2), collapse = ", "),
          "; variances=", paste(round(variances[order_by_mean], 3), collapse = ", "))
  list(data = d, transition = transition,
       states = data.table(state = seq_len(result$k),
                           mean = means[order_by_mean],
                           variance = variances[order_by_mean]))
}
described <- Map(describe_fit, results, processes)
all_states <- rbindlist(lapply(described, `[[`, "data"))
medians <- all_states[, .(median = median(slope)), by = .(metabolism, grid, area_km2)]
counts <- unique(all_states[, .(metabolism, huc8, grid, area_km2, state)])[
  , .N, by = .(metabolism, grid, area_km2, state)]
counts[, pct := 100 * N / sum(N), by = .(metabolism, grid)]
total <- counts[, .(n_huc8 = sum(N)), by = .(metabolism, grid, area_km2)]
count_labels <- total[grid %% 10L == 0L]
count_labels[, label := paste0("n=", n_huc8)]
transitions <- rbindlist(lapply(seq_along(described), function(i) {
  a <- described[[i]]$transition
  z <- CJ(from = seq_len(nrow(a)), to = seq_len(ncol(a)))
  z[, probability := a[cbind(from, to)]]
  z[, metabolism := processes[i]]
  z[, label := sprintf("%.0f%%", 100 * probability)]
  z
}))

colors <- c("#3A72A3", "#D69034", "#8A5AA8", "#3D9B72")
state_scale <- function() scale_color_manual(values = colors, drop = FALSE,
                                              name = "State (low → high mean)")
base_theme <- theme_classic(base_size = 11) +
  theme(strip.background = element_rect(fill = "#F1F3F3", color = NA),
        strip.text = element_text(face = "bold"),
        panel.grid.major.y = element_line(color = "#E7EAEB", linewidth = .3))

top <- ggplot(all_states, aes(area_km2, slope)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "#666666") +
  geom_line(aes(group = interaction(huc8, sequence), color = state),
            alpha = .15, linewidth = .35) +
  geom_line(data = medians, aes(area_km2, median), inherit.aes = FALSE,
            color = "#1F2529", linewidth = 1.25) +
  facet_wrap(~metabolism, nrow = 1) +
  scale_x_log10(labels = scales::label_number(big.mark = ",")) +
  state_scale() + labs(x = NULL, y = "Rolling slope") + base_theme

middle <- ggplot(counts, aes(area_km2, pct, fill = state)) +
  geom_area(position = "stack", alpha = .85) +
  geom_text(data = count_labels, aes(area_km2, 100, label = label),
            inherit.aes = FALSE, vjust = 1.3, size = 2.8) +
  facet_wrap(~metabolism, nrow = 1) +
  scale_x_log10(labels = scales::label_number(big.mark = ",")) +
  scale_fill_manual(values = colors, drop = FALSE, guide = "none") +
  labs(x = NULL, y = "HUC8s (%)") + base_theme

bottom <- ggplot(transitions, aes(from, to, fill = probability)) +
  geom_tile(color = "white", linewidth = .7) +
  geom_text(aes(label = label), size = 3.2) +
  facet_wrap(~metabolism, nrow = 1) +
  scale_x_continuous(breaks = seq_len(max_states)) +
  scale_y_continuous(breaks = seq_len(max_states)) +
  scale_fill_gradient(low = "#F1F4F6", high = "#4E7394", limits = c(0, 1),
                      guide = "none") +
  coord_fixed() + labs(x = "From state", y = "To state") + base_theme

caption <- paste(sprintf("%s: %d states, ΔBIC vs 1 state %.0f (0.3-step: %d states)",
                         processes, sapply(results, `[[`, "k"),
                         sapply(results, `[[`, "delta_bic"),
                         sapply(coarse, `[[`, "k")), collapse = "; ")
state_caption <- paste(vapply(seq_along(described), function(i) {
  z <- described[[i]]$states
  paste0(processes[i], " state mean (variance): ",
         paste(sprintf("%.2f (%.3f)", z$mean, z$variance), collapse = ", "))
}, character(1)), collapse = "; ")
figure <- (top / middle / bottom) +
  plot_layout(heights = c(2.3, 1.4, 1.5), guides = "collect") +
  plot_annotation(caption = paste(caption, state_caption,
    "Area is the sequence axis; HUC8 segments stop at missing windows. States describe modeled slopes, not ecological regimes or individual flow-path transitions.", sep = "\n"))
ggsave(output, figure, width = 12, height = 11, dpi = 350, bg = "white")
