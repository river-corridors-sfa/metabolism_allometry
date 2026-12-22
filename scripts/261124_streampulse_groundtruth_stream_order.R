# StreamPULSE daily model results at sites matched within 100 m of MERIT flowlines.
# Run from repository root: Rscript scripts/261124_streampulse_groundtruth_stream_order.R
library(data.table)
library(ggplot2)

sp_root <- "/Users/regi350/OneDrive - PNNL/Documents/GitHub/RC/rcsfa-ai4do"
match_file <- "reports/streampulse_link_audit/nearest_merit_reach.csv"
if (!file.exists(match_file)) stop("Run scripts/261124_streampulse_merit_link_audit.R first")
matches <- fread(match_file)[is.finite(distance_m) & distance_m <= 100 &
                               !is.na(merit_order),
                             .(sitecode, stream_order = merit_order, distance_m)]
stopifnot(!anyDuplicated(matches$sitecode))

daily <- fread(file.path(sp_root, "data/raw/streampulse/metabolism/daily_metabolism_conus.csv"),
               select = c("sitecode", "date", "GPP_daily_mean", "ER_daily_mean", "valid_day"))
daily <- merge(daily[valid_day == TRUE & is.finite(GPP_daily_mean) &
                       is.finite(ER_daily_mean)], matches, by = "sitecode")
daily[, `:=`(ER = -ER_daily_mean, GPP = GPP_daily_mean)]

# Equal weight for each site within its stream order.
sites <- daily[, .(n_days = .N, ER = median(ER), GPP = median(GPP)),
               by = .(sitecode, stream_order, distance_m)]
out <- "figures/streampulse_groundtruth_stream_order"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
fwrite(sites[order(stream_order, sitecode)], file.path(out, "site_medians.csv"))
long <- melt(sites, id.vars = c("sitecode", "stream_order", "distance_m", "n_days"),
             measure.vars = c("ER", "GPP"), variable.name = "process", value.name = "rate")
summary <- long[, .(n_sites = .N, n_days = sum(n_days), median_rate = median(rate),
                    q1_rate = as.numeric(quantile(rate, .25)),
                    q3_rate = as.numeric(quantile(rate, .75))),
                by = .(process, stream_order)][order(process, stream_order)]
fwrite(summary, file.path(out, "summary.csv"))

p <- ggplot(summary, aes(stream_order, median_rate)) +
  geom_ribbon(aes(ymin = q1_rate, ymax = q3_rate), fill = "#687789", alpha = .18) +
  geom_line(linewidth = 1.1, color = "#20252B") +
  geom_point(size = 2, color = "#20252B") +
  facet_wrap(~process, nrow = 1) +
  scale_x_continuous(breaks = sort(unique(summary$stream_order))) +
  labs(title = "StreamPULSE metabolism by stream order",
       subtitle = "Line: median of site medians · shading: interquartile range across sites",
       x = "MERIT Hydro Strahler stream order",
       y = expression(g~O[2]~m^{-2}~d^{-1}),
       caption = paste("Valid daily StreamPULSE model estimates; sites matched to the nearest MERIT flowline within 100 m.",
                       "ER sign reversed so positive values indicate respiration; negative estimates retained.",
                       "Sites contribute equally within each order.", sep = "\n")) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.text = element_text(face = "bold", size = 12),
        plot.title = element_text(face = "bold", size = 16),
        plot.subtitle = element_text(size = 10, color = "grey35"),
        plot.caption = element_text(size = 8.5, color = "grey35"))
ggsave(file.path(out, "measured_er_gpp_by_order.png"), p,
       width = 12, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(out, "measured_er_gpp_by_order.pdf"), p,
       width = 12, height = 5.5, bg = "white")
print(summary)
