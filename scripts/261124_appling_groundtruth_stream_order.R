# Measured Appling metabolism across MERIT Hydro Strahler orders.
# Run from repository root: Rscript scripts/261124_appling_groundtruth_stream_order.R
library(data.table)
library(ggplot2)

input <- "data/raw/dryad_data/appling_data_06202024.csv"
out <- "figures/appling_groundtruth_stream_order"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

daily <- fread(input, select = c("site_name", "date", "COMID", "order", "ER", "GPP"))
setnames(daily, "order", "stream_order")
daily[, `:=`(stream_order = as.integer(stream_order), ER = -ER)]
daily <- daily[!is.na(site_name) & !is.na(stream_order) & stream_order >= 1 &
                 is.finite(ER) & is.finite(GPP)]

# Give each monitoring site one vote within its order, irrespective of record length.
sites <- daily[, .(n_days = .N, ER = median(ER), GPP = median(GPP)),
               by = .(site_name, stream_order)]
fwrite(sites[order(stream_order, site_name)], file.path(out, "site_medians.csv"))
long <- melt(sites, id.vars = c("site_name", "stream_order", "n_days"),
             measure.vars = c("ER", "GPP"), variable.name = "process",
             value.name = "rate")
summary <- long[, .(n_sites = .N, n_days = sum(n_days),
                    median_rate = median(rate), q1_rate = as.numeric(quantile(rate, .25)),
                    q3_rate = as.numeric(quantile(rate, .75))),
                by = .(process, stream_order)][order(process, stream_order)]
fwrite(summary, file.path(out, "summary.csv"))

p <- ggplot(summary, aes(stream_order, median_rate)) +
  geom_ribbon(aes(ymin = q1_rate, ymax = q3_rate), fill = "#687789", alpha = .18) +
  geom_line(linewidth = 1.1, color = "#20252B") +
  geom_point(size = 2, color = "#20252B") +
  facet_wrap(~process, nrow = 1) +
  scale_x_continuous(breaks = sort(unique(summary$stream_order))) +
  labs(title = "Measured stream metabolism by stream order",
       subtitle = "Line: median of site medians · shading: interquartile range across sites",
       x = "MERIT Hydro Strahler stream order",
       y = expression(g~O[2]~m^{-2}~d^{-1}),
       caption = "Appling daily estimates in Maavara et al. training data. ER sign reversed so positive values indicate respiration; negative site medians are retained. Sites contribute equally within each order.") +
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
