library(tidyverse)
res <- readRDS("data/processed/01al_gate8_sensitivity.rds")
theme_set(theme_minimal(base_size = 12) +
            theme(panel.grid.minor = element_blank(), legend.position = "bottom",
                  strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold")))
save_plot <- function(p, name, w, h) {
  ggsave(paste0("figures/B1_metabolism_prediction_and_validation/01am_gate8_", name, ".png"), p, width = w, height = h,
         dpi = 190, bg = "white", device = ragg::agg_png)
}
label <- function(x) paste0(x, "%")
panels <- function(x) factor(x, c("GPP","ER"))
huc <- sf::read_sf("data/processed/04c_huc08_boundaries.gpkg") |>
  sf::st_transform(5070) |> inner_join(res$huc, by = "huc8", relationship = "one-to-many")
stopifnot(nrow(huc) == nrow(res$huc))
maps <- ggplot(huc) +
  geom_sf(aes(fill = 100-pct), colour = NA) +
  facet_grid(panels(process) ~ threshold, labeller = labeller(threshold = label)) +
  scale_fill_gradientn(colours = c("#e2e9ed","#fed795","#e16c36","#861631"),
                       values = scales::rescale(c(0,10,30,65)), limits = c(0,65),
                       breaks = c(0,10,20,30,40,50,60), labels = label,
                       name = "Reaches excluded", guide = guide_colourbar(barwidth = 18)) +
  labs(title = "Reach exclusions by HUC8 and maximum missingness",
       subtitle = "Each reach must meet the limit for hydrography, catchment coverage and stream surface coverage.",
       caption = "White areas fall outside the Gate 7 network. HUC8 assignment follows the focal flowline.") +
  theme(axis.text = element_blank(), axis.title = element_blank(), panel.grid = element_blank())
save_plot(maps, "huc8", 14, 7.5)

size <- ggplot(res$size, aes(group, pct, colour = factor(threshold))) +
  geom_line(linewidth = .9) + geom_point(size = 2.6) + facet_wrap(~panels(process)) +
  scale_colour_manual("Maximum missingness", values = c("#b04315","#165b88","#00846b"), labels = label) +
  scale_x_continuous(breaks = 1:6, labels = scales::label_math(10^.x)) +
  scale_y_continuous(labels = label, breaks = seq(60,100,10)) +
  labs(title = "Retention by upstream drainage area", y = "Reaches retained",
       x = "Lower bound of MERIT area band (km²)",
       caption = "Each band spans a factor of ten. All three screens retain all 295 reaches draining at least one million km².")
save_plot(size, "size", 10, 5)

fits <- res$summary |>
  select(process, threshold, exponent, below, above, breakpoint_km2, full_exponent,
         full_below, full_above, full_breakpoint_km2) |>
  pivot_longer(-c(process,threshold)) |>
  mutate(axis = if_else(startsWith(name,"full_"), "Full MERIT area", "Represented area"),
         metric = factor(str_remove(name,"^full_"), c("exponent","breakpoint_km2","below","above"),
                         c("Overall exponent","Breakpoint (km²)","Slope below break","Slope above break")))
slopes <- ggplot(fits, aes(threshold, value, colour = panels(process), linetype = axis, shape = axis)) +
  geom_line(linewidth = .9) + geom_point(size = 2.8) +
  facet_wrap(~metric, scales = "free_y") +
  scale_x_continuous(breaks = c(5,10,15), labels = label) +
  scale_colour_manual(NULL, values = c("#00786e","#8d408d")) +
  scale_linetype_manual(NULL, values = c("dashed","solid")) +
  scale_shape_manual(NULL, values = c(1,16)) +
  labs(title = "Continental fits across completeness screens", x = "Maximum missingness", y = NULL,
       subtitle = "Each pair uses the same retained reaches and cumulative daily flux. Vertical scales vary by panel.")
save_plot(slopes, "fits", 10, 6.5)
