# Run from the repository root. Render saved HUC8 fits only.
suppressPackageStartupMessages({
  library(data.table)
  library(sf)
  library(ggplot2)
  library(cowplot)
})
pdf(NULL) # Off-screen layout device for legend extraction.
out <- "figures/figure_3_huc8_maps_densities"
fits <- fread("figures/figure_3_no_uparea_huc8_breakpoint_fits.csv",
              colClasses = list(character = "huc8"))[status == "ok"]
cols <- c(ER = "#00699A", GPP = "#C34D14")
vars <- c("breakpoint_km2", "slope_below", "slope_above")
titles <- c("A   Breakpoint area (km²)", "B   Below-breakpoint slope", "C   Above-breakpoint slope")
b <- st_read("data/processed/04c_huc08_boundaries.gpkg", quiet = TRUE) |>
  st_transform(5070)
b$huc8 <- as.character(b$huc8)
stopifnot(!anyDuplicated(b$huc8), !anyDuplicated(fits[, .(huc8, metabolism)]),
          setequal(fits$metabolism, names(cols)), all(fits$breakpoint_km2 > 0),
          all(is.finite(as.matrix(fits[, ..vars]))))
us <- rnaturalearth::ne_states(country="United States of America", returnclass="sf")
us <- st_union(st_transform(us[!us$postal %in% c("AK","HI","PR"), ], 5070))
box <- st_bbox(us)
mapped <- do.call(rbind, lapply(names(cols), function(proc) {
  d <- fits[metabolism == proc]
  m <- b["huc8"]
  m$metabolism <- proc
  for (v in vars) {
    m[[v]] <- d[[v]][match(m$huc8, d$huc8)]
    ids <- m$huc8[is.finite(m[[v]]) & !st_is_empty(m)]
    stopifnot(identical(sort(ids), sort(d$huc8)))
  }
  message(proc, ": ", nrow(d), " identical HUC8s for maps and densities")
  m
}))
ink <- "#20323D"
fig <- ggdraw()
for (i in 1:3) {
  bp <- i == 1
  d <- fits[, .(metabolism, value = get(vars[i]))]
  lim <- if (bp) range(d$value) else quantile(d$value, c(.05,.95), names=FALSE)
  scale <- if (bp) scale_fill_viridis_c(option="C", direction=-1, trans="log10",
    limits=lim, breaks=c(30,100,1000,10000), labels=scales::comma, na.value="#D5D9D7") else
    scale_fill_viridis_c(option="D", limits=lim, oob=scales::squish, na.value="#D5D9D7")
  maps <- ggplot() +
    geom_sf(data=us, fill="#F0F2F1", colour=NA) +
    geom_sf(data=mapped, aes(fill=.data[[vars[i]]]), colour=NA) +
    geom_sf(data=us, fill=NA, colour="#5E6A70", linewidth=.22) +
    facet_wrap(~metabolism, nrow=1) + scale +
    coord_sf(xlim=box[c(1,3)], ylim=box[c(2,4)], expand=FALSE, datum=NA) +
    guides(fill=guide_colorbar(title=NULL, barwidth=grid::unit(58,"mm"),
                               barheight=grid::unit(2.5,"mm"))) +
    theme_void() + theme(strip.text=element_blank(), legend.position="bottom",
      legend.text=element_text(size=9), legend.margin=margin(), plot.margin=margin())
  med <- d[, .(value=median(value)), by=metabolism]
  # Zoom after density estimation so even the most extreme slopes contribute.
  ticks <- list(c(30,100,500,2000,10000), c(0,3,6,9,12,15), seq(.6,2,.2))[[i]]
  view <- list(c(15,40000), c(-.5,16), c(.55,2.05))[[i]]
  den <- ggplot(d, aes(value, colour=metabolism, fill=metabolism)) +
    (if (!bp) geom_vline(xintercept=1, linetype="dashed", colour=ink, linewidth=.42)) +
    (if (bp) expand_limits(x=15)) +
    geom_density(alpha=.19, linewidth=.65, adjust=1.05) +
    geom_vline(data=med, aes(xintercept=value, colour=metabolism), linewidth=.4, linetype="dotted") +
    scale_colour_manual(values=cols) + scale_fill_manual(values=cols) +
    scale_x_continuous(trans=if (bp) "log10" else "identity", breaks=ticks,
                       labels=if (bp) scales::comma else waiver()) +
    scale_y_continuous(n.breaks=4, expand=expansion(mult=c(0,.07))) +
    coord_cartesian(xlim=view, expand=FALSE) +
    theme_minimal(base_size=10) +
    theme(legend.position="none", axis.title=element_blank(), panel.grid.minor=element_blank(),
      panel.grid.major.x=element_blank(), panel.grid.major.y=element_line(colour="#E4E9EB",linewidth=.3),
      axis.line.x=element_line(colour=ink,linewidth=.3), axis.text=element_text(colour=ink,size=9),
      plot.margin=margin(4,7,1,2))
  y <- (3-i)*.32
  fig <- fig + draw_label(titles[i], .012,y+.294,hjust=0,size=12,fontface="bold",color=ink) +
    draw_grob(get_plot_component(maps, "guide-box-bottom"), .32,y+.261,.33,.06) +
    draw_plot(maps + theme(legend.position="none"), .008,y+.005,.65,.255) +
    draw_plot(den,.676,y+.005,.32,.255) +
    draw_label("Medians",.683,y+.294,hjust=0,size=10,color=ink)
  for (j in 1:2) {
    proc <- names(cols)[j]
    label <- sprintf(if (bp) "%s %.1f" else "%s %.2f",proc,med[metabolism==proc,value])
    fig <- fig + draw_label(label,.77+(j-1)*.109,y+.294,hjust=0,size=10,
                            fontface="bold",color=cols[j])
  }
}
for (j in 1:3) fig <- fig + draw_label(c("ER","GPP","Density")[j],
  c(.168,.498,.84)[j],.978,size=14,fontface="bold",color=ink)
ggsave(paste0(out,".png"),fig,width=10,height=8.2,dpi=450,bg="white",device=ragg::agg_png)
ggsave(paste0(out,".pdf"),fig,width=10,height=8.2,bg="white",device=cairo_pdf)
