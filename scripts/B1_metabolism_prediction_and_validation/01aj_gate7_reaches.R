library(tidyverse)
library(sf)
ids <- c("17020010", "11030015")
net <- readRDS("data/processed/01ah_network_coverage.rds") |> filter(huc8 %in% ids)
hucs <- read_sf("data/processed/04c_huc08_boundaries.gpkg") |>
  filter(huc8 %in% ids) |> st_transform(5070)
path <- Sys.glob("data/processed/merit_data/03_riv*shp")
sql <- sprintf("SELECT * FROM \"%s\" WHERE comid IN (%s)",
               tools::file_path_sans_ext(basename(path)), paste(sprintf("'%s'", net$COMID), collapse = ","))
lines <- read_sf(path, query = sql) |> st_transform(5070) |>
  mutate(COMID = as.numeric(comid)) |>
  inner_join(net, by = "COMID", relationship = "one-to-one")
stopifnot(nrow(lines) == nrow(net), all(lines$huc == lines$point_huc8), !anyNA(lines$GPP))
site <- st_as_sf(tibble(lon = -97.94961490372732, lat = 37.59531457733393),
                 coords = c("lon", "lat"), crs = 4326) |> st_transform(5070)
stopifnot(st_within(site, filter(hucs, huc8 == "11030015"), sparse = FALSE)[1,1])
xy <- st_coordinates(site)
draw_huc <- function(id) {
  outline <- filter(hucs, huc8 == id)
  rivers <- filter(lines, huc8 == id)
  missing <- filter(rivers, is.na(ER))
  ggplot() +
    geom_sf(data = outline, fill = "#f4f7f9", colour = "#788998", linewidth = .45) +
    geom_sf(data = rivers, colour = "#81c8f2", linewidth = 1, lineend = "round") +
    geom_sf(data = missing, colour = "white", linewidth = 3.3, lineend = "round") +
    geom_sf(data = missing, colour = "#fa1740", linewidth = 2.2, lineend = "round") +
    (if (id == "11030015") list(
      annotate("segment", x = xy[1,1], y = xy[1,2], xend = xy[1,1] - 4500,
               yend = 1605700, colour = "#17263c", linewidth = .5),
      geom_sf(data = site, shape = 21, fill = "#ffd43b", colour = "#17263c",
              size = 4.5, stroke = 1.2),
      annotate("text", x = xy[1,1] - 4500, y = 1603000, label = "37.595315° N, 97.949615° W",
               colour = "#17263c", size = 3.8, fontface = "bold")
    )) +
    labs(title = paste(outline$huc8_name, " · ", outline$states),
         subtitle = sprintf("HUC8 %s    |    %d of %d reaches missing annual ER",id,nrow(missing),nrow(rivers))) +
    theme_void(base_size = 13) +
    theme(plot.title = element_text(face="bold", size=17),plot.subtitle=element_text(margin=margin(5,0,12,0)),
          plot.margin = margin(15,16,12,16))
}
png("figures/B1_metabolism_prediction_and_validation/01aj_missing_reaches.png",width=2400,height=1550,res=180,bg="white")
grid::grid.newpage()
for(i in 1:2) print(draw_huc(ids[i]),vp=grid::viewport(x=(i-.5)/2,y=.54,width=.49,height=.91))
grid::grid.text("Missing annual ER",x=.39,y=.055,gp=grid::gpar(col="#fa1740",fontface=2,fontsize=14))
grid::grid.text("Annual ER available",x=.61,y=.055,gp=grid::gpar(col="#3385b5",fontface=2,fontsize=14))
dev.off()
