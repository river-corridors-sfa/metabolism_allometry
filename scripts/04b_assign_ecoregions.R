# 04b. Ecoregions describe the original domain and never screen reaches.
library(dplyr)
library(sf)
library(readr)

path <- "data/processed/04b_huc08_l1_ecoregion_lookup.csv"
cats <- "data/processed/merit_data/03_cat_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp"
ecoregion_l1_url <- paste0(
  "https://services7.arcgis.com/oF9CDB4lUYF7Um9q/arcgis/rest/services/",
  "NA_Terrestrial_Ecoregions_Level_1/FeatureServer/5/query?",
  "where=1%3D1",
  "&outFields=LEVEL1%2CNameL1_En",
  "&returnGeometry=true",
  "&outSR=4326",
  "&f=geojson"
)

# Reuse the approved lookup unless rebuilding from the external service.
if (!file.exists(path) || "--refresh" %in% commandArgs(TRUE)) {
  polygons <- read_sf(cats)
  xy <- st_coordinates(st_point_on_surface(st_geometry(polygons)))
  points <- tibble(huc = polygons$huc, x = xy[, 1], y = xy[, 2]) |>
    summarise(x = mean(x), y = mean(y), .by = huc) |>
    st_as_sf(coords = c("x", "y"), crs = st_crs(polygons))
  regions <- read_sf(ecoregion_l1_url) |> janitor::clean_names() |>
    transmute(l1_code = level1, l1_ecoregion = name_l1_en) |> st_transform(st_crs(points))
  lookup <- st_join(points, regions, join = st_within) |>
    st_drop_geometry() |> distinct() |> arrange(huc)
  stopifnot(!anyDuplicated(lookup$huc), setequal(lookup$huc, polygons$huc))
  write_csv(lookup, path)
}
lookup <- read_csv(path, col_types = "cdc")
domain <- foreign::read.dbf(sub("shp$", "dbf", cats), as.is = TRUE)
stopifnot(!anyDuplicated(lookup$huc), setequal(lookup$huc, domain$huc))
