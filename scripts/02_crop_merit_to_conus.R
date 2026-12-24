# 02. Select whole MERIT geometries. Run all spatial scripts from the repository root.
library(dplyr)
library(sf)

states <- rnaturalearth::ne_states(country = "United States of America", returnclass = "sf")
conus <- states |> filter(!postal %in% c("AK", "HI", "PR")) |> st_union() |> st_transform(4326)
out <- "data/processed/merit_data"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

crop_merit <- function(type) {
  stem <- paste0(type, "_pfaf_7_MERIT_Hydro_v07_Basins_v01")
  features <- read_sf(file.path("data/raw/merit_data", paste0(stem, ".shp"))) |>
    janitor::clean_names() |> st_transform(4326)
  stopifnot(!anyNA(features$comid), !anyDuplicated(features$comid))

  # Test a catchment interior point or any intersection along a flowline.
  test <- st_geometry(features)
  if (type == "cat") test <- st_point_on_surface(test)
  features$in_conus <- lengths(st_intersects(test, conus)) > 0
  kept <- filter(features, in_conus)
  message(type, ": ", nrow(kept), " of ", nrow(features))
  write_sf(kept, file.path(out, paste0(stem, "_CONUS.shp")))
}

crop_merit("cat")
crop_merit("riv")
