# 03. Reproduce the approved selection domain. Analysis HUCs are assigned in 04c.
library(dplyr)
library(sf)

root <- "data/processed"
merit <- file.path(root, "merit_data")
stem <- "_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS"
read_layer <- function(type) {
  read_sf(file.path(merit, paste0(type, stem, ".shp"))) |>
    janitor::clean_names() |> mutate(comid = as.character(comid))
}
cats <- read_layer("cat")
rivers <- read_layer("riv") |> mutate(nxt_dw = as.character(nxt_dw))
dryad <- read_sf("data/raw/dryad_data/MERIT_Hydro_CONUS_catchments/MERIT_Hydro_CONUS_catchments.shp")
stopifnot(!anyDuplicated(dryad$COMID), !anyDuplicated(cats$comid), !anyDuplicated(rivers$comid))

# Compare same-ID centroids in metres. Only matched pairs beyond 1 km are removed.
idx <- match(cats$comid, dryad$COMID)
paired <- which(!is.na(idx))
centroids <- function(x) st_geometry(x) |> st_transform(5070) |> st_centroid()
distance <- st_distance(centroids(cats[paired, ]), centroids(dryad[idx[paired], ]), by_element = TRUE)
drop_ids <- cats$comid[paired[as.numeric(distance) > 1000]]
cats <- filter(cats, !comid %in% drop_ids)
rivers <- filter(rivers, comid %in% cats$comid)
rm(dryad)

# Keep the full WBD snapshot for length attribution, including adjacent HUCs.
wbd_path <- file.path(root, "03_wbd_huc8.rds")
if (!file.exists(wbd_path)) {
  states <- rnaturalearth::ne_states(country = "United States of America", returnclass = "sf")
  conus <- states |> filter(!postal %in% c("AK", "HI", "PR")) |> summarise()
  wbd <- nhdplusTools::get_huc(AOI = conus, type = "huc08", t_srs = st_crs(conus)) |>
    janitor::clean_names() |> select(huc8, name, states, areasqkm)
  saveRDS(wbd, wbd_path, compress = FALSE)
}
hucs <- readRDS(wbd_path) |> transmute(huc = as.character(huc8)) |> st_make_valid()
point_huc <- function(features, boundaries) {
  hits <- st_within(st_point_on_surface(st_geometry(features)), boundaries)
  stopifnot(all(lengths(hits) <= 1))
  boundaries$huc[vapply(hits, function(i) i[1], integer(1))]
}
rivers$huc <- point_huc(rivers, hucs)
hucs <- filter(hucs, huc %in% rivers$huc)
cats$huc <- point_huc(cats, hucs)

# Coverage uses projected points and clipped polygon unions. Reuse the verified
# coverage table for this fixed domain. Rebuild it when the source layers change.
coverage_path <- file.path(root, "03_no_uparea_huc_spatial_coverage.rds")
if (!file.exists(coverage_path) || "--rebuild-coverage" %in% commandArgs(TRUE)) {
  boundaries <- st_transform(hucs, 5070)
  polygons <- st_transform(st_geometry(cats), 5070)
  groups <- split(seq_along(polygons), point_huc(polygons, boundaries))
  coverage <- purrr::map_dfr(seq_len(nrow(boundaries)), function(i) {
    code <- boundaries$huc[i]
    rows <- groups[[code]]
    boundary <- st_geometry(boundaries)[i]
    area <- as.numeric(st_area(boundary)) / 1e6
    covered <- 0
    if (length(rows)) {
      clipped <- st_intersection(polygons[rows], boundary)
      covered <- as.numeric(st_area(st_union(clipped))) / 1e6
    }
    tibble(huc = code, huc_area_km2 = area, catchment_area_km2 = covered,
           pct_huc_covered_by_catchments = 100 * covered / area, n_catchments = length(rows))
  })
  saveRDS(coverage, coverage_path)
}
coverage <- readRDS(coverage_path)
stopifnot(setequal(coverage$huc, hucs$huc), !anyDuplicated(coverage$huc))
keep <- coverage |> filter(pct_huc_covered_by_catchments >= 75) |> pull(huc)
counts <- rivers |> st_drop_geometry() |> count(huc)
keep <- intersect(keep, counts$huc[counts$n >= 10])
cats <- filter(cats, huc %in% keep)
rivers <- filter(rivers, huc %in% keep)
stopifnot(nrow(cats) == 164073, nrow(rivers) == 163956, length(keep) == 1894)

# Protect the reviewed domain and downstream pointers on repeat runs.
save_layer <- function(x, type) {
  path <- file.path(merit, paste0("03_", type, stem, "_filtered.shp"))
  if (file.exists(path)) {
    old <- foreign::read.dbf(sub("shp$", "dbf", path), as.is = TRUE)
    i <- match(x$comid, old$comid)
    stopifnot(nrow(x) == nrow(old), !anyNA(i), all(x$huc == old$huc[i]))
    if (type == "riv") stopifnot(all(x$nxt_dw == old$nxt_dw[i]))
  }
  write_sf(x, path)
}
save_layer(cats, "cat")
save_layer(rivers, "riv")
