# Exploratory spatial linkage audit; does not assign final stream orders.
library(data.table)
library(sf)

sp_root <- "/Users/regi350/OneDrive - PNNL/Documents/GitHub/RC/rcsfa-ai4do"
meta <- fread(file.path(sp_root, "data/raw/streampulse/metadata/site_metadata_all.csv"))
daily <- fread(file.path(sp_root, "data/raw/streampulse/metabolism/daily_metabolism_conus.csv"),
               select = "sitecode")
sites <- meta[sitecode %in% unique(daily$sitecode) & is.finite(latitude) & is.finite(longitude)]
sites <- unique(sites, by = "sitecode")
pts <- st_as_sf(sites, coords = c("longitude", "latitude"), crs = 4326, remove = FALSE)
merit <- st_read("data/processed/merit_data/03_riv_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS_filtered.shp", quiet = TRUE)
pts <- st_transform(pts, st_crs(merit))
nearest <- st_nearest_feature(pts, merit)
distance_m <- as.numeric(st_distance(pts, merit[nearest, ], by_element = TRUE))
out <- data.table(sitecode = sites$sitecode, latitude = sites$latitude,
                  longitude = sites$longitude, merit_comid = as.character(merit$comid[nearest]),
                  merit_order = as.integer(merit$order[nearest]), distance_m = distance_m)
dir.create("reports/streampulse_link_audit", recursive = TRUE, showWarnings = FALSE)
fwrite(out, "reports/streampulse_link_audit/nearest_merit_reach.csv")
print(out[, .(sites = .N, within_100m = sum(distance_m <= 100),
              within_500m = sum(distance_m <= 500), within_1km = sum(distance_m <= 1000),
              median_distance_m = median(distance_m), p90_distance_m = quantile(distance_m, .9))])
