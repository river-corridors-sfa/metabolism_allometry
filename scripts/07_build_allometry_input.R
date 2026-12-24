# 07. Verify the annual balances before selecting focal observations for B4.
library(dplyr)
source("scripts/B1_metabolism_prediction_and_validation/read_b1_metabolism.R")

nodes <- read_b1_metabolism(all_nodes = TRUE) |>
  mutate(local_flux_g_o2_d = annual_rate_g_o2_m2_d * local_surface_m2)

# Each saved total must equal the local contribution plus its immediate upstream
# totals. Missing local rates contribute zero support but remain NA in the output.
check_support <- function(x) {
  valid <- !is.na(x$annual_rate_g_o2_m2_d)
  expected <- cbind(x$local_area_km2 * valid, x$local_surface_m2 * valid,
                    coalesce(x$local_flux_g_o2_d, 0))
  totals <- cbind(x$represented_area_km2, x$represented_surface_m2, x$cumulative_flux_g_o2_d)
  linked <- !is.na(x$downstream_COMID)
  incoming <- rowsum(totals[linked, ], x$downstream_COMID[linked])
  i <- match(rownames(incoming), x$COMID)
  stopifnot(!anyNA(i))
  expected[i, ] <- expected[i, ] + incoming
  stopifnot(all(abs(totals - expected) <= 1e-10 * pmax(1, abs(totals))))
}
for (x in split(nodes, nodes$process)) check_support(x)

# Check each percentage against its own denominator. Use the approved eligibility flag.
hydro <- 100 * pmax(0, 1 - nodes$routed_area_km2 / nodes$merit_uparea_km2)
land <- 100 * (1 - nodes$represented_area_km2 / nodes$routed_area_km2)
water <- 100 * (1 - nodes$represented_surface_m2 / nodes$routed_surface_m2)
stopifnot(all(abs(hydro - nodes$hydro_pct) < 1e-8),
          all(abs(land - nodes$terrestrial_pct) < 1e-8),
          all(abs(water - nodes$aquatic_pct) < 1e-8),
          all(nodes$eligible == (hydro <= 10 & land <= 10 & water <= 10)))

# Add stream order from the same spatial key used in step 06. Keep HUC codes as text.
key_path <- "data/processed/04c_no_uparea_comid_huc08_key.rds"
stopifnot(attr(nodes, "source_md5")[key_path] == tools::md5sum(key_path))
key <- readRDS(key_path) |> transmute(COMID = as.numeric(comid), huc8, stream_order)
allometry <- nodes |>
  filter(eligible) |>
  left_join(key, by = c("COMID", "huc8"), relationship = "many-to-one") |>
  mutate(huc4 = substr(huc8, 1, 4), huc6 = substr(huc8, 1, 6)) |>
  relocate(COMID, process, huc2, huc4, huc6, huc8, stream_order,
           represented_area_km2, cumulative_flux_g_o2_d, represented_surface_m2)

# Regression checks only. No watershed or local-rate filter.
counts <- allometry |>
  summarise(reaches = n(), hucs = n_distinct(huc8), .by = process) |>
  arrange(process)
stopifnot(identical(counts$process, c("ER", "GPP")), all(counts$reaches == c(156649, 163131)),
          all(counts$hucs == 1898), !anyNA(allometry$stream_order),
          !anyDuplicated(allometry[c("COMID", "process")]),
          all(allometry$represented_area_km2 > 0, allometry$represented_surface_m2 > 0,
              allometry$cumulative_flux_g_o2_d > 0))
saveRDS(allometry, "data/processed/07_annual_allometry_input.rds")
print(counts)
