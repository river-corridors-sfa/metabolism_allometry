# Publish a single annual reach-process table after validating the saved B1 chain.
library(tidyverse)
source("scripts/B1_metabolism_prediction_and_validation/read_b1_metabolism.R")
root <- "data/processed"
inputs <- file.path(root, c("01ah_annual_final.rds", "01ah_network_coverage.rds",
                            "01ak_gate8_routed.rds", "merit_data/05_edges_downstream.rds"))
annual <- readRDS(inputs[1])
net <- readRDS(inputs[2])
routed <- readRDS(inputs[3])
edges <- readRDS(inputs[4])
from <- match(edges$from_comid, net$COMID)
to <- match(edges$to_comid, net$COMID)
stopifnot(nrow(net) == 163956, !anyDuplicated(net$COMID), !anyNA(net$COMID),
          all(grepl("^[0-9]{8}$", net$huc8)), !anyNA(net$huc8),
          length(from) == 162677, !anyDuplicated(from), !anyNA(from), !anyNA(to),
          sum(net$point_huc8[from] != net$point_huc8[to]) == 2737,
          nrow(routed) == 2*nrow(net), !anyDuplicated(routed[c("COMID","process")]),
          nrow(annual) == 350232, !anyDuplicated(annual[c("COMID","process")]))
days <- c(31,28,31,30,31,30,31,31,30,31,30,31)
monthly <- file.path(root, "01ad_gate5", c("GPP.csv", "ER.csv"))
# Verify local dimensions against the original scaling table and HUCs against 04c.
scaling <- "data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv"
key_path <- file.path(root, "04c_no_uparea_comid_huc08_key.rds")
sites <- read_csv(scaling, col_select = c(COMID, unitarea, lengthkm, merit_width, uparea),
                  show_col_types = FALSE)
key <- readRDS(key_path)
stopifnot(nrow(sites) == 175116, !anyDuplicated(sites$COMID), !anyNA(sites),
          !anyDuplicated(key$comid), setequal(key$comid, as.character(net$COMID)),
          all(net$huc8 == key$huc8[match(net$COMID, key$comid)]),
          all(net$huc2 == substr(net$huc8, 1, 2)), sum(is.na(net$legacy)) == 66)
key <- key[match(net$COMID, key$comid), ]
stopifnot(all(key$point_huc8 == net$point_huc8),
          all(key$outside_retained == !key$huc8 %in% key$point_huc8),
          all(key$huc8_changed == (key$point_huc8 != key$huc8)))
raw <- sites[match(net$COMID, sites$COMID), ]
stopifnot(max(abs(net$unitarea - raw$unitarea)) < 1e-7,
          max(abs(net$uparea - raw$uparea)) < 0.001,
          all(net$merit_width == raw$merit_width & net$lengthkm == raw$lengthkm))
same <- function(x, y) isTRUE(all.equal(x, y, tolerance = 1e-10, check.attributes = FALSE))

downstream <- net$COMID[to[match(seq_len(nrow(net)), from)]]
verify <- function(p, path) {
  a <- filter(annual, process == p)
  m <- read_csv(path, col_types = "ddldd")
  stopifnot(setequal(a$COMID, sites$COMID), nrow(a) == 175116, nrow(m) == 12*nrow(a), !nrow(problems(m)),
            !anyDuplicated(m[c("COMID","month")]), all(m$month %in% 1:12),
            all(m$COMID %in% a$COMID), identical(m$D, pmax(0, m$A)))
  # Independently check every annual value using calendar-ordered monthly columns.
  values <- matrix(m$D[order(m$COMID, m$month)], ncol = 12, byrow = TRUE)
  stopifnot(!is.unsorted(a$COMID), !anyNA(a$COMID))
  avg <- drop(values %*% days) / 365
  stopifnot(same(a$D, avg), all(rowSums(is.na(values)) == a$missing_months),
            all(rowSums(values == 0, na.rm = TRUE) == a$zero_months))
  avg[a$zero_months == 12] <- NA_real_
  stopifnot(same(a$D_final, avg))
  a <- a[match(net$COMID, a$COMID), ]
  d <- filter(routed, process == p)
  d <- d[match(net$COMID, d$COMID), ]
  stopifnot(all(a$COMID == net$COMID), all(d$COMID == net$COMID),
            all(d$huc8 == net$huc8), all(d$huc2 == net$huc2), all(d$uparea == net$uparea),
            identical(a$D_final, net[[p]]), identical(d$local_valid, !is.na(a$D_final)))

  # At every node, cumulative totals equal local values plus immediate parents.
  surface <- net$lengthkm * 1000 * net$merit_width
  local <- cbind(net$unitarea, surface, net$unitarea*d$local_valid,
                 surface*d$local_valid, surface*coalesce(a$D_final, 0))
  totals <- as.matrix(select(d, land, water, valid_land, valid_water, flux))
  parents <- rowsum(totals[from, ], to)
  i <- as.integer(rownames(parents))
  local[i, ] <- local[i, ] + parents
  stopifnot(all(is.finite(totals)), all(abs(totals-local) <= 1e-10*pmax(1,abs(totals))),
            same(d$hydro, 100*pmax(0, 1-d$land/d$uparea)),
            same(d$terrestrial, 100*(1-d$valid_land/d$land)),
            same(d$aquatic, 100*(1-d$valid_water/d$water)))
  d |> transmute(COMID, process, huc8, huc2, downstream_COMID = downstream,
                 point_huc8 = key$point_huc8, huc8_changed = key$huc8_changed,
                 length_share = key$length_share, length_tie = key$length_tie,
                 ambiguous = key$ambiguous, outside_retained = key$outside_retained,
                 disjoint = key$disjoint, catchment_gap_m = key$catchment_gap_m,
                 annual_rate_g_o2_m2_d = a$D_final, zero_months = a$zero_months,
                 missing_months = a$missing_months, local_area_km2 = net$unitarea,
                 local_surface_m2 = surface, supplemented = is.na(net$legacy),
                 merit_uparea_km2 = uparea, routed_area_km2 = land, routed_surface_m2 = water,
                 represented_area_km2 = valid_land, represented_surface_m2 = valid_water,
                 cumulative_flux_g_o2_d = flux, hydro_pct = hydro,
                 terrestrial_pct = terrestrial, aquatic_pct = aquatic,
                 eligible = hydro <= 10 & terrestrial <= 10 & aquatic <= 10)
}
b1 <- map2_dfr(c("GPP","ER"), monthly, verify)
check <- b1 |> filter(eligible) |> group_by(process) |>
  summarise(reaches = n(), huc8_any = n_distinct(huc8),
            original_hucs = n_distinct(point_huc8), changed = sum(huc8_changed))
gate8 <- read_csv("figures/B1_metabolism_prediction_and_validation/01al_gate8.csv", show_col_types = FALSE) |>
  filter(threshold == 10) |> arrange(process)
stopifnot(identical(check$process, gate8$process), all(check$reaches == gate8$reaches),
          # The Gate 8 report may predate length assignment. Reach eligibility is invariant.
          all(check$original_hucs == 1894), all(check$reaches == c(156649,163131)),
          all(b1$represented_area_km2[b1$eligible] > 0),
          all(b1$cumulative_flux_g_o2_d[b1$eligible] > 0))
attr(b1, "attribution") <- "Greatest WBD HUC8 length, EPSG:5070"
attr(b1, "method") <- "B1 annual D v1"
attr(b1, "source_md5") <- tools::md5sum(c(scaling, key_path, monthly, inputs, "figures/B1_metabolism_prediction_and_validation/01al_gate8.csv"))
out <- file.path(root, "01an_b1_metabolism.rds")
tmp <- tempfile(tmpdir = root)
saveRDS(b1, tmp)
stopifnot(identical(readRDS(tmp), b1), file.rename(tmp, out))
stopifnot(identical(read_b1_metabolism(TRUE), b1), nrow(read_b1_metabolism()) == sum(check$reaches))
print(check)
