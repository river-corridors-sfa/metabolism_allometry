# Route once before screening. Gate 7 supplies the topology keys and local attributes.
library(tidyverse)
root <- "data/processed"
net <- readRDS(file.path(root, "01ah_network_coverage.rds"))
annual <- readRDS(file.path(root, "01ah_annual_final.rds"))
edges <- readRDS(file.path(root, "merit_data/05_edges_downstream.rds"))
from <- match(edges$from_comid, net$COMID)
to <- match(edges$to_comid, net$COMID)
stopifnot(!anyDuplicated(net$COMID), !anyDuplicated(from), !anyNA(from), !anyNA(to))
graph <- igraph::make_empty_graph(nrow(net), directed = TRUE) |>
  igraph::add_edges(as.vector(rbind(from, to)))
stopifnot(igraph::is_dag(graph))
down <- to[match(seq_len(nrow(net)), from)]
order_up <- as.integer(igraph::topo_sort(graph, mode = "out"))

# Local catchment area in km², wetted surface proxy in m², mean daily flux in g O2/d.
land <- net$unitarea
water <- net$lengthkm * 1000 * net$merit_width
stopifnot(all(is.finite(land) & land > 0), all(is.finite(water) & water > 0))
route <- function(p) {
  a <- filter(annual, process == p)
  stopifnot(!anyDuplicated(a$COMID), all(net$COMID %in% a$COMID))
  rate <- a$D_final[match(net$COMID, a$COMID)]
  stopifnot(identical(rate, net[[p]]))
  valid <- !is.na(rate)
  local <- cbind(land, water, valid_land = land * valid, valid_water = water * valid,
                 flux = water * coalesce(rate, 0))
  total <- local
  for (i in order_up) {
    j <- down[i]
    if (!is.na(j)) total[j, ] <- total[j, ] + total[i, ]
  }
  # Every local contribution must appear once among the retained network outlets.
  stopifnot(isTRUE(all.equal(colSums(total[is.na(down), ]), colSums(local))),
            isTRUE(all.equal(total[, "land"], net$represented)),
            all(total[, "valid_land"] <= total[, "land"]),
            all(total[, "valid_water"] <= total[, "water"]))
  d <- bind_cols(select(net, COMID, huc8, huc2, uparea, decade, no_polygon), as_tibble(total)) |>
    mutate(process = p, local_valid = valid,
           hydro = 100 * pmax(0, 1 - land / uparea),
           terrestrial = 100 * (1 - valid_land / land),
           aquatic = 100 * (1 - valid_water / water),
           worst = pmax(hydro, terrestrial, aquatic))
  stopifnot(max(abs(d$hydro - net$hydro)) < 1e-8,
            max(abs(d$terrestrial - net[[paste0(p, "_pct")]])) < 1e-8,
            all(is.finite(d$worst) & between(d$worst, 0, 100)),
            all((d$flux == 0) == (d$valid_water == 0)))
  d
}
routed <- map_dfr(c("GPP", "ER"), route)
stopifnot(identical(routed$water[routed$process == "GPP"], routed$water[routed$process == "ER"]))
saveRDS(routed, file.path(root, "01ak_gate8_routed.rds"))
