# 05. Keep direct MERIT edges within the step 03 domain, regardless of HUC or rate.
library(dplyr)

merit <- "data/processed/merit_data"
layer <- "riv_pfaf_7_MERIT_Hydro_v07_Basins_v01"
raw <- foreign::read.dbf(file.path("data/raw/merit_data", paste0(layer, ".dbf")), as.is = TRUE)
retained <- foreign::read.dbf(file.path(merit, paste0("03_", layer, "_CONUS_filtered.dbf")), as.is = TRUE)
id <- as.character(retained$comid)
source_row <- match(id, raw$COMID)
down <- as.character(raw$NextDownID[source_row])
stopifnot(!anyDuplicated(raw$COMID), !anyDuplicated(id), !anyNA(source_row),
          !anyNA(down), all(down == retained$nxt_dw))

# Zero denotes a MERIT terminal. A nonzero destination outside the domain is a cut.
edges <- tibble(from_comid = id, to_comid = down) |>
  filter(to_comid != "0", to_comid %in% id)
graph <- igraph::graph_from_data_frame(edges, directed = TRUE, vertices = id)
stopifnot(igraph::is_simple(graph), igraph::is_dag(graph), !anyDuplicated(edges$from_comid),
          length(id) == 163956, nrow(edges) == 162677)
saveRDS(edges, file.path(merit, "05_edges_downstream.rds"))
message(nrow(edges), " links, ", sum(down == "0"), " terminals, ",
        sum(down != "0" & !down %in% id), " truncated exits.")

# Only historical analyses require the full pair table. Start with each focal
# reach once, then advance every source one edge downstream per iteration.
if ("--lookup" %in% commandArgs(TRUE)) {
  next_row <- match(down, id)
  origin <- current <- seq_along(id)
  layers <- list()
  while (length(current)) {
    layers[[length(layers) + 1]] <- tibble(downstream_comid = id[current], upstream_comid = id[origin])
    current <- next_row[current]
    origin <- origin[!is.na(current)]
    current <- current[!is.na(current)]
  }
  lookup <- bind_rows(layers)
  stopifnot(nrow(lookup) == 29292992)
  saveRDS(lookup, file.path(merit, "05_upstream_lookup.rds"))
}
