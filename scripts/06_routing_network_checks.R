# 06. Rebuild the annual input using the verified B1 calculations.
# Run each step separately so that failures stop publication and memory is released.
b1 <- "scripts/B1_metabolism_prediction_and_validation"
run <- function(script, args = character()) {
  status <- system2(file.path(R.home("bin"), "Rscript"), c(file.path(b1, script), args))
  if (status != 0) stop("Failed: ", script)
}

# Match physical attributes, supplement the 66 missing polygons and check upstream pointers.
run("01ah_gate7.R", "--data-only")
# Route all nodes before screening. Keep physical and represented areas separate.
run("01ak_gate8_route.R")
# Verify balances, dimensions and the three 10% screens, then publish the B3 input.
run("01an_finalize_b1.R")

source(file.path(b1, "read_b1_metabolism.R"))
nodes <- read_b1_metabolism(all_nodes = TRUE)
reaches <- subset(nodes, process == "GPP")
to <- match(reaches$downstream_COMID, reaches$COMID)
crossings <- sum(reaches$huc8 != reaches$huc8[to], na.rm = TRUE)
stopifnot(crossings == 2691, sum(reaches$supplemented) == 66,
          sum(reaches$disjoint) == 116, sum(reaches$huc8_changed) == 115,
          sum(reaches$ambiguous) == 9, sum(reaches$outside_retained) == 8,
          length(unique(reaches$huc8)) == 1900, sum(reaches$hydro_pct > 10) == 825)
print(with(nodes, table(process, eligible)))
