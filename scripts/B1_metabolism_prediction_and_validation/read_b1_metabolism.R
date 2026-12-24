# Default to approved annual observations. Keep every node for routing audits.
read_b1_metabolism <- function(all_nodes = FALSE) {
  x <- readRDS("data/processed/01an_b1_metabolism.rds")
  stopifnot(identical(attr(x, "method"), "B1 annual D v1"),
            !anyDuplicated(x[c("COMID", "process")]),
            identical(x$eligible, x$hydro_pct <= 10 & x$terrestrial_pct <= 10 &
                        x$aquatic_pct <= 10), !anyNA(x$eligible))
  if (all_nodes) x else x[x$eligible, ]
}
