# Run from the project root after 09. Only omitted features need a spatial replay.
library(dplyr)
library(sf)
source("scripts/B1_metabolism_prediction_and_validation/read_b1_metabolism.R")
root <- "data/processed"
saved <- function(file) readRDS(file.path(root, paste0(file, ".rds")))
annual <- saved("01ah_annual_final")
nodes <- read_b1_metabolism(all_nodes = TRUE)
analysis <- saved("07_annual_allometry_input")
fits <- saved("09_huc8_breakpoint_sensitivity")
processes <- c("GPP", "ER")
ids <- unique(annual$COMID)
retained <- unique(nodes$COMID)
stopifnot(!anyDuplicated(annual[c("COMID","process")]), all(annual$missing_months == 0),
          !anyNA(ids), all(retained %in% ids))
for (p in processes) {
  stopifnot(setequal(ids, annual$COMID[annual$process == p]))
  # Check all 24 published monthly files, as in 01af.
  prefix <- paste0("scaling_", p, "_pred")
  for (month in month.abb) {
    file <- file.path("data/raw/dryad_data", prefix, paste0(prefix, "_", month, ".csv"))
    og <- data.table::fread(file)
    stopifnot(nrow(og) == length(ids), setequal(og$COMID, ids), all(is.finite(og[[2]])))
  }
}

# Step 02. Test the river mask first, then require a CONUS catchment.
layer <- function(type) file.path(root, "merit_data", paste0(type, "_pfaf_7_MERIT_Hydro_v07_Basins_v01_CONUS.shp"))
read_ids <- function(path) {
  db <- foreign::read.dbf(sub("shp$", "dbf", path), as.is = TRUE)
  x <- as.numeric(db[[which(tolower(names(db)) == "comid")]])
  stopifnot(all(abs(x-round(x)) < 1e-6), !anyDuplicated(round(x)))
  round(x)
}
riv <- read_ids(layer("riv"))
cat_ids <- read_ids(layer("cat"))
river_ids <- intersect(ids, riv)
paired <- intersect(riv, cat_ids)
stopifnot(all(retained %in% paired))
# Include non-candidate MERIT pairs when reconstructing HUC flowline counts.
omitted <- setdiff(paired, retained)
dryad <- "data/raw/dryad_data/MERIT_Hydro_CONUS_catchments/MERIT_Hydro_CONUS_catchments.shp"
read_subset <- function(path, wanted) {
  x <- read_sf(path) |> janitor::clean_names()
  stopifnot(all(wanted %in% x$comid), !anyDuplicated(x$comid))
  st_geometry(x)[match(wanted, x$comid)]
}
matched <- intersect(omitted, read_ids(dryad))
centres <- function(path) read_subset(path, matched) |> st_transform(5070) |> st_centroid()
gap <- as.numeric(st_distance(centres(layer("cat")), centres(dryad), by_element = TRUE))
passed <- setdiff(omitted, matched[gap > 1000])
wbd <- saved("03_wbd_huc8") |> st_make_valid()
hits <- st_within(st_point_on_surface(read_subset(layer("riv"), passed)), wbd)
stopifnot(all(lengths(hits) <= 1))
point <- wbd$huc8[vapply(hits, function(i) i[1], integer(1))]
coverage <- saved("03_no_uparea_huc_spatial_coverage")
ok <- coverage$huc[coverage$pct_huc_covered_by_catchments >= 75]
key <- saved("04c_no_uparea_comid_huc08_key")
all_huc <- c(key$point_huc8, point)
all_ids <- c(as.numeric(key$comid), passed)
freq <- table(all_huc)
domain <- all_huc %in% ok
kept <- domain & all_huc %in% names(freq)[freq >= 10]
stopifnot(setequal(all_ids[kept], retained), setequal(key$comid, as.character(retained)),
          all(na.omit(all_huc) %in% coverage$huc))
spatial <- c(length(ids), length(river_ids), sum(paired %in% ids), sum(all_ids %in% ids),
             sum(domain & all_ids %in% ids), length(retained))
stopifnot(!anyNA(point[passed %in% ids]))

# Simultaneous screens displayed in first-failure order. No extra rate screen.
check_path <- function(counts, losses, final) {
  stopifnot(all(counts >= 0), all(losses >= 0), all(final >= 0),
            length(losses) == length(counts)-1,
            all(head(counts,-1) == tail(counts,-1) + losses), tail(counts,1) == sum(final))
  print(list(counts = counts, losses = losses, final = final))
}
check_path(spatial, c(sum(!ids %in% riv), sum(!river_ids %in% cat_ids),
  sum(matched[gap > 1000] %in% ids), sum(!domain & all_ids %in% ids),
  sum(domain & !kept & all_ids %in% ids)), length(retained))
stopifnot(!anyDuplicated(analysis[c("COMID","process")]),
          !anyDuplicated(fits[c("huc8","process","min_span")]))
limit <- .10  # Pending B4.2b scenario. Use a saved rule from script 09.
audit <- function(p) {
  d <- filter(nodes, process == p)
  a <- filter(analysis, process == p)
  rates <- filter(annual, process == p)
  stopifnot(all(a$huc8 == d$huc8[match(a$COMID,d$COMID)]),
            identical(is.na(a$annual_rate_g_o2_m2_d), is.na(d$annual_rate_g_o2_m2_d[match(a$COMID,d$COMID)])),
            setequal(d$COMID, retained), setequal(d$COMID[d$eligible], a$COMID),
            all(is.na(rates$D_final) == (rates$zero_months == 12)),
            identical(d$annual_rate_g_o2_m2_d, rates$D_final[match(d$COMID, rates$COMID)]))
  h <- d$hydro_pct <= 10
  t <- d$terrestrial_pct <= 10
  w <- d$aquatic_pct <= 10
  stopifnot(all(d$eligible == (h & t & w)))
  reach <- c(nrow(d), sum(h), sum(h & t), nrow(a))
  available <- c(sum(!is.na(a$annual_rate_g_o2_m2_d)),sum(is.na(a$annual_rate_g_o2_m2_d)))
  check_path(reach, c(sum(!h),sum(h & !t),sum(h & t & !w)), available)

  # Restart with unique HUC8s. Compare saved fit IDs rather than subtracting totals.
  g <- a |> summarise(n = n_distinct(represented_area_km2),
                      span = diff(range(log10(represented_area_km2))), .by = huc8)
  ols <- g$huc8[g$n >= 20 & g$span >= 1]
  base <- filter(fits, process == p, min_span == 0)
  test <- filter(fits, process == p, min_span == limit)
  stopifnot(all(base$huc8 %in% ols), all(test$huc8 %in% base$huc8), nrow(test)>0,
            all(test$boundary == (test$position != "interior")))
  hucs <- c(nrow(g),sum(g$n >= 20),length(ols),nrow(base),nrow(test))
  status <- c(sum(!test$boundary),sum(test$boundary))
  check_path(hucs, c(sum(g$n < 20),sum(g$n >= 20 & g$span < 1),
                     sum(!ols %in% base$huc8),sum(!base$huc8 %in% test$huc8)),status)
  list(reach = reach, available = available, hucs = hucs, status = status,
       missing = sum(is.na(d$annual_rate_g_o2_m2_d)), all_zero = sum(is.na(rates$D_final)),
       baseline_flags = sum(base$boundary), network_hucs = n_distinct(d$huc8))
}
paths <- setNames(lapply(processes,audit),processes)
stopifnot(setequal(analysis$huc8[analysis$process=="GPP"], analysis$huc8[analysis$process=="ER"]),
          paths$GPP$all_zero == 0, paths$GPP$missing == 0)


# Draw proportional ribbons with base R so very small losses can have external labels.
ink <- "#132F42"
muted <- "#445E70"
red <- "#AE402B"
gold <- "#925605"
teal <- "#06695F"
blue <- "#245290"
fmt <- function(n) prettyNum(n, big.mark = ",", scientific = FALSE)
pct <- function(n, total) {
  p <- 100*n/total
  ifelse(p == 0, "0%", ifelse(p == 100, "100%", sprintf("%.2f%%",p)))
}
label <- function(n, total) paste(fmt(n), pct(n,total), sep = "  ·  ")
txt <- function(x,y,s,size=16,col=ink,bold=FALSE,align=0) {
  text(x,y,s,adj=c(align,.5),cex=size/16,col=col,font=if(bold) 2 else 1)
}
boxfill <- function(x,y,w,h,colour) rect(x,y,x+w,y+h,col=colour,border=NA)
ribbon <- function(x1,x2,y1,y2,width,colour) {
  if (width == 0) return()
  t <- seq(0,1,length.out=101)
  x <- x1 + (x2-x1)*t
  y <- y1 + (y2-y1)*t^2*(3-2*t)
  polygon(c(x,rev(x)),c(y,rev(y)+width),border=NA,col=colour)
}
section <- function(y,id,title,note) {
  boxfill(36,y-17,34,34,ink)
  txt(53,y,id,18,"white",TRUE,.5)
  txt(84,y,title,23,ink,TRUE)
  txt(37,y+39,note,16,muted)
}

# Every width and percentage uses the starting count of that row.
flow <- function(x,y,n,fill,colour,loss_labels=NULL,split=NULL,end_labels=NULL) {
  height <- 65*n/n[1]
  for(i in seq_len(length(n)-1)) {
    drop <- n[i] - n[i+1]
    end <- x[i]+.39*(x[i+1]-x[i])
    ribbon(x[i],x[i+1],y,y,height[i+1],fill)
    ribbon(x[i],end,y+height[i+1],y+100,height[i]-height[i+1],"#DA7155")
    # Thin leaders keep subpixel branches visible without changing the counts.
    if (drop > 0) {
      if (height[i]-height[i+1] < 1) {
        t <- seq(0,1,length.out=101)
        lines(x[i]+(end-x[i])*t,y+height[i]+(100-height[i])*t^2*(3-2*t),col="#D58570",lwd=.8)
      }
      boxfill(end-2,y+94,4,13,red)
    }
    txt(end+10,y+100,label(drop,n[1]),15,if(drop>0) red else muted,TRUE)
    if (!is.null(loss_labels)) txt(end+46,y+127,loss_labels[i],15,muted,FALSE,.5)
  }
  if (!is.null(split)) {
    x0 <- tail(x,1)
    widths <- 65*split/n[1]
    for (j in 1:2) {
      top <- y+c(0,widths[1])[j]
      dest <- y+c(0,80)[j]
      hue <- c(colour,gold)[j]
      ribbon(x0,1328,top,dest,widths[j],c(fill,"#E7AC4C")[j])
      if (widths[j]>0 && widths[j]<1) {
        t <- seq(0,1,length.out=101)
        lines(x0+(1328-x0)*t,top+(dest-top)*t^2*(3-2*t),col="#CA8D23",lwd=1)
      }
      boxfill(1325,dest,7,widths[j],hue)
      txt(1348,dest+8,end_labels[j],15,hue)
      txt(1348,dest+32,label(split[j],n[1]),17,hue,TRUE)
    }
  }
  for(i in seq_along(x)) {
    boxfill(x[i]-4,y,8,height[i],colour)
    tx <- if(i==length(x) && is.null(split)) x[i]-16 else x[i]+14
    align <- as.numeric(tx<x[i])
    txt(tx,y+20,fmt(n[i]),20,ink,TRUE,align)
    txt(tx,y+45,pct(n[i],n[1]),15,colour,TRUE,align)
  }
}
draw <- function() {
  par(mar=rep(0,4), family="sans", xaxs="i",yaxs="i")
  plot.new()
  plot.window(c(0,1600),c(1400,0))
  txt(36,40,"From continental predictions to watershed scaling",32,ink,TRUE)
  txt(37,83,"Read left to right. Percentages and ribbon widths use the first count in each row. Each panel resets its denominator.",16,muted)
  boxfill(1095,26,18,18,"#DA7155")
  txt(1123,35,"Excluded",16,red,TRUE)
  boxfill(1253,26,18,18,"#E7AC4C")
  txt(1281,35,"Retained with flag",16,gold,TRUE)
  boxfill(36,110,1528,2,"#BFCED5")

  section(149,"A","Study domain   /   unique COMIDs shared by GPP and ER",
          "Maavara and Model D cover the same 12 months. Six predictors, clipping at zero and day weighting preserve every COMID.")
  x <- seq(40,1550,length.out=6)
  txt(x+c(rep(12,4),-51,-147),234,c("Maavara predictions","CONUS flowlines","Paired catchments",
      "Centroids ≤1 km","≥75% HUC coverage","Retained network"),16,ink,TRUE)
  flow(x,254,spatial,"#D4E4ED","#365D77",
       c("Outside flowline mask","No CONUS catchment","Centroids >1 km","Coverage below 75%","<10 flowlines in HUC"))
  txt(37,421,sprintf("Kept in the network    •    %s length-based HUC changes    /    %s supplemented areas    /    %s disjoint geometries    /    cross-HUC routing preserved",
      fmt(sum(key$huc8_changed)),fmt(sum(is.na(key$unitarea_km2))),fmt(sum(key$disjoint))),16,muted)
  boxfill(36,449,1528,2,"#BFCED5")

  section(488,"B","Annual completeness   /   unique COMIDs within each process",
          "Allow ≤10% missing in each metric. Count overlapping failures once, from left to right. Missing local rates do not interrupt routing.")
  bx <- c(144,459,774,1089)
  txt(c(bx+12,1348),575,c("Network","Hydrography","Represented land","Stream surface","Eligible by local rate"),16,ink,TRUE)
  for (i in 1:2) {
    p <- processes[i]
    b <- paths[[p]]
    y <- c(595,749)[i]
    hue <- c(teal,blue)[i]
    fill <- c("#C3E9E2","#D3E3FA")[i]
    txt(37,y+30,p,22,hue,TRUE)
    flow(bx,y,b$reach,fill,hue,split=b$available,end_labels=c("Rate available","Upstream only"))
  }
  txt(37,898,sprintf("All-zero years → missing local rate    •    GPP %s    /    ER %s of predictions, including %s of network reaches. Seasonal zeros stay in the mean.",
      fmt(paths$GPP$all_zero),label(paths$ER$all_zero,length(ids)),label(paths$ER$missing,length(retained))),16,muted)
  boxfill(36,925,1528,2,"#BFCED5")

  section(963,"C","Watershed fits   /   unique HUC8s within each process",
          sprintf("Assigned HUC8s  %s    /    No eligible reaches in either process  %s. Fitting screens affect watershed summaries only. Routing is unchanged.",
                  fmt(paths$GPP$network_hucs),label(paths$GPP$network_hucs-paths$GPP$hucs[1],paths$GPP$network_hucs)))
  boxfill(825,1028,739,327,"#F7F4EC")
  txt(145,1045,"APPROVED   /   SINGLE SLOPE",14,muted,TRUE)
  txt(845,1045,"PENDING   /   TWO SEGMENTS WITH BOUNDARY FITS RETAINED",14,gold,TRUE)
  cx <- c(144,374,604,837,1089)
  txt(c(cx+12,1348),1080,c("HUC8s","≥20 distinct areas","≥1 decade overall","≥10 areas per side",
       sprintf("≥%.2f decades / side",limit),"Knot position"),16,ink,TRUE)
  for (i in 1:2) {
    p <- processes[i]
    b <- paths[[p]]
    y <- c(1100,1233)[i]
    hue <- c(teal,blue)[i]
    txt(37,y+30,p,22,hue,TRUE)
    flow(cx,y,b$hucs,c("#C3E9E2","#D3E3FA")[i],hue,split=b$status,end_labels=c("Interior","Boundary"))
  }
  txt(37,1380,sprintf("Search the central 80%% of log area. Without a span floor, boundary fits account for %s GPP and %s ER. Thin leaders mark very small branches.",
      label(paths$GPP$baseline_flags,paths$GPP$hucs[1]),label(paths$ER$baseline_flags,paths$ER$hucs[1])),15,muted)
}
ragg::agg_png(file.path("figures","workflow_sankey.png"),width=16,height=14,units="in",res=240,pointsize=11.52)
draw()
invisible(dev.off())
