# Run from repository root
library(data.table)
setDTthreads(4)
out="reports/breakpoint_information"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
savecsv=function(d,name) fwrite(d,file.path(out,paste0(name,".csv")))
f=fread("figures/figure_3_no_uparea_huc8_breakpoint_fits.csv",colClasses=c(huc8="character"))[status=="ok"]
x=as.data.table(readRDS("data/processed/07_no_uparea_huc08_allometry_input.rds"))[,.(huc8=as.character(huc),metabolism=metabolism_metric,id=as.character(downstream_comid),month,area=cumulative_area_km2)]
k=c("huc8","metabolism")
x=merge(x,f[,.(huc8,metabolism,breakpoint_km2)],by=k)
x[,above:=area>breakpoint_km2]
check=merge(f,x[,.(lo=sum(!above),hi=sum(above)),by=k],by=k)
print(check[lo!=n_below|hi!=n_above,.N])
stopifnot(nrow(check)==nrow(f),all(check$lo==check$n_below),all(check$hi==check$n_above),!anyDuplicated(x,by=c(k,"id","month")))
s=fread("data/raw/dryad_data/scaling_dataset_Qmonth_06082024.csv")
stopifnot(!anyDuplicated(s$COMID))
idx=match(x$id,as.character(s$COMID))
stopifnot(!anyNA(idx))
monthly=function(cols) as.matrix(s[,..cols])[cbind(idx,as.integer(x$month))]
x[, `:=`(canopy=s$TCC_mean[idx],land=ifelse(metabolism=="ER",s$up_wet[idx],s$up_shrubs[idx]),temperature=monthly(paste0("ML_river_temp_",1:12)),radiation=monthly(paste0("shortwave_",tolower(month.abb),"_mean")),discharge=monthly(paste0("Q_avg_",month.name)))]
print(x[,.(bad=uniqueN(id[canopy>100]),missing=sum(!complete.cases(.SD))),by=metabolism])
e=as.data.table(readRDS("data/processed/merit_data/05_edges_downstream.rds"))
print(head(e))
vars=c("canopy","discharge","temperature","radiation","land")
x[,ord:=s$order[idx]]
z=x[complete.cases(x)]
# Independent of threshold, summarize each reach once.
r=z[,lapply(.SD,mean),by=c(k,"id","area","ord"),.SDcols=vars]
w=r[,lapply(.SD,median),by=k,.SDcols=vars]
q=merge(w,f,by=k)
q[,region:=substr(huc8,1,2)]
q[,position:=n_below/n_reach_months]
savecsv(q,"levels")
# Connected links, first summarize absolute same-month steps
z[,to:=e$to_comid[match(id,e$from_comid)]]
stopifnot(!anyDuplicated(e$from_comid),!anyNA(z$ord))
a=merge(z,z[,c(k,"month","id","area","ord","above",vars),with=FALSE][,to:=id][,id:=NULL],by=c(k,"month","to"),suffixes=c("_u","_d"))
a=a[area_d>area_u]
for(v in vars){
 b=a[[paste0(v,"_u")]]
 h=a[[paste0(v,"_d")]]
 set(a,j=v,value=abs(if(v=="discharge")log1p(h)-log1p(b) else h-b))
}
links=a[,c(list(months=.N),lapply(.SD,mean)),by=c(k,"id","to","area_u","area_d","ord_u","ord_d","above_u","above_d"),.SDcols=vars]
links[,cross:=!above_u & above_d]
savecsv(links,"links")
