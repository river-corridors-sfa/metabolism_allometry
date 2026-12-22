# Run from repository root
library(data.table)
setDTthreads(4)
out="reports/breakpoint_predictors"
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
r=x[,.(area=first(area),above=first(above),months=.N),by=c(k,"id")]
stopifnot(nrow(r)==uniqueN(x,by=c(k,"id","above","area")))
savecsv(merge(r,f[,.(huc8,metabolism,breakpoint_km2)],by=k),"reach_assignment")
z=x[complete.cases(x)]
# Direct routing links crossing each threshold, paired by calendar month
stopifnot(!anyDuplicated(e$from_comid))
z[,to:=e$to_comid[match(id,e$from_comid)]]
pairs=merge(z[above==FALSE],z[above==TRUE, c(k,"id","month","area",vars),with=FALSE][,to:=id][,id:=NULL],by=c(k,"to","month"),suffixes=c("_lo","_hi"))
delta=function(d){
 for(v in c(vars,"area")){
   a=d[[paste0(v,"_hi")]]
   b=d[[paste0(v,"_lo")]]
   set(d,j=v,value=if(v=="area") log10(a/b) else a-b)
 }
 d
}
edges=delta(pairs)[,c(list(months=.N),lapply(.SD,mean)),by=c(k,"id","to"),.SDcols=c(vars,"area")]
savecsv(edges,"crossings")
local=edges[,c(list(n_edges=.N),lapply(.SD,mean)),by=k,.SDcols=c(vars,"area")]
m=z[,lapply(.SD,mean),by=c(k,"above","month"),.SDcols=c(vars,"area")]
whole=delta(merge(m[above==FALSE],m[above==TRUE],by=c(k,"month"),suffixes=c("_lo","_hi")))[,lapply(.SD,mean),by=k,.SDcols=c(vars,"area")]
d=merge(merge(f,local,by=k,all.x=TRUE),whole,by=k,suffixes=c("_edge","_all"),all.x=TRUE)
d[, `:=`(change=slope_above-slope_below,region=substr(huc8,1,2),position=n_below/n_reach_months)]
savecsv(d,"watersheds")
print(d[,.(n=.N,paired=sum(!is.na(n_edges)),links=sum(n_edges,na.rm=T),regions=uniqueN(region),med=1.0*median(n_edges,na.rm=T)),by=metabolism])
print(summary(d$change))
# Predictor levels independent of breakpoint labels
lev=z[,lapply(.SD,mean),by=c(k,"id"),.SDcols=vars][,lapply(.SD,mean),by=k,.SDcols=vars]
d=merge(d,lev,by=k)
savecsv(d,"watersheds")
# Within-month pair concordance (Mann-Whitney AUC), ties half
auc=function(v,g){
 n=sum(g)
 (sum(frank(v,ties.method="average")[g])-n*(n+1)/2)/(n*sum(!g))
}
scores=rbindlist(lapply(vars,function(v){
 a=z[,.(value=auc(get(v),above)),by=c(k,"month")][is.finite(value),.(whole=mean(value)),by=k]
 b=pairs[,.(edge=mean((sign(get(paste0(v,"_hi"))-get(paste0(v,"_lo")))+1)/2)),by=c(k,"id","to")][,.(edge=mean(edge)),by=k]
 merge(a,b,by=k,all.x=TRUE)[,predictor:=v]
}))
savecsv(scores,"side_by_huc8")
side=scores[,.(edge=mean(edge,na.rm=T),whole=mean(whole)),by=.(metabolism,predictor)]
print(side)
savecsv(side,"side")
