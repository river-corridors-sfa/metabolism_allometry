# Historical monthly H2 reproduction only. Annual coverage requires a new denominator.
# Run at project root after 07. One pooled log-log regression per HUC/process.
library(data.table)
library(ggplot2)
library(patchwork)
set.seed(222)
read_step <- function(name) readRDS(file.path("data/processed",paste0(name,".rds")))
area <- function(k) {
  if(k==8) return(as.data.table(sf::st_drop_geometry(sf::st_read(
    "data/processed/04c_huc08_boundaries.gpkg",quiet=TRUE)))[,.(id=huc8,km2=wbd_area_km2)])
  file <- sprintf("data/cache/h2w%d.json",k)
  url <- sprintf(paste0("https://hydro.nationalmap.gov/arcgis/rest/services/wbd/MapServer/",
    "%d/query?where=1%%3D1&outFields=huc%d,areasqkm&returnGeometry=false&f=json"),k/2,k)
  if(!file.exists(file)) download.file(url,file,mode="wb")
  a <- jsonlite::fromJSON(file)$features$attributes
  data.table(id=a[[1]],km2=a$areasqkm)
}
# Weak components of retained MERIT routing. Never modify upstream sets.
g <- igraph::graph_from_data_frame(read_step("merit_data/05_edges_downstream"))
m <- igraph::components(g,mode="weak")$membership
key <- as.data.table(read_step("04c_no_uparea_comid_huc08_key"))
d <- as.data.table(read_step("07_no_uparea_huc08_allometry_input"))[
  ,.(huc,process=metabolism_metric,r=as.character(downstream_comid),
     x=log10(cumulative_area_km2),y=log10(cumulative_flux_g_o2_d),
     ac=100-pct_area_missing,mc=100-pct_metabolism_missing)]
stopifnot(all(d$ac>90 & d$mc>90),all(is.finite(d$x+d$y)))
d[,net:=unname(m[r])]
d[is.na(net),net:=-match(r,unique(r))]
center <- function(x) x-mean(x)
fit <- function(x,y,r,net,ac,mc) {
  span <- diff(range(x))
  if(uniqueN(x)<20 || span<1) return(NULL)
  X <- center(x)
  Y <- center(y)
  s <- sum(X^2)
  b <- sum(X*Y)/s
  # Cluster sandwich by focal reach for repeated months. Upstream overlap remains.
  u <- rowsum(cbind(score=X*(Y-b*X),x,y,n=1),r,reorder=FALSE)
  nr <- nrow(u)
  means <- u[,2:3]/u[,4]
  z <- rowsum(cbind(x,y,n=1),net,reorder=FALSE)
  within <- cbind(x,y)-(z[,1:2,drop=FALSE]/z[,3])[match(net,unique(net)),,drop=FALSE]
  list(n=length(x),reaches=nr,span=span,slope=b,r2=b*b*s/sum(Y^2),
       se=sqrt(sum(u[,1]^2)*nr/(nr-1))/s,
       area_pct=median(ac),flux_coverage_pct=median(mc),
       networks=nrow(z),largest_share=max(z[,3])/length(x),
       within_network=sum(within[,1]*within[,2])/sum(within[,1]^2),
       equal_reach=cov(means[,1],means[,2])/var(means[,1]))
}
f <- rbindlist(lapply(c(8,4,2),function(k){
  totals <- key[,.(available=.N,retained_km2=sum(unitarea_km2,na.rm=TRUE)),by=.(id=substr(huc8,1,k))]
  # Legacy 0415 has no current WBD parent area. Keep its children and region.
  input <- if(k==4) d[!startsWith(huc,"0415")] else d
  a <- input[,fit(x,y,r,net,ac,mc),by=.(id=substr(huc,1,k),process)]
  a <- merge(merge(a,totals,all.x=TRUE),area(k),all.x=TRUE)
  stopifnot(!anyNA(a$km2),!anyNA(a$available),!anyDuplicated(a[,.(id,process)]))
  a[,level:=paste0("HUC",k)][]
}))
f[,level:=factor(level,c("HUC8","HUC4","HUC2"))]
f[,region:=substr(id,1,2)]
f[,coverage:=n/(12*available)]
f[,footprint:=retained_km2/km2]
fwrite(f,"figures/h2_fits.csv")
print(f[,.(N=.N,iqr=IQR(slope),med_se=median(se),nr=median(as.numeric(reaches)),
  med_cov=median(coverage),land=median(footprint),nets=median(as.numeric(networks)),
  within=IQR(within_network,na.rm=TRUE),equal=IQR(equal_reach),
  high=IQR(slope[coverage>=.85 & footprint>=.75]),
  precise=IQR(slope[se<=.05]),large=IQR(slope[reaches>=100])),by=.(process,level)])
# Same regional draws for both processes and all nested units.
regions <- sort(unique(f$region))
draw <- replicate(2000,sample(regions,replace=TRUE))
b <- f[,{
  groups <- split(slope,region)
  stat <- function(ids) IQR(unlist(groups[ids],use.names=FALSE))
  boot <- apply(draw,2,stat)
  loo <- sapply(regions,function(i) stat(setdiff(regions,i)))
  list(N=.N,iqr=IQR(slope),lo=quantile(boot,.025),hi=quantile(boot,.975),
       boot=list(boot),loo=list(loo))
},by=.(process,level)]
setorder(b,process,level)
print(b[,1:6])
print(b[,{
  diff_range <- function(z) range(z[[1]]-z[[3]])
  list(low=quantile(boot[[1]]-boot[[3]],.025),high=quantile(boot[[1]]-boot[[3]],.975),
       omit_min=diff_range(loo)[1],omit_max=diff_range(loo)[2])
},by=process])
cols <- c(GPP="#C34D14",ER="#00699A")
base <- ggplot(f,aes(level,slope,colour=process))+
  facet_wrap(~process)+geom_hline(yintercept=1,linetype=2,colour="grey35")+
  scale_colour_manual(values=cols,guide="none")+labs(x=NULL,y="Scaling exponent")
A <- base+geom_jitter(width=.22,height=0,size=.8,alpha=.27)+
  geom_boxplot(width=.45,outlier.shape=NA,fill="#FFFFFFBB")+
  geom_text(data=b,aes(y=Inf,label=paste0("n = ",N)),vjust=1.4,size=3.3)+
  scale_y_continuous(expand=expansion(mult=c(.05,.15)))+
  ggtitle("A    Watershed scaling exponents")

pos <- position_dodge(.15)
B <- ggplot(b,aes(level,iqr,colour=process,group=process))+
  geom_line(position=pos,linewidth=.8)+
  geom_errorbar(aes(ymin=lo,ymax=hi),position=pos,width=.1)+
  geom_point(position=pos,size=2.7)+scale_colour_manual(values=cols)+
  labs(title="B    Between-watershed variability",x=NULL,y="Exponent IQR",colour=NULL,
       subtitle="95% bootstrap intervals from resampling HUC2 regions")
C <- base+aes(x=km2)+geom_point(aes(shape=level,size=level),alpha=.32)+
  scale_size_manual(values=c(1,2,3),guide="none")+
  scale_shape_manual(values=c(16,17,15),name=NULL)+
  scale_x_log10(labels=scales::comma)+
  geom_quantile(quantiles=c(.25,.75),formula=y~x,linetype="dashed",linewidth=.8,colour="#202A31")+
  geom_quantile(quantiles=.5,formula=y~x,linewidth=.95,colour="#202A31")+
  labs(title="C    Scaling across watershed areas",x="HUC area (km², log scale)",
       subtitle="Solid lines show the median and dashed lines show the 25th and 75th percentiles")
style <-
  theme_bw(base_size=11) + theme(legend.position="bottom",panel.grid.minor=element_blank(),
  plot.title=element_text(face="bold"),strip.text=element_text(face="bold"))
p <- wrap_plots(A+style,B+style,C+style,ncol=1,heights=c(1,.72,1))
for(ext in c("png","pdf")) ggsave(paste0("figures/h2.",ext),p,width=9,height=12,dpi=320,
  device=if(ext=="pdf") grDevices::pdf else "png")
