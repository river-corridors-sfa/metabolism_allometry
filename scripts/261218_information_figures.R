library(data.table)
library(ggplot2)
out="reports/breakpoint_information"
getdata=function(file){
 d=fread(file.path(out,paste0(file,".csv")))
 d[,metabolism:=factor(metabolism,c("GPP","ER"))]
 d[,term:=factor(predictor,rev(c("canopy","land","discharge","temperature","radiation","area_jump")),rev(c("Canopy cover","Upstream land cover","Discharge","Water temperature","Shortwave radiation","Drainage area (check)")))]
 d
}
theme_set(theme_minimal(base_size=14)+theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),strip.text=element_text(face="bold",colour="#223745"),plot.title=element_text(face="bold",size=19),plot.subtitle=element_text(size=12,margin=margin(b=14)),plot.caption=element_text(size=10,hjust=0,lineheight=1.25,margin=margin(t=12)),plot.margin=margin(20,25,18,20),axis.title.y=element_blank(),axis.text.y=element_text(colour="#213744"),legend.position="bottom"))
saveplot=function(p,n,h){
 ggsave(file.path(out,paste0(n,".png")),p,width=11,height=h,dpi=200,bg="white")
}
d=getdata("information")[target=="position"]
d[,b:=factor(bins,labels=c("3 bins","4 bins","5 bins"))]
p=ggplot(d,aes(b,term,fill=excess*1000))+
 geom_tile(colour="white",linewidth=1.3)+geom_text(aes(label=sprintf("%.1f%s",excess*1000,ifelse(bh<.05,"*","")),colour=excess>.013),size=4.6)+
 scale_colour_manual(values=c("#132F40","white"),guide="none")+
 scale_fill_gradient(low="#EBF4F4",high="#005860",name="Excess information (millibits)")+
 facet_grid(~metabolism)+scale_x_discrete(position="top",expand=c(0,0))+scale_y_discrete(expand=c(0,0))+
 labs(title="Which predictors share information with breakpoint position?",subtitle="Mutual information above a regional shuffle baseline. Darker cells indicate stronger associations.",x=NULL,
 caption="Position is the fraction of fitted reach-months at or below the breakpoint. Each predictor is the watershed median of reach means.\nColumns vary the number of quantile bins. * marks a false discovery rate below 5% within that bin count.\nLand cover is shrub fraction for GPP and wetland fraction for ER. One millibit is 0.001 bits. Negative values fall below the shuffle mean.")
saveplot(p,"01_information",6.3)
d=getdata("network")
p=ggplot(d,aes(observed*100,term))+
 geom_vline(xintercept=50,linetype=2,colour="#697885")+
 geom_segment(aes(x=lo*100,xend=hi*100,yend=term),linewidth=4,colour="#CDDBE3",lineend="round")+
 geom_point(aes(colour=metabolism),size=3.7)+geom_text(aes(x=52.15,label=sprintf("%.1f",100*observed)),size=4.1)+
 facet_grid(~metabolism)+scale_colour_manual(values=c("#00786C","#AC491E"),guide="none")+
 scale_x_continuous(limits=c(48.2,52.65),breaks=49:51)+
 labs(title="Do predictors change more sharply at the fitted breakpoint?",subtitle="Dots show the average percentile of the actual crossing. Shaded lines span 95% of regional permutations.",
 x="Mean percentile of the change across connected reaches",caption="50 indicates a typical split. Higher values mean larger absolute steps. Each watershed receives equal weight.\nAlternative splits use breakpoint positions from other watersheds and the watershed itself within each HUC2.\nLand cover is shrubs for GPP and wetlands for ER. Drainage area is a diagnostic. Discharge uses log(1 + Q).")
saveplot(p,"02_network",6.1)
d=getdata("information")[target=="breakpoint_km2"]
d[,b:=factor(bins,labels=c("3 bins","4 bins","5 bins"))]
p=ggplot(d,aes(b,term,fill=excess*1000))+
 geom_tile(colour="white",linewidth=1.3)+geom_text(aes(label=sprintf("%.1f%s",excess*1000,ifelse(bh<.05,"*","")),colour=excess>.013),size=4.6)+
 scale_colour_manual(values=c("#132F40","white"),guide="none")+
 scale_fill_gradient(low="#EBF4F4",high="#005860",name="Excess information (millibits)")+
 facet_grid(~metabolism)+scale_x_discrete(position="top",expand=c(0,0))+scale_y_discrete(expand=c(0,0))+
 labs(title="Which predictors share information with breakpoint area?",subtitle="Mutual information above a regional shuffle baseline. Darker cells indicate stronger associations.",x=NULL,
 caption="Area is the fitted drainage-area threshold in km². Each predictor is the watershed median of reach means.\nColumns vary the number of quantile bins. * marks a false discovery rate below 5% within that bin count.\nLand cover is shrub fraction for GPP and wetland fraction for ER. One millibit is 0.001 bits. Negative values fall below the shuffle mean.")
saveplot(p,"03_area",6.3)
