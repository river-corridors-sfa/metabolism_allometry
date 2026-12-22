library(data.table)
library(ggplot2)
out="reports/breakpoint_predictors"
s=fread(file.path(out,"scores.csv"))[scope!="level"]
s[,label:=factor(predictor,levels=rev(c("temperature","discharge","canopy","land","radiation")),labels=rev(c("Water temperature","Discharge","Canopy cover","Upstream land cover","Shortwave radiation")))]
s[,comparison:=factor(scope,c("edge","all"),c("Direct crossings","Whole HUC8"))]
s[,metabolism:=factor(metabolism,c("GPP","ER"))]
p=ggplot(s,aes(solo,label,fill=comparison))+
 geom_col(width=.55)+geom_vline(xintercept=0,color="#43536B")+
 geom_text(aes(x=pmax(solo,0)+.12,label=sprintf("%.2f",solo)),hjust=0,size=3.8)+
 facet_grid(metabolism~comparison)+scale_fill_manual(values=c("#507393","#007C70"))+
 scale_x_continuous(limits=c(-.5,5.3),breaks=0:5)+
 labs(title="What predicts the change in scaling slope?",subtitle="Each bar shows how much one predictor reduces squared error in held-out regions.",
 x="Reduction in prediction error relative to the training mean (%)",y=NULL,
 caption="Negative values indicate worse predictions. Land cover is shrub fraction for GPP and wetland fraction for ER.\nDirect crossings include 1,865 GPP and 1,856 ER watersheds. Whole-HUC8 comparisons include one additional ER watershed.")+
 theme_minimal(base_size=13)+theme(legend.position="none",panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),strip.text=element_text(face="bold"),plot.title=element_text(face="bold"),plot.caption=element_text(hjust=0),plot.margin=margin(16,20,16,16))
ggsave(file.path(out,"slope_change.png"),p,width=11,height=6.3,dpi=180,bg="white")
