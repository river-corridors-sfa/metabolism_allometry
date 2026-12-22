library(data.table)
out="reports/breakpoint_predictors"
d=fread(file.path(out,"watersheds.csv"),colClasses=c(huc8="character",region="character"))
vars=c("canopy","discharge","temperature","radiation","land")
evaluate=function(p,scope){
 t=d[metabolism==p]
 if(scope=="edge") t=t[!is.na(n_edges)]
 y=if(scope=="level") log10(t$breakpoint_km2) else t$change
 suffix=switch(scope,level="",edge="_edge",all="_all")
 X=as.data.frame(t[,paste0(vars,suffix),with=FALSE])
 names(X)=vars
 if(scope!="level") X$spacing=t[[paste0("area",suffix)]]
 groups=c(list(base=character(),full=vars),setNames(as.list(vars),vars),setNames(lapply(vars,function(v)setdiff(vars,v)),paste0("omit",vars)))
 if(scope!="level") groups=c(groups,list(spacing="spacing",adjusted=c(vars,"spacing")))
 errors=sapply(groups,function(g)numeric(length(y)))
 for(reg in unique(t$region)){
   test=t$region==reg
   # Training percentile, linear + quadratic to allow curved associations
   design=lapply(X,function(v){
     u=ecdf(v[!test])(v)
     cbind(u,u^2)
   })
   for(j in names(groups)){
     M=do.call(cbind,c(list(rep(1,length(y))),design[groups[[j]]]))
     fit=lm.fit(M[!test,,drop=FALSE],y[!test])
     errors[test,j]=(y[test]-M[test,,drop=FALSE]%*%fit$coefficients)^2
   }
 }
 stopifnot(all(is.finite(errors)))
 loss=colSums(errors)
 skill=100*(1-loss/loss["base"])
 data.table(metabolism=p,scope,predictor=vars,n=nrow(t),solo=skill[vars],unique_gain=skill["full"]-skill[paste0("omit",vars)],full=skill["full"],spacing=skill["spacing"],adjusted=skill["adjusted"],rho=sapply(X[vars],cor,y=y,method="spearman"),regions_improved=sapply(vars,function(v)sum(tapply(errors[,"base"]-errors[,v],t$region,sum)>0)))
}
res=rbindlist(lapply(c("GPP","ER"),function(p)rbindlist(lapply(c("edge","all","level"),function(s)evaluate(p,s)))))
fwrite(res,file.path(out,"scores.csv"))
print(res,digits=2)
# Nonlinear check including interactions
library(ranger)
rf=rbindlist(lapply(c("GPP","ER"),function(p)rbindlist(lapply(c("edge","all","level"),function(s){
 t=d[metabolism==p]
 if(s=="edge") t=t[!is.na(n_edges)]
 y=if(s=="level") log10(t$breakpoint_km2) else t$change
 x=as.data.frame(t[,paste0(vars,switch(s,level="",edge="_edge",all="_all")),with=FALSE])
 names(x)=vars
 losses=sapply(c("mean","full",vars),function(drop){
 sum(sapply(unique(t$region),function(reg){
 test=t$region==reg
 a=x[,setdiff(vars,drop),drop=FALSE]
 pred=if(drop=="mean") mean(y[!test]) else predict(ranger(x=a[!test,],y=y[!test],min.node.size=40,num.trees=150,num.threads=4,seed=42,mtry=3),a[test,],num.threads=4)$predictions
 sum((y[test]-pred)^2)
 }))
 })
 data.table(metabolism=p,scope=s,predictor=vars,full=100*(1-losses["full"]/losses["mean"]),gain=100*(losses[vars]-losses["full"])/losses["mean"])
}))))
fwrite(rf,file.path(out,"forest.csv"))
print(rf,digits=2)
