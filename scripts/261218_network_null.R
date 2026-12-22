library(data.table)
setDTthreads(4)
out="reports/breakpoint_information"
read=function(n) fread(file.path(out,paste0(n,".csv")),colClasses=c(huc8="character"))
q=read("levels")
l=read("links")
r=fread("reports/breakpoint_predictors/reach_assignment.csv",colClasses=c(huc8="character"))
k=c("metabolism","huc8")
vars=c("canopy","discharge","temperature","radiation","land","area_jump")
l[,area_jump:=log(area_d/area_u)]
r=merge(r,q[,.(metabolism,huc8,position,region)],by=k)
# Each distinct reach partition, including the exact observed partition
cuts=r[,.(n=sum(months),below=all(!above)),by=c(k,"region","position","area")]
setorder(cuts,metabolism,huc8,area)
cuts[, `:=`(fraction=cumsum(n)/sum(n),allowed=seq_len(.N)>=5 & seq_len(.N)<=.N-5 & cumsum(n)>=10 & sum(n)-cumsum(n)>=10),by=k]
# crossing sums via interval events
events=rbind(l[,c(list(area=area_u,count=1L),.SD),.SDcols=vars,by=k],
 l[,c(list(area=area_d,count=-1L),lapply(.SD,`-`)),.SDcols=vars,by=k])
# areas round-tripped in two CSVs
events=events[,lapply(.SD,sum),by=c(k,"area"),.SDcols=c("count",vars)]
cuts=merge(cuts,events,by=c(k,"area"),all.x=TRUE)
cols=c("count",vars)
setnafill(cuts,fill=0,cols=cols)
cuts[,(cols):=lapply(.SD,cumsum),by=k,.SDcols=cols]
cuts=cuts[allowed & count>0 & (between(fraction,.10,.90)|abs(fraction-position)<1e-10)]
cuts[,(vars):=lapply(.SD,function(x)x/count),.SDcols=vars]
cuts[,real:=abs(fraction-position)<1e-10]
cuts=cuts[,if(any(real)&.N>1).SD,by=k]
print(cuts[real==TRUE,.N,by=metabolism])
set.seed(261218)
score=function(D){
 ids=unique(D$huc8)
 n=length(ids)
 pos=D[real==TRUE,position]
 stopifnot(length(pos)==n)
 # Evaluate each watershed at every regional donor's observed percentile
 j=split(seq_len(nrow(D)),factor(D$huc8,levels=ids))
 pick=t(vapply(j,function(i)i[findInterval(pos,head(D$fraction[i],-1)/2+tail(D$fraction[i],-1)/2)+1L],integer(n)))
 stopifnot(all(D$real[diag(pick)]))
 perm=replicate(1999,sample.int(n))
 rbindlist(lapply(vars,function(v){
  m=matrix(D[[v]][pick],n,n)
  ranks=t(apply(signif(m,10),1,rank,ties.method="average"))
  a=(ranks-.5)/n
  null=colMeans(matrix(a[row(a)[,1]+(perm-1L)*n],n))
  data.table(predictor=v,n=n,obs=mean(diag(a)),same=mean(pick==diag(pick)),rep=0:1999,value=c(mean(diag(a)),null))
 }))
}
b=cuts[,score(.SD),by=.(metabolism,region)]
fwrite(b[rep==0],file.path(out,"regional_null.csv"))
u=b[,.(value=weighted.mean(value,n),same=weighted.mean(same,n),hucs=sum(n)),by=.(metabolism,predictor,rep)]
ans=u[,.(hucs=hucs[1],same=same[1],observed=value[1],lo=quantile(value[-1],.025),hi=quantile(value[-1],.975),p=(1+sum(abs(value[-1]-.5)>=abs(value[1]-.5)))/.N),by=.(metabolism,predictor)]
ans[,bh:=p.adjust(p,"BH")]
print(ans,digits=4)
fwrite(ans,file.path(out,"network.csv"))
