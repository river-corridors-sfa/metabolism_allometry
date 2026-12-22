library(data.table)
setDTthreads(4)
out="reports/breakpoint_information"
read=function(n) fread(file.path(out,paste0(n,".csv")),colClasses=c(huc8="character"))
savecsv=function(d,name) fwrite(d,file.path(out,paste0(name,".csv")))
q=read("levels")
vars=c("canopy","discharge","temperature","radiation","land")
set.seed(1826)
# Permutations preserve region composition. Pooled MI, not conditional MI.
info=function(d,B=999){
 groups=split(seq_len(nrow(d)),d$region)
 perm=replicate(B,{
  index=seq_len(nrow(d))
  for(g in groups) index[g]=g[sample.int(length(g))]
  index
 })
 rbindlist(lapply(3:5,function(n){
 bin=function(x) as.integer(ceiling(n*(frank(x)-.5)/length(x)))
 entropy=function(i,m){p=tabulate(i,nbins=m)/length(i);-sum(p[p>0]*log2(p[p>0]))}
 rbindlist(lapply(c("position","breakpoint_km2"),function(target){
 y=bin(d[[target]])
 hy=entropy(y,n)
 rbindlist(lapply(vars,function(v){
 x=bin(d[[v]])
 const=entropy(x,n)+hy
 mi=function(y) const-entropy(x+n*(y-1L),n*n)
 observed=mi(y)
 null=vapply(seq_len(B),function(i)mi(y[perm[,i]]),numeric(1))
 data.table(target,predictor=v,bins=n,observed,expected=mean(null),excess=observed-mean(null),limit=quantile(null,.95),p=(1+sum(null>=observed-1e-12))/(B+1),entropy=hy)
 }))
 }))
 }))
}
res=q[,info(.SD),by=metabolism]
res[,bh:=p.adjust(p,"BH"),by=bins]
savecsv(res,"information")
print(res[bins==4,.(metabolism,target,predictor,observed,excess,p,bh)],digits=3)
