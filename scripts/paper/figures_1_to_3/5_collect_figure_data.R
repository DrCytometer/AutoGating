# Collects from the gated samples what the figures draw. Usage: Rscript export.R <package> <folder with model and gated samples> <out.rds>
a<-commandArgs(TRUE); suppressMessages(pkgload::load_all(a[1],quiet=TRUE)); w<-a[2]
z<-readRDS(file.path(w,"model_60000.rds")); S<-readRDS(file.path(w,"setup.rds")); act<-readRDS(file.path(w,"act.rds")); X<-S$fcs.expr.data[z$i,]; tf<-S$ap$transform.params
don<-c("BP0823685","BP0323502","BP1022338"); mk<-unique(act$marker)
key<-setNames(z$plan$gate,z$plan$population); pool<-function(p){q<-parse.population.key(key[[p]],names(z$res$events)); z$res$events[[q[1]]][[q[2]]]}
par<-unique(c(act$parent,"Leukocyte","ab T cell","Non-T non-B","CD4 Tconv")); names(par)<-par
gate<-function(p){n<-parse.population.key(key[[p]],names(z$res$boundaries))[1]; d<-Filter(function(g)g$gate.name==n,z$m$gate.definitions)[[1]]; list(def=d[c("gate.name","gate.type","algorithm","gate.marker.x","gate.marker.y","gate.param")],b=z$res$boundaries[[n]],events=z$res$events[[n]])}
gates<-lapply(c(tb="T cell",b="Naïve B cell",cd4="CD4",mono="CD14 Monocyte",mait="MAIT",treg="CD4 Treg",mem="CD4 Tconv CM",nk="CD56bright NK"),function(p) if(p%in%names(key)) gate(p) else gate(grep("ve B cell$",names(key),value=TRUE)[1]))
don.x<-lapply(setNames(don,don),function(d){q<-readRDS(sprintf("%s/pop_60000_%s.rds",w,d)); lapply(par,function(p) q$x[q$ev[[p]],unique(c("SSC (Violet)-A","CD3","CD8","CD127",mk))])})
fmo<-lapply(setNames(mk,mk),function(m){q<-readRDS(sprintf("%s/pop_60000_%s.rds",w,m)); lapply(par,function(p) q$x[q$ev[[p]],unique(c("SSC (Violet)-A","CD3","CD8","CD127",m))])})
pooled<-lapply(par,function(p) X[pool(p),])
raw<-c(-1e4,-1e3,0,1e3,1e4,1e5,1e6); mkk<-colnames(X); mkk<-mkk[lengths(tf[mkk])>0]
ticks<-lapply(setNames(mkk,mkk),function(m) tryCatch(as.numeric(make.transform(tf[[m]])$forward(raw)),error=function(e) conditionMessage(e)))
saveRDS(list(gates=gates,act=act,donors=don.x,fmo=fmo,pooled=pooled,ticks=ticks,raw=raw),a[3])
print(ticks[c("CD3","KLRG1","SSC (Violet)-A")]); print(sapply(pooled,nrow)); print(sapply(gates,function(g) g$def$gate.name))
