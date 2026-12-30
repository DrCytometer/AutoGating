# events of every sample gated with the trained model: parents of interest, all stain channels
suppressMessages(pkgload::load_all(Sys.getenv( "AUTOGATING_DIR" ),quiet=TRUE)); a<-commandArgs(TRUE); n<-a[1]; S<-readRDS("out/setup.rds"); z<-readRDS(sprintf("out/model_%s.rds",n)); tf<-S$ap$transform.params
key<-setNames(z$plan$gate,z$plan$population); names(key)<-z$plan$population
want<-c("Cells","Single cells","Viable cells","Leukocyte","Non-T non-B","T cell","B cell","ab T cell","CD4","CD8","CD4 Treg","CD4 Tconv","CD4 Tconv EM","CD4 Tconv CM","CD8 Tconv EM","CD8 Tconv CM","CD8 Tconv TEMRA","CD14 Monocyte","NK","DC","cDC")
dir.create("out",showWarnings=FALSE); for(s in a[-1]){ x<-read.sample.events(S,s); r<-run.gating(z$m$gate.definitions,x,reference=z$res$boundaries,transforms=tf)
 ev<-lapply(setNames(nm=want),function(p){q<-parse.population.key(key[[p]],names(r$events)); r$events[[q[1]]][[q[2]]]})
 saveRDS(list(x=x,ev=ev),sprintf("out/pop_%s_%s.rds",n,s),compress=FALSE); cat(s,nrow(x),paste(names(ev),lengths(ev)),"\n") }
