suppressMessages(pkgload::load_all(Sys.getenv( "AUTOGATING_DIR" ),quiet=TRUE)); n<-as.integer(commandArgs(TRUE)[1]); S<-readRDS("out/setup.rds"); X<-S$fcs.expr.data
smp<-S$fcs.event.sample; set.seed(1); i<-seq_len(nrow(X)); if(n>0) i<-sort(unlist(lapply(split(i,smp,drop=TRUE),sample,n))); X<-X[i,]; smp<-smp[i]
g<-gateable.populations(S$fcs.marker,S$fcs.panel)$cell_type; g<-g[!grepl("TRM|^Th[0-9]|^Tf|exhausted|CD8 Treg|Neither|without",g)]
p<-plan.populations(g,S$fcs.marker,S$fcs.panel); m<-build.gating.model(p,S$fcs.marker,S$fcs.panel); t0<-Sys.time()
b<-backgate(m,X,transforms=S$ap$transform.params,borrow.below=1000L); print(Sys.time()-t0); print(b$moves)
plan<-attr(m,"plan"); ev<-b$result$events
plan$n<-sapply(plan$gate,function(k){q<-parse.population.key(k,names(ev)); length(ev[[q[1]]][[q[2]]])}); print(plan[c("path","gate_markers","gate","n")],right=FALSE)
saveRDS(list(m=b$model,plan=plan,res=b$result,i=i,smp=smp,reason=attr(m,"reason")),sprintf("out/model_%d.rds",n),compress=FALSE)
