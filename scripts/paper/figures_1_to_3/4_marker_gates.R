suppressMessages(pkgload::load_all(Sys.getenv( "AUTOGATING_DIR" ),quiet=TRUE)); z<-readRDS("out/model_60000.rds"); S<-readRDS("out/setup.rds"); tf<-S$ap$transform.params
par<-list(CCR4=c("T cell","CD4","CD4 Treg","CD4 Tconv","CD8"),CXCR3=c("T cell","CD4","CD4 Treg","CD8"),ICOS=c("T cell","CD4","CD4 Treg","CD8"),PD1=c("T cell","CD4","CD8","CD4 Treg"),KLRG1=c("T cell","CD4","CD8","CD4 Treg","NK"),BTLA=c("T cell","CD4","CD8","B cell","CD4 Treg"),CD25=c("T cell","CD4","CD8","B cell"),CD38=c("T cell","CD4","B cell","CD8","CD14 Monocyte"),CD86=c("B cell","CD14 Monocyte","T cell","DC"),CD1c=c("B cell","DC","cDC"))
add<-do.call(rbind,lapply(names(par),function(m) data.frame(m=m,p=par[[m]]))); plan<-z$plan[c("path","population","gate_markers","cell_type","note")]
g<-build.gating.model(rbind(plan,data.frame(path=paste0(plan$path[match(add$p,plan$population)]," > ",add$m,"+ ",add$p),population=paste0(add$m,"+ ",add$p),gate_markers=paste0(add$m,"+"),cell_type=NA,note="")),S$fcs.marker,S$fcs.panel)
nm<-function(d) sapply(d,`[[`,"gate.name"); pl<-attr(g,"plan"); rs<-attr(g,"reason"); base<-z$m$gate.definitions; ex<-g$gate.definitions[!nm(g$gate.definitions)%in%nm(base)]
defs<-c(base,ex); X<-S$fcs.expr.data[z$i,]
r<-train.boundaries(defs,X,done=z$res$boundaries,transforms=tf,borrow.below=1000L); names(defs)<-nm(defs)
o<-do.call(rbind,lapply(seq_len(nrow(add)),function(k){ n<-parse.population.key(pl$gate[match(paste0(add$m[k],"+ ",add$p[k]),pl$population)],names(defs))[1]; d<-defs[[n]]; b<-r$boundaries[[n]][[1]]
 f1<-function(v) if(length(v)) paste(unlist(v),collapse=",") else ""
 data.frame(marker=add$m[k],parent=add$p[k],type=d$gate.type,alg=f1(d$algorithm),on=paste(f1(d$replicate.of),f1(d$gate.param$replicate.x)),t=as.numeric(c(b$threshold.x,NA)[1]),src=f1(r$status[[n]]$source),reason=paste(unlist(rs[[n]]),collapse="; ")) }))
print(o,right=FALSE); saveRDS(o,"out/act.rds")
cat("\n=== 2D gates of the model\n"); for(d in base){b<-z$res$boundaries[[d$gate.name]]; cat("\n##",d$gate.name,"|",d$gate.type,d$algorithm,"|",d$gate.marker.x,d$gate.marker.y%||%"","| parent",d$parent.gate,"/",d$parent.popul,"\n"); str(d$gate.param[!sapply(d$gate.param,is.matrix)],give.attr=FALSE,no.list=TRUE,comp.str=" "); cat(" b1:"); str(b[[1]],give.attr=FALSE,max.level=1,no.list=TRUE)}
