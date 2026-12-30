suppressMessages(pkgload::load_all(Sys.getenv( "AUTOGATING_DIR" ),quiet=TRUE)); work<-"data"
don<-c("BP0823685","BP0323502","BP1022338"); mk<-sub("^fmo_(.*)[.]fcs$","\\1",list.files(work,"^fmo_"))
e<-file.path(work,"experiment.csv")
write.csv(data.frame(filename=c("omip102.fcs","omip102_BP0323502.fcs","omip102_BP1022338.fcs",sprintf("fmo_%s.fcs",mk)),sample=c(don,mk),gate.calculation=c(TRUE,TRUE,TRUE,rep(FALSE,length(mk)))),e,row.names=FALSE)
ap<-get.autogating.param("symphony",data.dir=work,transformation.filename=file.path(work,"omip_tf.csv"),experiment.filename=e,panel.filename=file.path(work,"omip_panel.csv"))
ap$transform.defaults<-list(fluorescence=list(id=1L,scale.t=1e6,logicle.w=1.25,logicle.m=5,logicle.a=0),scatter=list(id=0L,scale.t=2e7,linear.a=0))
ap$events.per.sample<-1e6L
S<-auto.transform(setup.autogating(ap)); S<-import.transform(S,read.display.scales(file.path(work,"omip102_BP0823685_gates.wsp")))
saveRDS(S,"out/setup.rds",compress=FALSE); print(dim(S$fcs.expr.data)); print(table(S$fcs.event.sample)); print(head(S$fcs.panel)); print(S$fcs.marker)
