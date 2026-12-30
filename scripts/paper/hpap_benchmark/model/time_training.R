# time_training.R
#
# Compute time of building the AutoGating model, with the same settings and
# training events as convert_flowjo_model.R, without writing any model file:
#   setup        setup.autogating(): panel, transforms and the 24 training
#                subsamples (60,000 events each);
#   import       import.flowjo.workspace();
#   conversion   training.set() and convert.imported.gates();
#   review       review.flowjo.gates() (flowjo_review_edits.R);
#   training     define.gates() on the reviewed gates, without the training
#                figures (their drawing time is reported apart as "figures",
#                the same call with figures written to a temporary folder).
# Setup and training are what any user of AutoGating runs; import, conversion
# and review are the extra steps of starting from a FlowJo workspace.  Each
# step is run `repeats` times; the trained boundaries of every training run
# are checked against hpap_flowjo_trained.agmodel (both read back from file).
#
# Writes in this folder:
#   training_time.csv   step, repeat, seconds, and for training whether the
#                       boundaries equal those of the saved model.
#
# Run in a fresh R session from any folder:
#   source( "time_training.R" )

library( AutoGating )

hpap.dir  <- "path/to/hpap_data/hpap"
workspace <- file.path( dirname( hpap.dir ), "HPAP_lineage_hierarchy_edited_onscreen.wsp" )
repeats   <- 3L

params <- function( figures ) get.autogating.param(
    cytometer           = "symphony",
    data.dir            = file.path( hpap.dir, "_train_subsample" ),
    panel.filename      = file.path( hpap.dir, "hpap_panel.csv" ),
    experiment.filename = file.path( hpap.dir, "hpap_training_experiment.csv" ),
    events.per.sample   = 60000L,
    figure.dir          = file.path( tempdir(), "training_time_figures" ),
    figure.training     = figures
)
source( file.path( hpap.dir, "flowjo_review_edits.R" ) )

saved <- NULL
rows <- list()
timed <- function( step, r, expr, same = NA ) {
    t <- system.time( value <- force( expr ) )[[ "elapsed" ]]
    rows[[ length( rows ) + 1L ]] <<- data.frame( step = step, repeat.run = r, seconds = t, same.as.saved = same )
    message( sprintf( "%s, run %d: %.1f s", step, r, t ) )
    value
}

for ( r in seq_len( repeats ) ) {
    ap <- params( FALSE )
    fcs.setup <- timed( "setup", r, setup.autogating( ap ) )
    ap <- fcs.setup$ap
    if ( is.null( saved ) )
        saved <- read.agmodel( file.path( hpap.dir, "hpap_flowjo_trained.agmodel" ), fcs.setup$fcs.panel )
    imported <- timed( "import", r, import.flowjo.workspace( workspace, fcs.setup, ap, source = "All Samples" ) )
    converted <- timed( "conversion", r, {
        ts <- training.set( fcs.setup, ap )
        convert.imported.gates( imported$gate.definitions, ts$data, transforms = ap$transform.params,
                                panel = fcs.setup$fcs.panel )
    } )
    review <- timed( "review", r, review.flowjo.gates( converted$gate.definitions ) )
    model <- timed( "training", r, define.gates( fcs.setup, ap, model = new.agmodel( review$gate.definitions ) ) )
    tmp <- tempfile( fileext = ".agmodel" )
    write.agmodel( model, tmp, fcs.setup$fcs.panel )
    rows[[ length( rows ) ]]$same.as.saved <- isTRUE( all.equal( read.agmodel( tmp, fcs.setup$fcs.panel )$trained.boundaries,
                                                                 saved$trained.boundaries ) )
}

# Drawing the training figures, once.
ap <- params( TRUE )
fcs.setup <- setup.autogating( ap )
ap <- fcs.setup$ap
with.figures <- system.time( define.gates( fcs.setup, ap, model = new.agmodel( review$gate.definitions ) ) )[[ "elapsed" ]]
rows[[ length( rows ) + 1L ]] <- data.frame( step = "figures", repeat.run = 1L,
    seconds = with.figures - stats::median( vapply( rows, function( d ) if ( d$step == "training" ) d$seconds else NA_real_, 0 ), na.rm = TRUE ),
    same.as.saved = NA )

out <- do.call( rbind, rows )
utils::write.csv( out, file.path( hpap.dir, "training_time.csv" ), row.names = FALSE )
print( stats::aggregate( seconds ~ step, out, stats::median ) )
message( "Trained boundaries equal to the saved model in every run: ", all( out$same.as.saved[ out$step == "training" ] ) )
