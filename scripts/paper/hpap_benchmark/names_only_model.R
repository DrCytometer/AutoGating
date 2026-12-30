# names_only_model.R
#
# The second AutoGating model: built from the marker names of the panel
# (build.gating.model()), without the FlowJo workspace, and trained on the same
# training samples as the converted model.  It labels the scoring cells that every
# other method was scored on (events/<sample>.rds), read by row from the FCS files.
#
# Writes hpap/hpap_names_only_trained.agmodel and
# <out.dir>/names_only/<sample>.rds (L1 and L2 labels, see
# names_only_levels.csv).  Samples already done are skipped; cfg$relabel.workers
# samples are done at the same time.
# The scores are made by donor_groups.R.

source( "gating_functions.R" )
library( AutoGating )
cfg <- benchmark.config()
dir <- file.path( cfg$out.dir, "names_only" )
dir.create( dir, showWarnings = FALSE )
levels <- utils::read.csv( "names_only_levels.csv", stringsAsFactors = FALSE )
model.file <- file.path( cfg$hpap.dir, "hpap_names_only_trained.agmodel" )
types <- unique( unlist( strsplit( levels$populations, ";", fixed = TRUE ) ) )

setup <- function( data.dir, experiment, events.per.sample ) {
    ap <- get.autogating.param(
        cytometer = "symphony", data.dir = data.dir, panel.filename = file.path( cfg$hpap.dir, "hpap_panel.csv" ),
        experiment.filename = experiment, events.per.sample = events.per.sample,
        figure.dir = file.path( cfg$out.dir, "names_only_figures" ), figure.training = events.per.sample > 1000L )
    setup.autogating( ap )
}

plan.file <- file.path( cfg$out.dir, "names_only_plan.rds" )
if ( !file.exists( plan.file ) || !file.exists( model.file ) ) {
    fs <- setup( file.path( cfg$hpap.dir, "_train_subsample" ), file.path( cfg$hpap.dir, "hpap_training_experiment.csv" ),
                 if ( exists( "names.only.events" ) ) names.only.events else 60000L )
    known <- gateable.populations( fs$fcs.marker, fs$fcs.panel )$cell_type
    plain <- gsub( "\u00ef", "i", enc2utf8( known ), fixed = TRUE )
    missing <- setdiff( types, plain )
    if ( length( missing ) ) stop( "Not gated from this panel: ", paste( missing, collapse = ", " ) )
    model <- build.gating.model( plan.populations( known[ match( types, plain ) ], fs$fcs.marker, fs$fcs.panel ), fs$fcs.marker, fs$fcs.panel )
    plan <- attr( model, "plan" )[ c( "cell_type", "gate" ) ]
    plan$cell_type <- gsub( "\u00ef", "i", enc2utf8( plan$cell_type ), fixed = TRUE )
    model <- define.gates( fs, fs$ap, model )
    write.agmodel( model, model.file, fs$fcs.panel )
    saveRDS( plan, plan.file )
}

plan <- readRDS( plan.file )
plan <- plan[ !is.na( plan$gate ) & !duplicated( plan$cell_type ), ]
map <- stats::setNames( plan$gate, plan$cell_type )
levels$flowjo <- levels$populations
if ( length( setdiff( types, names( map ) ) ) )
    message( "Not in the model: ", paste( setdiff( types, names( map ) ), collapse = ", " ) )

# ---- Labels of the scoring cells ------------------------------------------------

samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )
experiment <- file.path( cfg$out.dir, "names_only_experiment.csv" )
exp <- samples[ c( "filename", "sample" ) ]
exp$gate.calculation <- c( TRUE, rep( NA, nrow( exp ) - 1L ) )
utils::write.csv( exp, experiment, row.names = FALSE, na = "" )
fs <- setup( cfg$data.dir, experiment, 1000L )
transforms <- fs$ap$transform.params
transforms <- transforms[ lengths( transforms ) > 0L ]
model <- load.model( model.file, fs, transforms )

file.of <- function( s ) paste0( gsub( "[^A-Za-z0-9._+-]+", "_", s ), ".rds" )
label.sample <- function( s ) {
    if ( file.exists( file.path( dir, file.of( s ) ) ) ) return( invisible( NULL ) )
    e <- readRDS( file.path( cfg$out.dir, "events", file.of( s ) ) )
    rows <- e$rows[ e$score ]
    d <- read.sample.events( fs, s )
    if ( length( rows ) != sum( e$score ) || max( rows ) > nrow( d ) )
        stop( "The stored rows of ", s, " do not fit its FCS file." )
    # The stored expression shows that the rows are the cells that were clustered.
    shift <- max( abs( d[ rows, c( "CD3", "CD19" ) ] - e$expr[ e$score, c( "CD3", "CD19" ) ] ) )
    if ( shift > 0.02 ) stop( sprintf( "%s: stored and current values differ by %.3f.", s, shift ) )
    events <- apply.model( model, d, transforms )$events
    labels <- lapply( c( L1 = "L1", L2 = "L2" ), function( lv ) labels.at( events, map, levels, lv, nrow( d ) )[ rows ] )
    saveRDS( labels, file.path( dir, file.of( s ) ) )
    message( s )
    invisible( NULL )
}

workers <- min( if ( is.null( cfg$relabel.workers ) ) 1L else cfg$relabel.workers, nrow( samples ) )
if ( workers > 1L ) {
    cl <- parallel::makeCluster( workers, outfile = file.path( dir, "workers.log" ) )
    parallel::clusterExport( cl, c( "cfg", "dir", "fs", "model", "map", "levels", "transforms", "file.of" ) )
    parallel::clusterEvalQ( cl, { source( "gating_functions.R" ); library( AutoGating ) } )
    parallel::parLapplyLB( cl, samples$sample, label.sample, chunk.size = 1L )
    parallel::stopCluster( cl )
} else for ( s in samples$sample ) label.sample( s )
