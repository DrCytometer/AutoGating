# 3_autogating.R
#
# AutoGating from the marker names, once per run: the scales and every gate are
# calculated from the five samples of the run and applied to each of them.
#
# Writes <out.dir>/autogating/<run>.rds: per sample, the populations (columns) of every
# scored cell.  Runs already done are skipped.  Run names can be given, to divide the
# work over several R processes.
#
#   Rscript 3_autogating.R [run ...]

source( "settings.R" )
source( "gating_plan.R" )
suppressMessages( library( AutoGating ) )
package <- asNamespace( "AutoGating" )
runs <- utils::read.csv( out( "runs.csv" ), colClasses = "character" )
todo <- commandArgs( trailingOnly = TRUE )
if ( !length( todo ) ) todo <- runs$run

for ( run in todo[ !file.exists( out( "autogating", paste0( todo, ".rds" ) ) ) ] ) {
    r <- runs[ runs$run == run, ]
    mouse <- c( r$constant, strsplit( r$others, " " )[[ 1L ]] )
    samples <- paste0( "M", mouse )
    experiment <- out( "autogating", paste0( run, ".csv" ) )
    utils::write.csv( data.frame( filename = paste0( samples, ".fcs" ), sample = samples, gate.calculation = TRUE ), experiment, row.names = FALSE )

    ap <- get.autogating.param( "symphony", data.dir = out( "fcs" ), panel.filename = "panel.csv", experiment.filename = experiment,
                                events.per.sample = 1000000L )
    fs <- auto.transform( setup.autogating( ap ) )
    ap <- fs$ap
    ap$stability.splits <- 0L
    ap$figure.training <- FALSE
    model <- build.gating.model( gating.plan(), fs$fcs.marker, fs$fcs.panel, species = "mouse" )
    plan <- attr( model, "plan" )
    model <- define.gates( fs, ap, model )

    populations <- lapply( stats::setNames( seq_along( samples ), mouse ), function( i ) {
        x <- fs$fcs.expr.data[ as.character( fs$fcs.event.sample ) == samples[ i ], ]
        scored <- readRDS( out( "drawn", paste0( mouse[ i ], ".rds" ) ) )$scored
        events <- run.gating( model$gate.definitions, x, reference = model$trained.boundaries, transforms = model$transforms )$events
        member <- vapply( plan$gate, function( key ) {
            k <- package$parse.population.key( key, names( events ) )
            seq_len( nrow( x ) ) %in% events[[ k[ 1L ] ]][[ k[ 2L ] ]]
        }, logical( nrow( x ) ) )
        colnames( member ) <- plan$population
        member[ scored, ]
    } )
    saveRDS( list( run = run, constant = r$constant, populations = populations ), out( "autogating", paste0( run, ".rds" ) ) )
    message( run )
}
