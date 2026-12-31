# 2_make_runs.R
#
# Which samples are analysed together: for each constant sample ten runs with four other
# mice, drawn so that every other mouse is a companion exactly twice.  Also puts the
# scored cells of all samples on one display scale for FlowSOM, with logicle widths from
# all 21 samples; AutoGating sets its scales itself, from the five samples of a run.
#
# Writes in <out.dir>: runs.csv (run, constant, others) and flowsom_input/<mouse>.rds
# (scored cells x markers).
#
#   Rscript 2_make_runs.R

source( "settings.R" )
suppressMessages( library( AutoGating ) )

set.seed( 20171L )
runs <- do.call( rbind, lapply( constant.samples, function( constant ) {
    others <- unlist( lapply( 1:2, function( round ) {
        s <- sample( setdiff( mice, constant ) )
        vapply( 1:5, function( i ) paste( sort( s[ ( i - 1L ) * 4L + 1:4 ] ), collapse = " " ), "" )
    } ) )
    data.frame( run = sprintf( "%s_%02d", constant, 1:10 ), constant = constant, others = others )
} ) )
utils::write.csv( runs, out( "runs.csv" ), row.names = FALSE )

samples <- paste0( "M", mice )
experiment <- out( "all_samples.csv" )
utils::write.csv( data.frame( filename = paste0( samples, ".fcs" ), sample = samples, gate.calculation = TRUE ), experiment, row.names = FALSE )
fs <- auto.transform( setup.autogating( get.autogating.param( "symphony", data.dir = out( "fcs" ), panel.filename = "panel.csv",
    experiment.filename = experiment, events.per.sample = 100000L ) ) )
panel <- utils::read.csv( "panel.csv", stringsAsFactors = FALSE )
for ( mouse in mice ) {
    x <- AutoSpectral::readFCS( out( "fcs", paste0( "M", mouse, ".fcs" ) ) )
    x <- x[ readRDS( out( "drawn", paste0( mouse, ".rds" ) ) )$scored, panel$dye[ match( flowsom.markers, panel$antigen ) ] ]
    colnames( x ) <- flowsom.markers
    for ( m in flowsom.markers ) x[ , m ] <- fs$ap$transform[[ m ]]( x[ , m ] )
    saveRDS( x, out( "flowsom_input", paste0( mouse, ".rds" ) ), compress = FALSE )
}
