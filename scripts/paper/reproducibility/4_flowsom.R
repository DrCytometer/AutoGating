# 4_flowsom.R
#
# FlowSOM with 10 x 10 nodes and 20 metaclusters on all 14 markers, once per run, always
# with seed 1, on the scored cells of the five samples.  The first run of each constant
# sample is repeated with seeds 2 to 6, to show how much the random start alone changes.
#
# Writes <out.dir>/flowsom/<run>_seed<seed>.rds: sample and metacluster of every cell.
# Files already written are kept.
#
#   Rscript 4_flowsom.R [run ...]

source( "settings.R" )
suppressMessages( library( FlowSOM ) )
runs <- utils::read.csv( out( "runs.csv" ), colClasses = "character" )
wanted <- commandArgs( trailingOnly = TRUE )
if ( !length( wanted ) ) wanted <- runs$run
todo <- rbind( data.frame( run = runs$run, seed = 1L ),
               expand.grid( run = runs$run[ grepl( "_01$", runs$run ) ], seed = 2:6, stringsAsFactors = FALSE ) )
todo <- todo[ todo$run %in% wanted, ]
todo$file <- out( "flowsom", sprintf( "%s_seed%d.rds", todo$run, todo$seed ) )

for ( i in which( !file.exists( todo$file ) ) ) {
    r <- runs[ runs$run == todo$run[ i ], ]
    mouse <- c( r$constant, strsplit( r$others, " " )[[ 1L ]] )
    x <- lapply( mouse, function( m ) readRDS( out( "flowsom_input", paste0( m, ".rds" ) ) ) )
    n <- vapply( x, nrow, 0L )
    x <- do.call( rbind, x )
    set.seed( todo$seed[ i ] )
    fsom <- FlowSOM( x, colsToUse = flowsom.markers, xdim = flowsom.grid, ydim = flowsom.grid, nClus = flowsom.k, seed = todo$seed[ i ], scale = FALSE )
    saveRDS( list( run = r$run, constant = r$constant, seed = todo$seed[ i ], sample = rep( mouse, n ), metacluster = as.integer( GetMetaclusters( fsom ) ) ),
             todo$file[ i ] )
    message( basename( todo$file[ i ] ) )
}
