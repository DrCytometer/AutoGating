# An experiment written to FCS files: two batches with three stained samples and
# one control (no antibody for CD39) each.  T cells are CD3+; of them, known
# shares make IFNg, TNF or both.  In batch b2 the background of CD39 and its
# positive cells are three times brighter.

batch.experiment <- function( dir = tempfile( "batches_" ), control = TRUE, n = 6000L, seed = 5L ) {
    fcs.dir <- file.path( dir, "fcs" )
    dir.create( fcs.dir, recursive = TRUE )
    panel <- data.frame( dye = c( "FSC-A", "SSC-A", "Time", "BV421-A", "FITC-A", "PE-A", "APC-A" ),
                         antigen = c( "FSC-A", "SSC-A", "Time", "CD3", "CD39", "IFNg", "TNF" ),
                         type = c( "scatter", "scatter", "time", "lineage", "activation", "activation", "activation" ) )
    files <- data.frame( sample = c( paste0( "b1_s", 1:3 ), "b1_fmo", paste0( "b2_s", 1:3 ), "b2_fmo" ),
                         batch = rep( c( "b1", "b2" ), each = 4L ) )
    files$filename <- paste0( files$sample, ".fcs" )
    files$gate.calculation <- TRUE
    files$Group <- c( "A", "B", "A", "", "B", "A", "B", "" )
    if ( control ) files$control <- ifelse( grepl( "fmo", files$sample ), "FMO CD39", "" )
    p <- seq_len( nrow( panel ) )
    keys <- c( stats::setNames( as.list( panel$dye ), sprintf( "$P%dN", p ) ), stats::setNames( as.list( rep( "32", length( p ) ) ), sprintf( "$P%dB", p ) ),
               stats::setNames( as.list( rep( "0,0", length( p ) ) ), sprintf( "$P%dE", p ) ), stats::setNames( as.list( rep( "4194304", length( p ) ) ), sprintf( "$P%dR", p ) ) )
    seeded.call( seed, function() for ( i in seq_len( nrow( files ) ) ) {
        bright <- if ( files$batch[ i ] == "b2" ) 3 else 1
        t.cell <- seq_len( n ) <= n / 2
        signal <- function( on, m ) ifelse( on, 10^stats::rnorm( n, m, 0.2 ), stats::rnorm( n, 0, 300 ) )
        cd39 <- t.cell & seq_len( n ) %% 4L == 0L & !grepl( "fmo", files$sample[ i ] )
        u <- seq_len( n ) %% 20L
        raw <- cbind( stats::rnorm( n, 1.2e6, 1e5 ), stats::rnorm( n, 6e5, 8e4 ), sort( stats::runif( n, 0, 500 ) ), signal( t.cell, 4.5 ),
                      bright * signal( cd39, 4 ), signal( t.cell & u %in% 0:3, 4.5 ), signal( t.cell & u %in% 2:4, 4.5 ) )
        AutoSpectral::writeFCS( raw, keys, files$filename[ i ], fcs.dir )
    } )
    utils::write.csv( panel, file.path( dir, "panel.csv" ), row.names = FALSE )
    utils::write.csv( files, file.path( dir, "experiment.csv" ), row.names = FALSE )
    get.autogating.param( "aurora", data.dir = fcs.dir, panel.filename = file.path( dir, "panel.csv" ),
                          experiment.filename = file.path( dir, "experiment.csv" ), statistics.dir = file.path( dir, "statistics" ),
                          figure.dir = file.path( dir, "figures" ), figure.training = FALSE, stability.splits = 0L )
}

batch.gates <- function() {
    positive <- function( marker, parent = c( `T cells` = "T" ), algorithm = "tail" )
        list( gate.name = marker, gate.type = "1dsep", gate.marker.x = marker, parent.gate = names( parent ), parent.popul = unname( parent ),
              algorithm = algorithm, gate.param = list(), populations = stats::setNames( list( list( label = paste0( marker, "+" ), region = "above" ) ), paste0( marker, "+" ) ) )
    t.cells <- positive( "CD3", algorithm = "mixture" )
    t.cells[ c( "gate.name", "parent.gate", "parent.popul" ) ] <- list( "T cells", NULL, NULL )
    t.cells$populations <- list( T = list( label = "T cells", region = "above" ) )
    new.agmodel( list( t.cells, positive( "CD39" ), positive( "IFNg", c( `T cells` = "T" ) ), positive( "TNF" ),
                       utils::modifyList( positive( "IFNg", c( CD39 = "CD39+" ) ), list( gate.name = "IFNg on CD39+" ) ) ) )
}
