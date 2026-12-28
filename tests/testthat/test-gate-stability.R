# Six donors whose cells are 30% positive on A. On B every cell is one
# population, centred lower in half of the donors.
make.training <- function( donors = 6L, n = 2000L ) {
    set.seed( 1 )
    data <- do.call( rbind, lapply( seq_len( donors ), function( d ) {
        pos <- stats::runif( n ) < 0.3
        cbind( A = stats::rnorm( n, ifelse( pos, 0.7, 0.25 ), 0.04 ),
               B = stats::rnorm( n, if ( d %% 2L ) 0.3 else 0.6, 0.05 ) )
    } ) )
    list( data = data, donor = rep( paste0( "d", seq_len( donors ) ), each = n ), seed = 1L )
}

two.sides <- list( neg = list( region = "below" ), pos = list( region = "above" ) )
gate <- function( name, channel, algorithm = "mixture", param = list(), parent = NULL, popul = NULL )
    list( gate.name = name, gate.type = "1dsep", gate.marker.x = channel, parent.gate = parent,
          parent.popul = popul, populations = two.sides, algorithm = algorithm, gate.param = param )

trained.model <- function( gates, ts ) {
    model <- new.agmodel( gates )
    record.training( model, train.boundaries( gates, ts$data ),
                     c( ts, list( samples = unique( ts$donor ), events.per.sample = 0L,
                                  rows = seq_len( nrow( ts$data ) ), per.sample = list() ) ) )
}

test_that( "a threshold between two populations is stable, one that follows the donors is not", {
    ts <- make.training()
    model <- trained.model( list( gate( "a", "A" ), gate( "b", "B", "tail" ) ), ts )
    s <- gate.stability( model, ts )
    expect_equal( s$gate, c( "b", "a" ) )
    expect_equal( s$n.splits, c( 10L, 10L ) )
    expect_gt( s$overlap.worst[ 2L ], 0.99 )
    expect_lt( s$overlap.worst[ 1L ], 0.7 )
    expect_equal( s$flag, c( "unstable", NA ) )
} )

test_that( "the overlap is that of the smaller side", {
    ts <- make.training()
    g <- gate( "a", "A" )
    b <- function( t ) list( neg = list( threshold.x = t, region = "below" ) )
    lo <- above.threshold( g, b( 0.75 ), "x", ts$data )
    hi <- above.threshold( g, b( 0.80 ), "x", ts$data )
    expect_equal( lo, unname( ts$data[ , "A" ] >= 0.75 ) )
    expect_gt( mask.overlap( !lo, !hi ), 0.95 )
    expect_lt( mask.overlap( lo, hi ), 0.2 )
} )

test_that( "copied and manual thresholds are left out and reference populations are used", {
    ts <- make.training()
    gates <- list( gate( "a", "A" ),
                   gate( "copy", "A", "replicate", list( replicate.x = list( gate = "a" ) ), "a", "neg" ),
                   gate( "manual", "A", param = list( fixed.threshold.x = 0.5 ) ),
                   gate( "ref", "B", "replicate",
                         list( replicate.x = list( population = "a/pos", algorithm = "tail" ) ), "a", "neg" ) )
    s <- gate.stability( trained.model( gates, ts ), ts )
    expect_setequal( s$gate, c( "a", "ref" ) )
    expect_equal( s$calculated.on[ s$gate == "ref" ], "a/pos" )
    expect_equal( s$algorithm[ s$gate == "ref" ], "tail" )
} )

test_that( "a threshold shared by several gates is listed once and flags all of them", {
    ts <- make.training()
    shared <- function( name, side, factor = 1 ) gate( name, "B", "replicate", list(
        replicate.x = list( population = "a/pos", algorithm = "tail" ), threshold.factor = factor ), "a", side )
    gates <- list( gate( "a", "A" ), shared( "b1", "neg" ), shared( "b2", "pos" ), shared( "b3", "neg", 2 ) )
    model <- trained.model( gates, ts )
    model$transforms <- list( B = list( id = 0L, scale.t = 1, linear.a = 0 ) )
    s <- gate.stability( model, ts )
    expect_equal( s$gate, c( "b1", "b3", "a" )[ order( match( c( "b1", "b3", "a" ), s$gate ) ) ] )
    expect_equal( s$n.gates[ s$gate == "b1" ], 2L )
    expect_equal( attr( s, "gates" )[[ which( s$gate == "b1" ) ]], c( "b1", "b2" ) )
    flagged <- suppressMessages( record.stability( model, ts, c( "a", "b1", "b2" ), 10L ) )
    expect_equal( flagged$training.summary$gate_status$b2$flag, "unstable" )
    expect_true( is.na( flagged$training.summary$gate_status$b3$flag ) )
} )

test_that( "both axes of a 2dsep gate and polygon gates are scored", {
    ts <- make.training()
    quad <- list( gate.name = "q", gate.type = "2dsep", gate.marker.x = "A", gate.marker.y = "B",
                  populations = list( dn = list( region = "x-y-" ) ), algorithm = "mixture", gate.param = list() )
    free <- list( gate.name = "f", gate.type = "free", gate.marker.x = "A", gate.marker.y = "B",
                  populations = list( all = list( region = "inside" ) ), algorithm = "all", gate.param = list() )
    s <- gate.stability( trained.model( list( quad, free ), ts ), ts )
    expect_setequal( paste( s$gate, s$axis ), c( "q x", "q y", "f shape" ) )
    expect_true( all( s$overlap >= 0 & s$overlap <= 1 ) )
} )

test_that( "donor halves are distinct splits and one donor cannot be split", {
    expect_length( donor.halves( letters[ 1:6 ] ), 10L )
    expect_length( donor.halves( letters[ 1:5 ] ), 10L )
    expect_length( donor.halves( letters[ 1:4 ] ), 3L )
    big <- donor.halves( paste0( "d", 1:30 ), 10L )
    expect_length( unique( big ), 10L )
    expect_true( all( vapply( big, sum, 1L ) == 15L ) )
    expect_length( donor.halves( "a" ), 0L )
    ts <- make.training( 1L )
    expect_equal( nrow( gate.stability( trained.model( list( gate( "a", "A" ) ), ts ), ts ) ), 0L )
} )

test_that( "unstable gates keep their boundary, are flagged, and the table survives the model file", {
    ts <- make.training()
    model <- trained.model( list( gate( "a", "A" ), gate( "b", "B", "tail" ) ), ts )
    flagged <- suppressMessages( record.stability( model, ts, c( "a", "b" ), 10L ) )
    expect_message( record.stability( model, ts, c( "a", "b" ), 10L ), "Gate 'b': B threshold depends on" )
    expect_equal( flagged$trained.boundaries, model$trained.boundaries )
    expect_equal( flagged$training.summary$gate_status$b$flag, "unstable" )
    expect_true( is.na( flagged$training.summary$gate_status$a$flag ) )
    path <- tempfile( fileext = ".agmodel" )
    write.agmodel( flagged, path )
    back <- read.agmodel( path )
    expect_equal( back$training.summary$stability[[ 1L ]]$gate, "b" )
    expect_equal( back$training.summary$stability[[ 1L ]]$overlap.worst,
                  flagged$training.summary$stability[[ 1L ]]$overlap.worst )
    expect_identical( record.stability( model, ts, c( "a", "b" ), 0L ), model )
} )

test_that( "donor and batch are written to the experiment file", {
    dir <- tempfile()
    dir.create( dir )
    file.create( file.path( dir, c( "s1.fcs", "s2.fcs" ) ) )
    meta <- data.frame( Sample = c( "s1", "s2" ), person = c( "p1", "p1" ), day = 1:2 )
    ex <- suppressMessages( create.experiment.file( meta, dir, file.path( dir, "ex.csv" ),
                                                    donor.col = "person", batch.col = "day" ) )
    expect_equal( ex$donor, c( "p1", "p1" ) )
    expect_equal( ex$batch, c( "1", "2" ) )
    expect_named( suppressMessages( create.experiment.file( meta, dir, file.path( dir, "ex.csv" ) ) ),
                  c( "filename", "sample", "gate.calculation" ) )
} )

test_that( "a threshold beyond all the cells is flagged and not changed", {
    ts <- make.training()
    beyond <- gate( "beyond", "A" )
    model <- trained.model( list( gate( "a", "A" ), beyond ), ts )
    result <- list( boundaries = model$trained.boundaries,
                    parent.events = list( a = seq_len( nrow( ts$data ) ), beyond = seq_len( nrow( ts$data ) ) ) )
    result$boundaries$beyond <- lapply( result$boundaries$beyond, function( b ) { b$threshold.x <- 0.99; b } )
    model$trained.boundaries <- result$boundaries
    expect_message( flagged <- flag.one.sided( model, result, ts$data ), "Gate 'beyond': only 0 of 12000 cells lie above the A threshold" )
    expect_equal( flagged$training.summary$gate_status$beyond$flag, "one-sided" )
    expect_true( is.na( flagged$training.summary$gate_status$a$flag ) )
    expect_equal( flagged$trained.boundaries, model$trained.boundaries )
    # Few cells say little about where a threshold belongs.
    expect_silent( flag.one.sided( model, result, ts$data, min.parent = 20000L ) )
} )
