# One tail fraction for the whole model, and the gates that have their own.

cells <- function() seeded.call( 3L, function() cbind(
    CD3 = c( stats::rnorm( 6000, 0.2, 0.04 ), stats::rnorm( 4000, 0.7, 0.05 ) ),
    CD25 = c( stats::rnorm( 9000, 0.25, 0.05 ), stats::rnorm( 1000, 0.45, 0.05 ) ),
    CD127 = stats::rnorm( 10000, 0.3, 0.06 ) ) )

strict.gate <- function( name, x, y = NULL, algorithm = "robust_tail", param = list(), parent = NULL )
    list( gate.name = name, gate.type = if ( is.null( y ) ) "1dsep" else "2dsep", gate.marker.x = x, gate.marker.y = y,
          algorithm = algorithm, gate.param = param, parent.gate = names( parent ), parent.popul = unname( parent ),
          populations = list( `+` = list( label = "+", region = if ( is.null( y ) ) "above" else "x+y+" ) ) )

strict.model <- function() new.agmodel( list(
    strict.gate( "T", "CD3", algorithm = "mixture" ),
    strict.gate( "CD25", "CD25", parent = c( T = "+" ) ),
    strict.gate( "own", "CD25", param = list( tail.fraction = 0.01 ) ),
    strict.gate( "two", "CD25", "CD127", param = list( tail.fraction.x = 0.02 ) ),
    strict.gate( "blend", "CD25", algorithm = "blend" ),
    strict.gate( "on T", "CD127", algorithm = "replicate",
                 param = list( replicate.x = list( population = "T/+", algorithm = "tail" ) ) ),
    strict.gate( "copy", "CD25", algorithm = "replicate", param = list( replicate.x = list( gate = "own" ) ) ) ) )

cuts <- function( model, axis = "x" ) {
    b <- train.boundaries( model$gate.definitions, cells(), tail.fraction = model$application$tail.fraction )$boundaries
    vapply( b, function( e ) e[[ 1L ]][[ paste0( "threshold.", axis ) ]], numeric( 1 ) )
}

test_that( "the model's tail fraction moves the gates without one of their own", {
    model <- strict.model()
    before <- cuts( model )
    after <- cuts( set.tail.fraction( model, 0.05 ) )
    expect_equal( after[ c( "T", "own", "two", "copy" ) ], before[ c( "T", "own", "two", "copy" ) ] )
    expect_true( all( after[ c( "CD25", "blend", "on T" ) ] < before[ c( "CD25", "blend", "on T" ) ] ) )
    expect_lt( cuts( set.tail.fraction( model, 0.05 ), "y" )[[ "two" ]], cuts( model, "y" )[[ "two" ]] )
} )

test_that( "the model's tail fraction is the same as setting it on each gate", {
    model <- set.tail.fraction( strict.model(), 0.01 )
    each <- strict.model()
    each$gate.definitions <- lapply( each$gate.definitions, function( g ) {
        if ( is.null( g$gate.param[[ "tail.fraction" ]] ) ) g$gate.param$tail.fraction <- 0.01
        g
    } )
    expect_equal( cuts( model ), cuts( each ) )
    expect_equal( cuts( model, "y" ), cuts( each, "y" ) )
} )

test_that( "the default can be set and changes nothing", {
    model <- strict.model()
    model$trained.boundaries <- train.boundaries( model$gate.definitions, cells() )$boundaries
    expect_identical( set.tail.fraction( model, 1e-4 ), model )
    changed <- set.tail.fraction( model, 0.001 )
    expect_length( changed$trained.boundaries, 0L )
    expect_equal( cuts( set.tail.fraction( changed, 1e-4 ) ), cuts( model ) )
    for ( bad in list( 0, 0.6, NA, "a", c( 0.1, 0.2 ), NULL ) ) expect_error( set.tail.fraction( model, bad ), "tail fraction" )
} )

test_that( "the tail fraction of each threshold is shown", {
    f <- gate.tail.fractions( set.tail.fraction( strict.model(), 0.001 ) )
    at <- function( gate, axis = "x" ) f[ f$gate == gate & f$axis == axis, ]
    expect_equal( at( "CD25" )$tail.fraction, 0.001 )
    expect_equal( at( "CD25" )$source, "model" )
    expect_equal( at( "own" )$tail.fraction, 0.01 )
    expect_equal( at( "own" )$source, "gate" )
    expect_equal( c( at( "two" )$tail.fraction, at( "two", "y" )$tail.fraction ), c( 0.02, 0.001 ) )
    expect_equal( f$used[ match( c( "T", "CD25", "blend", "on T", "copy" ), f$gate ) ], c( FALSE, TRUE, TRUE, TRUE, FALSE ) )
    text <- gate.table( set.tail.fraction( strict.model(), 0.001 ) )
    expect_equal( text$tail.fraction[ match( c( "T", "CD25", "own", "two" ), text$gate ) ], c( "", "0.1%", "1% (own)", "2% (own) / 0.1%" ) )
    expect_equal( nrow( gate.tail.fractions( new.agmodel( list() ) ) ), 0L )
} )

test_that( "a trained gate shows whether its threshold became a tail", {
    x <- cells()
    g <- strict.gate( "IL4", "CD127", algorithm = "mixture", param = list( expected.x = "mixture" ), parent = c( all = "+" ) )
    all <- strict.gate( "all", "CD3", param = list( fixed.threshold.x = -1 ) )
    model <- new.agmodel( list( all, g ) )
    result <- train.boundaries( model$gate.definitions, x )
    expect_match( result$status$IL4$shape, "tail threshold" )
    ts <- list( samples = "a", rows = seq_len( nrow( x ) ) )
    trained <- record.training( model, result, ts )
    used <- function( m ) with( gate.tail.fractions( m ), used[ gate == "IL4" ] )
    expect_false( used( model ) )
    expect_true( used( trained ) )
    again <- train.boundaries( model$gate.definitions, x, done = trained$trained.boundaries )
    expect_true( used( record.training( trained, again, ts ) ) )
} )

test_that( "a model file keeps the tail fraction, and has none unless it was set", {
    file <- tempfile( fileext = ".agmodel" )
    write.agmodel( set.tail.fraction( strict.model(), 0.05 ), file )
    expect_equal( suppressMessages( read.agmodel( file ) )$application$tail.fraction, 0.05 )
    write.agmodel( strict.model(), file )
    expect_false( any( grepl( "tail_fraction\": 0.0001", readLines( file ), fixed = TRUE ) ) )
    expect_false( "tail.fraction" %in% names( suppressMessages( read.agmodel( file ) )$application ) )
} )

test_that( "the gate editor shows and clears a tail fraction that both axes share", {
    g <- strict.gate( "both", "CD25", "CD127", param = list( tail.fraction = 0.01 ) )
    v <- gate.form.values( g )
    expect_equal( c( v$tail.fraction.x, v$tail.fraction.y ), c( 0.01, 0.01 ) )
    kept <- gate.from.form( v, g )
    expect_equal( c( axis.tail.fraction( kept, "x" ), axis.tail.fraction( kept, "y" ) ), c( 0.01, 0.01 ) )
    v$tail.fraction.x <- NA
    cleared <- gate.from.form( v, g )
    expect_equal( c( axis.tail.fraction( cleared, "x" ), axis.tail.fraction( cleared, "y" ) ), c( 1e-4, 0.01 ) )
} )
