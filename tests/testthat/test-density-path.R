# Two populations that exclude each other, as CD4 and CD8 T cells: no cells are
# negative for both markers, so only the gap between them shows the threshold.
make.pair <- function( n = 20000L ) {
    set.seed( 3 )
    a <- stats::runif( n ) < 0.5
    list( value = ifelse( a, stats::rnorm( n, 0.58, 0.04 ), stats::rnorm( n, 0.44, 0.04 ) ),
          other = ifelse( a, stats::rnorm( n, 0.25, 0.06 ), stats::rnorm( n, 0.65, 0.06 ) ), a = a )
}

test_that( "the threshold bends along the gap and keeps its height", {
    d <- make.pair()
    knots <- least.density.path( d$value, d$other, 0.51 )$knots
    at <- curve.values( knots, c( 0.25, 0.65 ) )
    expect_lt( at[ 1L ], 0.49 )
    expect_gt( at[ 2L ], 0.53 )
    expect_equal( mean( at ), 0.51, tolerance = 0.04 )
    expect_lte( max( abs( knots[ , 2L ] - 0.51 ) ), ag.path$reach + 1e-9 )
    right <- function( threshold ) mean( ( d$value >= threshold ) == d$a )
    expect_lt( right( 0.51 ), 0.97 )
    expect_gt( right( curve.values( knots, d$other ) ), 0.985 )
} )

test_that( "the threshold stays where it is held", {
    d <- make.pair()
    knots <- least.density.path( d$value, d$other, 0.51, hold = function( x ) x >= 0.45 )$knots
    expect_equal( unique( knots[ knots[ , 1L ] >= 0.45, 2L ] ), 0.51 )
} )

test_that( "without a gap nearby the threshold is nearly straight, and few cells keep it straight", {
    set.seed( 4 )
    knots <- least.density.path( stats::rnorm( 20000L, 0.2, 0.04 ), stats::runif( 20000L ), 0.6 )$knots
    expect_lt( diff( range( knots[ , 2L ] ) ), 0.02 )
    few <- least.density.path( stats::rnorm( 50L ), stats::runif( 50L ), 0.5 )
    expect_null( few$knots )
    expect_match( few$note, "straight threshold was used" )
} )

test_that( "a path does not pass through a population to the empty space behind it", {
    expect_equal( path.density( c( 1, 0, 5, 0 ) ), c( 1, 0, 5, 5 ) )
} )

test_that( "both thresholds of a CD44 and CD62L gate bend, CD44 only on the side it was not calculated on", {
    set.seed( 6 )
    n <- 20000L
    naive <- stats::runif( n ) < 0.6
    x <- cbind( a = ifelse( naive, stats::rnorm( n, 0.3, 0.05 ), stats::rnorm( n, 0.65, 0.06 ) ),
                b = ifelse( naive, stats::rnorm( n, 0.7, 0.05 ), stats::rnorm( n, 0.3, 0.07 ) ) )
    g <- list( gate.name = "g", gate.type = "2dsep", algorithm = "mixture", gate.marker.x = "a", gate.marker.y = "b",
               populations = list( naive = list( region = "x-y+" ), act = list( region = "x+y-" ) ),
               gate.param = list( within.x = "+" ) )
    g <- give.slopes( g, list( a = "CD44", b = "CD62L" ) )
    out <- calculate.gate( x, g, gate.context() )$naive
    expect_false( is.null( out$curve.x ) )
    expect_false( is.null( out$curve.y ) )
    high <- out$curve.x[ , 1L ] > max( out$curve.y[ , 2L ] )
    expect_equal( diff( range( out$curve.x[ high, 2L ] ) ), 0, tolerance = 1e-9 )
} )
