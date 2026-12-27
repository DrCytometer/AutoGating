# Leukocytes: half are T cells (CD3+), and 95% of these carry A; the A- cells lie
# at `zero` among the other leukocytes and at `zero.t` among the T cells.  B is
# independent of A.  With `skew`, the A+ T cells tail off towards the negatives.
leukocytes <- function( n = 40000L, positive = 0.95, zero.t = 0.2, skew = 0 ) {
    set.seed( 4 )
    t <- stats::runif( n ) < 0.5
    a <- t & stats::runif( n ) < positive
    b <- stats::runif( n ) < 0.5
    cbind( CD3 = stats::rnorm( n, ifelse( t, 0.7, 0.2 ), 0.03 ),
           A = stats::rnorm( n, ifelse( a, 0.7, ifelse( t, zero.t, 0.2 ) ), 0.03 ) - ifelse( a, skew * pmin( stats::rexp( n ), 4 ), 0 ),
           B = stats::rnorm( n, ifelse( b, 0.7, 0.2 ), 0.03 ) )
}
above.gates <- function( param = list() ) list(
    list( gate.name = "live", gate.type = "1dsep", gate.marker.x = "CD3", algorithm = "tail",
          gate.param = list( fixed.threshold.x = -1 ), populations = list( cells = list( region = "above" ) ) ),
    list( gate.name = "lineage", gate.type = "1dsep", gate.marker.x = "CD3", parent.gate = "live", parent.popul = "cells",
          algorithm = "mixture", gate.param = list(), populations = list( other = list( region = "below" ), T = list( region = "above" ) ) ),
    list( gate.name = "subsets", gate.type = "2dsep", gate.marker.x = "A", gate.marker.y = "B", parent.gate = "lineage",
          parent.popul = "T", algorithm = "mixture",
          gate.param = utils::modifyList( list( algorithm.x = "mixture", algorithm.y = "mixture", boundary.shape.x = "sloped",
                                                boundary.shape.y = "straight", slope.negatives = "auto" ), param ),
          populations = list( neg = list( region = "x-y-|x-y+" ), pos = list( region = "x+y-|x+y+" ) ) ) )
from.above <- function( data, param = list() ) {
    gates <- above.gates( param )
    by.name <- gates.by.name( gates )
    trained <- train.boundaries( gates, data )
    ctx <- gate.context( NULL, NULL )
    c( thresholds.from.above( by.name$subsets, data, trained, by.name, ctx ), list( trained = trained, notes = ctx$notes ) )
}
mean.cut <- function( knots ) mean( curve.values( knots, seq( 0.2, 0.7, 0.1 ) ) )

test_that( "the line starts at the last clean-up gate", {
    gates <- gates.by.name( above.gates() )
    expect_equal( anchor.line( gates$subsets, gates ), list( c( "live", "cells" ), c( "lineage", "T" ) ) )
} )

test_that( "a marker that most cells carry gets the threshold from the populations above", {
    res <- from.above( leukocytes( positive = 0.9, skew = 0.08 ) )
    expect_equal( res$axes, "x" )
    expect_match( res$notes, "A: threshold taken from the populations above" )
    cut <- mean.cut( res$gate.def$gate.param$fixed.curve.x )
    expect_gt( cut, 0.25 )
    expect_lt( cut, 0.4 )
    # The training uses it and says so.
    status <- res$trained$status$subsets
    expect_equal( status$from.above, "x" )
    expect_match( status$message, "taken from the populations above" )
    expect_equal( res$trained$boundaries$subsets[[ 1L ]]$curve.x, res$gate.def$gate.param$fixed.curve.x, ignore_attr = TRUE )
} )

test_that( "the population's own threshold is kept where it serves better", {
    # Many negatives of its own.
    expect_length( from.above( leukocytes( positive = 0.5 ) )$axes, 0L )
    # Negatives much brighter than those above: the threshold from above would
    # lie below all of them.
    expect_length( from.above( leukocytes( positive = 0.9, zero.t = 0.45 ) )$axes, 0L )
} )

test_that( "gates that ask for something else are left alone", {
    data <- leukocytes( positive = 0.9, skew = 0.08 )
    expect_length( from.above( data, list( slope.negatives = "main" ) )$axes, 0L )
    expect_length( from.above( data, list( boundary.shape.x = "straight" ) )$axes, 0L )
    expect_length( from.above( data, list( algorithm.x = "kde_min" ) )$axes, 0L )
    expect_length( from.above( data, list( mixture.components.x = 3L, mixture.cut.x = "lower" ) )$axes, 0L )
    expect_length( from.above( data, list( fixed.threshold.x = 0.4 ) )$axes, 0L )
} )

test_that( "the stability of a threshold from above is that of the populations above", {
    data <- leukocytes( positive = 0.9, skew = 0.08 )
    gates <- above.gates()
    ts <- list( data = data, donor = rep( paste0( "d", 1:4 ), length.out = nrow( data ) ), seed = 1L, samples = "s",
                events.per.sample = 0L, rows = seq_len( nrow( data ) ), per.sample = list() )
    model <- record.training( new.agmodel( gates ), train.boundaries( gates, data ), ts )
    expect_equal( unlist( model$training.summary$gate_status$subsets$from.above ), "x" )
    own <- model
    own$training.summary$gate_status$subsets$from.above <- NULL
    of <- function( m ) subset( gate.stability( m, ts ), gate == "subsets" & axis == "x" )$overlap.worst
    expect_gt( of( model ), 0.95 )
    expect_gte( of( model ), of( own ) )
} )
