# robust_tail and blend: outliers below the negatives, rare and clear positives,
# and their use in gates.

negatives <- function( n ) stats::rnorm( n, 0.2, 0.04 )

test_that( "robust_tail is the normal quantile above the negatives' peak", {
    set.seed( 1 )
    x <- c( negatives( 50000L ), stats::rnorm( 1000L, 0.7, 0.05 ) )
    expect_equal( threshold.robust.tail( x, 0.01 ), 0.2 + stats::qnorm( 0.99 ) * 0.04, tolerance = 0.03 )
    expect_equal( threshold.robust.tail( x, 1e-4 ), 0.2 + stats::qnorm( 1 - 1e-4 ) * 0.04, tolerance = 0.03 )
    expect_equal( compute.threshold( x, "robust_tail", list( tail.fraction = 0.01 ) ), threshold.robust.tail( x, 0.01 ) )
} )

test_that( "low outliers move tail but not robust_tail", {
    set.seed( 2 )
    x <- negatives( 5000L )
    with.outliers <- c( x, stats::runif( 25L, -0.3, 0 ) )
    expect_gt( threshold.tail( with.outliers ) - threshold.tail( x ), 0.1 )
    expect_lt( abs( threshold.robust.tail( with.outliers ) - threshold.robust.tail( x ) ), 0.01 )
} )

test_that( "blend is the mixture for clear populations and the tail for rare positives", {
    set.seed( 3 )
    clear <- c( negatives( 6000L ), stats::rnorm( 4000L, 0.7, 0.05 ) )
    expect_equal( threshold.blend( clear ), threshold.mixture( clear ), tolerance = 1e-3 )
    rare <- c( negatives( 9900L ), stats::rnorm( 100L, 0.7, 0.05 ) )
    expect_equal( threshold.blend( rare ), threshold.robust.tail( rare ) )
    middle <- c( negatives( 7000L ), stats::rnorm( 3000L, 0.27, 0.05 ) )
    both <- c( threshold.robust.tail( middle ), threshold.mixture( middle ) )
    expect_gt( threshold.blend( middle ), min( both ) )
    expect_lt( threshold.blend( middle ), max( both ) )
} )

test_that( "a blend stopped at the valley does not run past a few dead cells", {
    set.seed( 4 )
    living <- c( stats::rnorm( 9000L, 0.35, 0.05 ), stats::rnorm( 700L, 0.5, 0.06 ) )
    x <- c( living, stats::rnorm( 300L, 0.75, 0.03 ) )
    expect_equal( below.valley( x, 0.9 ), 0.66, tolerance = 0.05 )
    expect_equal( below.valley( x, 0.4 ), 0.4 )
    expect_equal( compute.threshold( x, "blend", list( stop.at.valley = TRUE ) ), min( threshold.blend( x ), below.valley( x, Inf ) ) )
    expect_equal( below.valley( living, 0.9 ), 0.9 )
    expect_equal( below.valley( c( living, stats::rnorm( 20L, 0.75, 0.01 ) ), 0.9 ), 0.9 )
    expect_equal( below.valley( rep( 1, 50L ), 0.9 ), 0.9 )
} )

test_that( "positive_tail is the lower edge of a population that nearly all events belong to", {
    set.seed( 5 )
    x <- c( stats::rnorm( 9700L, 0.65, 0.03 ), stats::runif( 300L, 0.1, 0.5 ) )
    expect_gt( threshold.tail( x ), max( x ) - 0.05 )
    t <- compute.threshold( x, "positive_tail" )
    expect_gt( mean( x > t ), 0.96 )
    expect_equal( t, 0.65 + stats::qnorm( 1e-4 ) * 0.03, tolerance = 0.05 )
} )

test_that( "few or identical events give a threshold", {
    for ( f in list( threshold.robust.tail, threshold.positive.tail, threshold.blend ) ) {
        expect_true( is.finite( f( c( 0.1, 0.2, 0.3 ) ) ) )
        expect_true( is.finite( f( rep( 0.2, 100L ) ) ) )
        expect_equal( f( numeric( 0 ) ), 0 )
    }
} )

test_that( "both algorithms work in gates, on other populations and with a slope", {
    set.seed( 4 )
    n <- 20000L
    a <- stats::runif( n ) < 0.02
    data <- cbind( A = ifelse( a, stats::rnorm( n, 0.7, 0.05 ), negatives( n ) ), B = stats::runif( n ) )
    gate <- function( algorithm, param = list() ) list(
        gate.name = "g", gate.type = "1dsep", gate.marker.x = "A", gate.marker.y = "B", sep.axis = "x",
        populations = list( pos = list( region = "above" ) ), algorithm = algorithm, gate.param = param )
    for ( algorithm in c( "robust_tail", "blend" ) ) {
        straight <- train.boundaries( list( gate( algorithm ) ), data )
        t <- straight$boundaries$g[[ 1L ]]$threshold.x
        expect_gt( t, 0.3 )
        expect_lt( t, 0.4 )
        sloped <- train.boundaries( list( gate( algorithm, list( boundary.shape = "sloped" ) ) ), data )
        curve <- sloped$boundaries$g[[ 1L ]]$curve.x
        expect_false( is.null( curve ) )
        expect_equal( mean( range( curve[ , 2L ] ) ), t, tolerance = 0.05 )
    }
} )

test_that( "a borrowed threshold keeps the gate's algorithm", {
    top <- list( gate.name = "a", gate.type = "1dsep", gate.marker.x = "A", algorithm = "mixture",
                 populations = list( pos = list( region = "above" ) ), gate.param = list() )
    child <- list( gate.name = "c", gate.type = "1dsep", gate.marker.x = "C", algorithm = "robust_tail",
                   parent.gate = "b", parent.popul = "pos", populations = list( pos = list( region = "above" ) ),
                   gate.param = list() )
    middle <- utils::modifyList( top, list( gate.name = "b", parent.gate = "a", parent.popul = "pos" ) )
    by.name <- gates.by.name( list( top, middle, child ) )
    events <- function( gate, population ) if ( gate == "a" ) 20000L else 200L
    borrowed <- borrow.thresholds( child, by.name, 200L, events, 1000L )
    expect_equal( borrowed$population, "a/pos" )
    expect_equal( borrowed$gate.def$gate.param$replicate.x$algorithm, "robust_tail" )
    child$algorithm <- "blend"
    expect_length( borrow.thresholds( child, by.name, 200L, events, 1000L )$axes, 0L )
} )
