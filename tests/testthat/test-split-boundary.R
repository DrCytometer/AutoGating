# CD4 T cells (CD127 against FOXP3) among CD3 T cells: Tregs are CD127- FOXP3+,
# and the FOXP3 background is higher and wider on the CD127+ cells.  The CD4-
# T cells have a lower background.
treg.data <- function( n = 40000L, seed = 8L, zero = 0.2 ) {
    set.seed( seed )
    cd4 <- stats::runif( n ) < 0.6
    treg <- cd4 & stats::runif( n ) < 0.06
    high <- !treg & stats::runif( n ) < 0.75
    cd127 <- ifelse( high, stats::rnorm( n, 0.7, 0.05 ), stats::rnorm( n, 0.35, 0.04 ) )
    background <- ifelse( high, stats::rnorm( n, 0.3, 0.04 ), stats::rnorm( n, ifelse( cd4, 0.25, 0.22 ), ifelse( cd4, 0.025, 0.02 ) ) )
    foxp3 <- ifelse( treg, stats::rnorm( n, 0.6, 0.05 ), background )
    list( data = cbind( CD4 = ifelse( cd4, stats::rnorm( n, 0.7, 0.04 ), stats::rnorm( n, 0.2, 0.04 ) ),
                        CD127 = cd127, FOXP3 = foxp3 ), treg = treg, cd4 = cd4 )
}

treg.gates <- function() list(
    list( gate.name = "lineage", gate.number = 1L, gate.type = "1dsep", gate.marker.x = "CD4", parent.popul = "root",
          algorithm = "mixture", gate.param = list(),
          populations = list( `CD4-` = list( region = "below" ), CD4 = list( region = "above" ) ) ),
    list( gate.name = "regulatory", gate.number = 2L, gate.type = "2dsep", gate.marker.x = "CD127", gate.marker.y = "FOXP3",
          parent.gate = "lineage", parent.popul = "CD4", algorithm = "mixture",
          gate.param = list( algorithm.x = "mixture", algorithm.y = "mixture", boundary.shape.x = "straight",
                             boundary.shape.y = "sloped", slope.negatives = "split" ),
          populations = list( Treg = list( region = "x-y+" ), Tconv = list( region = "x-y-|x+y-|x+y+" ) ) ) )

test_that( "a split boundary joins the thresholds of the two sides", {
    d <- treg.data()
    x <- d$data[ d$cd4, ]
    fit <- fit.sloped.threshold( x[ , "FOXP3" ], x[ , "CD127" ], "mixture", list( slope.negatives = "split" ) )
    split <- threshold.mixture( x[ , "CD127" ] )
    low <- x[ , "CD127" ] < split
    at <- function( v, knots = fit$knots ) curve.values( knots, v )
    # Each threshold lies where its cells are densest.
    expect_equal( at( densest.value( x[ low, "CD127" ] ) ), threshold.mixture( x[ low, "FOXP3" ] ) )
    expect_equal( at( densest.value( x[ !low, "CD127" ] ) ), threshold.robust.tail( x[ !low, "FOXP3" ] ) )
    expect_equal( densest.value( x[ low, "CD127" ] ), 0.35, tolerance = 0.05 )
    expect_false( is.unsorted( fit$knots[ , 2 ] ) )
    # Flat on both ends; the rise above the upper point is at most one spread.
    expect_equal( at( -1 ), at( 0.2 ) )
    top <- threshold.robust.tail( x[ !low, "FOXP3" ] )
    expect_gt( at( 2 ), top )
    expect_lte( at( 2 ), top + negative.spread( x[ , "FOXP3" ], kde.mode( x[ , "FOXP3" ] ) ) )
} )

test_that( "the lower end falls gently to the negatives one level up", {
    d <- treg.data()
    x <- d$data[ d$cd4, c( "FOXP3", "CD127" ) ]
    # The cells one level up are dimmer.
    above <- cbind( x[ , 1 ] - 0.15 * ( x[ , 1 ] < 0.45 ), x[ , 2 ] )
    p <- list( slope.negatives = "split", slope.zero = 0.2, slope.above = above )
    knots <- fit.sloped.threshold( x[ , 1 ], x[ , 2 ], "mixture", p )$knots
    flat <- fit.sloped.threshold( x[ , 1 ], x[ , 2 ], "mixture", p[ -2 ] )$knots
    end <- threshold.robust.tail( above[ above[ , 2 ] < threshold.mixture( x[ , 2 ] ), 1 ] )
    expect_equal( curve.values( knots, 0.2 ), end )
    expect_equal( curve.values( knots, 0 ), end )
    expect_lt( end, curve.values( flat, 0.2 ) )
    expect_equal( curve.values( knots, 0.5 ), curve.values( flat, 0.5 ) )
    # A higher edge one level up does not lift the lower end.
    p$slope.above <- cbind( x[ , 1 ] + 0.2, x[ , 2 ] )
    raised <- fit.sloped.threshold( x[ , 1 ], x[ , 2 ], "mixture", p )$knots
    expect_equal( curve.values( raised, 0.2 ), curve.values( flat, 0.2 ) )
    # A threshold between dim and bright cells stays level.
    level <- fit.sloped.threshold( x[ , 1 ], x[ , 2 ], "mixture",
                                   list( slope.negatives = "split", slope.zero = 0.2, slope.above = above, slope.level = TRUE ) )$knots
    expect_equal( level, flat )
    # Cells below the split that lie at zero themselves leave nothing to fall towards.
    p$slope.above <- above
    p$slope.zero <- densest.value( x[ x[ , 2 ] < threshold.mixture( x[ , 2 ] ), 2 ] ) - 0.001
    expect_equal( fit.sloped.threshold( x[ , 1 ], x[ , 2 ], "mixture", p )$knots, flat )
    # Too few cells on one side: a straight threshold, with a note.
    few <- c( which( x[ , 2 ] > 0.55 )[ 1:60 ], which( x[ , 2 ] < 0.4 )[ 1:20 ] )
    none <- fit.sloped.threshold( x[ few, 1 ], x[ few, 2 ], "mixture", p )
    expect_null( none$knots )
    expect_match( none$note, "straight threshold" )
} )

test_that( "training gives a split boundary the population above the parent", {
    d <- treg.data()
    r <- train.boundaries( treg.gates(), d$data )
    treg <- seq_len( nrow( d$data ) ) %in% r$events$regulatory$Treg
    expect_gt( sum( treg & d$treg ) / sum( d$treg ), 0.97 )
    expect_gt( sum( treg & d$treg ) / sum( treg ), 0.9 )
    by.name <- gates.by.name( treg.gates() )
    g <- resolve.replicates( by.name$regulatory, d$data, r, by.name, gate.context() )$gate.def
    expect_equal( dim( g$gate.param$slope.above.y ), c( nrow( d$data ), 2L ) )
    expect_identical( colnames( g$gate.param$slope.above.y ), c( "FOXP3", "CD127" ) )
    expect_null( events.above.parent( by.name$lineage, d$data, r, by.name )$gate.param$slope.above.x )
} )

test_that( "FOXP3 drawn against CD127 converts to a split boundary, other pairs do not", {
    d <- treg.data()
    box <- function( x, y ) cbind( x[ c( 1, 2, 2, 1 ) ], y[ c( 1, 1, 2, 2 ) ] )
    drawn <- treg.gates()
    drawn[[ 2 ]][ c( "algorithm", "gate.param", "proposal.rule" ) ] <- list( "imported", list(), "histogram" )
    drawn[[ 2 ]]$populations <- list( Treg = list( region = "x-y+" ) )
    drawn[[ 2 ]]$template <- list( Treg = list( shape.channels = c( "CD127", "FOXP3" ), region = "x-y+",
                                                boundary = box( c( 0, 0.5 ), c( 0.42, 1 ) ) ) )
    convert <- function( gates, data ) {
        out <- convert.imported.gates( gates, data )
        list( gate = out$gate.definitions[[ 2 ]], row = out$proposals )
    }
    out <- convert( drawn, d$data )
    gp <- out$gate$gate.param
    expect_identical( gp$slope.negatives, "split" )
    expect_identical( c( gp$algorithm.x, gp$algorithm.y ), c( "mixture", "mixture" ) )
    expect_identical( sloped.axes( out$gate ), "y" )
    expect_match( out$row$reason.y, "robust tail" )
    # CD25 in the place of FOXP3.
    other <- d$data
    colnames( other )[ 3 ] <- "CD25"
    drawn[[ 2 ]]$gate.marker.y <- "CD25"
    drawn[[ 2 ]]$template$Treg$shape.channels[ 2 ] <- "CD25"
    expect_false( identical( convert( drawn, other )$gate$gate.param$slope.negatives, "split" ) )
    # Other names of the markers, and the channel map of a panel.
    g <- list( gate.type = "2dsep", gate.marker.x = "FoxP3", gate.marker.y = "IL-7Ra" )
    expect_identical( find.split.rule( g )$axis, "x" )
    g[ 2:3 ] <- c( "B1-A", "V2-A" )
    expect_null( find.split.rule( g ) )
    expect_identical( find.split.rule( g, channel.map = list( `B1-A` = "CD127", `V2-A` = "FOXP3" ) )$axis, "y" )
} )

test_that( "NK, B cell and CD123 gates get their split boundary on the right parents only", {
    two <- function( x, y ) list( gate.type = "2dsep", gate.marker.x = x, gate.marker.y = y )
    nk <- find.split.rule( two( "CD56", "CD16" ), "NK" )
    expect_identical( c( nk$axis, nk$algorithm ), c( "x", "mixture" ) )
    expect_true( give.split.boundary( two( "CD56", "CD16" ), nk )$gate.param$slope.level )
    expect_null( give.split.boundary( two( "FOXP3", "CD127" ), find.split.rule( two( "FOXP3", "CD127" ) ) )$gate.param$slope.level )
    expect_null( find.split.rule( two( "CD56", "CD16" ), "Leukocyte" ) )
    expect_null( find.split.rule( two( "CD27", "CD3" ), "CD4" ) )
    # The parent is not recognised, but its daughters are.
    parent <- list( parent = NA_character_, near = "Leukocyte" )
    nk.gate <- list( gate.name = "g", populations = list( bright = list(), dim = list() ) )
    types <- c( `g/bright` = "CD56bright NK", `g/dim` = "CD56dim NK" )
    expect_identical( fj.split.type( nk.gate, parent, types ), "NK" )
    expect_identical( fj.split.type( nk.gate, parent, types[ 1 ] ), "Leukocyte" )
    b <- give.split.boundary( two( "CD3", "CD27" ), find.split.rule( two( "CD3", "CD27" ), "B cell" ) )
    expect_identical( sloped.axes( b ), "x" )
    expect_null( b$gate.param$algorithm.y )
    one <- list( gate.type = "1dsep", gate.marker.x = "CD123", gate.marker.y = "CD45" )
    g <- give.split.boundary( one, find.split.rule( one ) )
    expect_identical( c( find.split.rule( one )$algorithm, boundary.shape( g ), g$gate.param$slope.negatives ),
                      c( "blend", "sloped", "split" ) )
    expect_null( find.split.rule( list( gate.type = "1dsep", gate.marker.x = "CD45", gate.marker.y = "CD123" ) ) )
} )

test_that( "negatives hidden among mostly positive cells are found on the other side", {
    set.seed( 3 )
    n <- 12000
    memory <- stats::runif( n ) < 0.2
    # Memory cells are mostly negative for the marker, the others mostly positive.
    positive <- stats::runif( n ) < ifelse( memory, 0.1, 0.85 )
    v <- ifelse( positive, stats::rnorm( n, 0.6, 0.06 ), stats::rnorm( n, 0.3, 0.03 ) )
    other <- ifelse( memory, stats::rnorm( n, 0.6, 0.05 ), stats::rnorm( n, 0.2, 0.04 ) )
    knots <- fit.sloped.threshold( v, other, "mixture", list( slope.negatives = "split" ) )$knots
    expect_equal( curve.values( knots, 0.2 ), 0.4, tolerance = 0.05 )
    expect_false( is.unsorted( knots[ , 2 ] ) )
} )

test_that( "the gate form keeps a split boundary", {
    g <- treg.gates()[[ 2 ]]
    v <- gate.form.values( g )
    expect_identical( v$slope.negatives, "split" )
    expect_identical( gate.from.form( v, g )$gate.param$slope.negatives, "split" )
} )

test_that( "the default slope follows the gap where one side does not show the negatives", {
    set.seed( 5 )
    n <- 20000L
    other <- stats::runif( n ) < 0.4
    cond <- ifelse( other, stats::rnorm( n, 0.7, 0.05 ), stats::rnorm( n, 0.25, 0.03 ) )
    fit <- function( v, kind = "auto" ) fit.sloped.threshold( v, cond, "robust_tail", list( slope.negatives = kind ) )
    background <- stats::rnorm( n, 0.25, 0.03 )
    positive <- stats::runif( n ) < 0.05
    # The background is wider on the cells positive for the other marker.
    wider <- ifelse( positive, stats::rnorm( n, 0.7, 0.04 ), stats::rnorm( n, 0.25, ifelse( other, 0.035, 0.03 ) ) )
    on.positive <- function( fit ) curve.values( fit$knots, seq( 0.6, 0.8, 0.05 ) )
    expect_equal( on.positive( fit( wider ) ), on.positive( fit( wider, "split" ) ), tolerance = 1e-6 )
    expect_gt( curve.values( fit( wider )$knots, 0.7 ), curve.values( fit( wider )$knots, 0.25 ) )
    # Both markers are on the same cells.
    same <- ifelse( other, stats::rnorm( n, 0.7, 0.04 ), background )
    along <- function( v ) least.density.path( v, cond, compute.threshold( v, "robust_tail", list() ) )
    expect_equal( on.positive( fit( same ) ), on.positive( along( same ) ), tolerance = 1e-3 )
    expect_identical( fit( same )$note, "" )
    # The background is narrower there.
    narrower <- stats::rnorm( n, 0.25, ifelse( other, 0.025, 0.03 ) )
    expect_equal( on.positive( fit( narrower ) ), on.positive( along( narrower ) ), tolerance = 1e-3 )
} )

test_that( "each side of the other marker has a cut of its own, joined by a curve", {
    # CD4 and CD8 T cells and a few cells without either. CD4 spreads on the CD8 T cells.
    set.seed( 7 )
    cd4 <- c( stats::rnorm( 10000L, 0.65, 0.03 ), stats::rnorm( 9000L, 0.2, 0.07 ), stats::rnorm( 600L, 0.16, 0.03 ) )
    cd8 <- c( stats::rnorm( 10000L, 0.25, 0.04 ), stats::rnorm( 9000L, 0.72, 0.04 ), stats::rnorm( 600L, 0.25, 0.04 ) )
    fit <- function( ... ) fit.sloped.threshold( cd4, cd8, "mixture", list( slope.negatives = "auto", ... ) )$knots
    knots <- fit()
    straight <- compute.threshold( cd4, "mixture", list() )
    without <- cd8 < 0.5 & cd4 < straight
    expect_equal( curve.values( knots, 0.2 ), threshold.robust.tail( cd4[ without ], ag.defaults$tail.fraction ), tolerance = 0.02 )
    expect_lt( curve.values( knots, 0.2 ), straight - 0.08 )
    expect_equal( curve.values( knots, 0.7 ), curve.values( knots[ , c( 1L, 3L ) ], 0.7 ) )
    expect_true( all( diff( curve.values( knots, seq( 0.25, 0.48, 0.01 ) ) ) > -1e-3 ) )
    # A move up takes the lower part back before it moves the rest.
    moved <- shift.knots( knots, 0.05 )
    expect_equal( curve.values( moved, 0.2 ), curve.values( knots, 0.2 ) + 0.05 )
    expect_equal( curve.values( moved, 0.7 ), curve.values( knots, 0.7 ) )
    lowered <- max( knots[ , 3L ] - knots[ , 2L ] )
    expect_equal( shift.knots( knots, lowered + 0.01 )[ , 2L ], knots[ , 3L ] + 0.01 )
    expect_equal( shift.knots( knots, -0.02 )[ , 2L ], knots[ , 2L ] - 0.02 )
    # Too few cells without either marker.
    expect_equal( ncol( fit( slope.min.events = 5000 ) ), 2L )
} )

test_that( "gates on two markers slope by default, except on scatter and within one side", {
    g <- list( gate.type = "2dsep", gate.marker.x = "CD4", gate.marker.y = "CD8", gate.param = list() )
    expect_identical( sloped.axes( give.slopes( g ) ), c( "x", "y" ) )
    expect_identical( give.slopes( g )$gate.param$slope.negatives, "auto" )
    g$gate.param <- list( within.x = "-", boundary.shape.y = "straight" )
    expect_identical( give.slopes( g ), g )
    b <- list( gate.type = "2dsep", gate.marker.x = "CD27", gate.marker.y = "IgD", gate.param = list() )
    expect_identical( sloped.axes( give.slopes( b ) ), "x" )
    b$gate.marker.y <- "B1-A"
    expect_identical( sloped.axes( give.slopes( b, list( `B1-A` = "IgD" ) ) ), "x" )
    for ( pair in list( c( "CD24", "CD38" ), c( "CD27", "CD21" ) ) ) {
        b$gate.marker.x <- pair[ 1L ]
        b$gate.marker.y <- pair[ 2L ]
        expect_length( sloped.axes( give.slopes( b ) ), 0L )
    }
    g$gate.param <- list()
    g$gate.marker.y <- "SSC-A"
    expect_identical( give.slopes( g ), g )
} )

test_that( "the line beside the negatives stays above them when a few dimmer cells form a peak of their own", {
    set.seed( 1 )
    value <- c( stats::rnorm( 3000L, 0.28, 0.04 ), stats::rnorm( 150L, 0.05, 0.015 ) )
    other <- stats::rnorm( length( value ), 0.3, 0.05 )
    line <- rbind( c( 0, 0.5 ), c( 1, 0.6 ) )
    lowered <- lower.beside.negatives( line, value, other, 0.5, 0.58, 0.01, 100L )
    expect_lt( curve.values( lowered, 0.3 ), 0.5 )
    expect_lt( mean( value > curve.values( lowered, 0.3 ) ), 0.02 )
} )
