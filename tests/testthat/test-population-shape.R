scale <- list( id = 1L, scale.t = 4194304, logicle.w = 0.8, logicle.m = 4.5, logicle.a = 0 )
zero <- make.transform( scale )$forward( 0 )
sides <- list( pos = list( region = "above" ), neg = list( region = "below" ) )
gate <- function( name, channel, algorithm, parent = NULL, param = list( expected.x = algorithm ) )
    list( gate.name = name, gate.type = "1dsep", gate.marker.x = channel, parent.gate = parent,
          parent.popul = if ( !is.null( parent ) ) "pos", populations = sides, algorithm = algorithm, gate.param = param )
threshold.of <- function( res, name ) res$boundaries[[ name ]][[ 1L ]]$threshold.x

# 60% of the cells are viable and half of those are T cells. "rare" is on 0.1% of
# the T cells, "both" on 40%, "most" on 99% of them and no other cell.
make.cells <- function( n = 20000L ) {
    set.seed( 3 )
    viable <- stats::runif( n ) < 0.6
    t.cell <- viable & stats::runif( n ) < 0.5
    stain <- function( share ) stats::rnorm( n, ifelse( stats::runif( n ) < share, zero + 0.35, zero ), 0.045 )
    cbind( Live = stain( viable ), CD3 = stain( t.cell ), rare = stain( 0.001 * t.cell ),
           both = stain( 0.4 * t.cell ), most = stain( 0.99 * t.cell ) )
}
train <- function( defs, data ) train.boundaries( defs, data,
    transforms = stats::setNames( rep( list( scale ), ncol( data ) ), colnames( data ) ) )
above <- list( gate( "viable", "Live", "mixture", param = list() ), gate( "t", "CD3", "mixture", "viable", list() ) )

test_that( "the shape of a population is read from its cells", {
    set.seed( 1 )
    negative <- stats::rnorm( 5000, 0.25, 0.04 )
    mixed <- c( negative, stats::rnorm( 500, 0.6, 0.05 ) )
    positive <- stats::rnorm( 5000, 0.6, 0.05 )
    expect_equal( population.shape( negative, negative )$shape, "negative" )
    expect_equal( population.shape( mixed, negative )$shape, "two" )
    expect_equal( population.shape( positive, negative )$shape, "positive" )
    # All dim, and a few bright: which of the two is wanted depends on the marker.
    expect_equal( population.shape( c( positive, stats::rnorm( 500, 0.9, 0.02 ) ), negative )$shape, "unclear" )
    # Without negatives in the anchor, only zero shows that the cells are positive.
    expect_equal( population.shape( positive, positive )$shape, "negative" )
    found <- population.shape( positive, positive, zero = 0.25, usual.spread = 0.04 )
    expect_equal( found$shape, "positive" )
    expect_gt( mean( positive > found$threshold ), 0.95 )
    expect_lt( mean( negative > found$threshold ), 0.001 )
    expect_equal( population.shape( negative + 0.1, negative + 0.1, zero = 0.25, usual.spread = 0.04 )$shape, "unclear" )
} )

test_that( "the mirrored share counts the negatives above a cut", {
    x <- c( -3:3, 5, 6 )
    expect_equal( mirrored.share( x, 0, 2.5 ), 1 / 3 )
    expect_equal( mirrored.share( x, 0, -1 ), 1 )
} )

test_that( "a threshold method that does not fit the cells is replaced", {
    data <- make.cells()
    res <- train( c( above, list( gate( "rare", "rare", "mixture", "t" ), gate( "both", "both", "positive_tail", "t" ),
                                  gate( "most", "most", "blend", "t" ) ) ), data )
    expect_match( res$status$rare$message, "nearly all cells are negative" )
    expect_match( res$status$both$message, "a positive and a negative part" )
    expect_match( res$status$most$message, "most cells are positive" )
    share <- function( name ) length( res$events[[ name ]]$pos ) / length( res$parent.events[[ name ]] )
    expect_lt( share( "rare" ), 0.005 )
    expect_equal( share( "both" ), 0.4, tolerance = 0.05 )
    expect_equal( share( "most" ), 0.99, tolerance = 0.01 )
} )

test_that( "choices from the expected expression are marked, except for the viability dye", {
    defs <- list( gate( "viable", "Live", "blend", param = list() ), gate( "t", "CD3", "blend", "viable", list() ) )
    marked <- function( k ) recommend.algorithm( defs[[ k ]], defs, list( Live = "Viability", CD3 = "CD3" ) )$gate.def
    expect_null( marked( 1L )$gate.param$expected.x )
    expect_equal( marked( 2L )$gate.param$expected.x, marked( 2L )$algorithm )
} )

test_that( "methods that fit, and those set by hand, are kept", {
    data <- make.cells()
    own <- function( param ) list( gate( "both", "both", "mixture", "t", param ), gate( "rare", "rare", "robust_tail", "t", param ) )
    marked <- train( c( above, lapply( own( list() ), function( g ) { g$gate.param$expected.x <- g$algorithm; g } ) ), data )
    plain <- train( c( above, own( list() ) ), data )
    expect_null( marked$status$both$shape )
    expect_equal( threshold.of( marked, "both" ), threshold.of( plain, "both" ) )
    expect_equal( threshold.of( marked, "rare" ), threshold.of( plain, "rare" ) )
    # Two clear populations, with the tail closer to the negatives than the blend.
    tail <- train( c( above, list( gate( "both", "both", "robust_tail", "t" ) ) ), data )
    expect_null( tail$status$both$shape )
    # The user chose a mixture where a blend was expected, or set the threshold.
    by.hand <- train( c( above, list( gate( "rare", "rare", "mixture", "t", list( expected.x = "blend" ) ) ) ), data )
    expect_null( by.hand$status$rare$shape )
    fixed <- train( c( above, list( gate( "rare", "rare", "mixture", "t", list( expected.x = "mixture", fixed.threshold.x = 0.7 ) ) ) ), data )
    expect_equal( threshold.of( fixed, "rare" ), 0.7 )
} )

test_that( "the shape is read from the population that a threshold is taken from", {
    data <- make.cells()
    first <- gate( "both", "both", "blend", "t" )
    few <- gate( "few", "most", "blend", "both" )
    of <- function( source ) list( replicate.x = list( population = source, algorithm = "mixture" ), expected.x = "mixture" )
    from.t <- train( c( above, list( first, few, gate( "taken", "rare", "replicate", "few", of( "t/pos" ) ), gate( "rare", "rare", "mixture", "t" ) ) ), data )
    expect_match( from.t$status$taken$shape, "nearly all cells are negative.*read on t/pos" )
    expect_equal( threshold.of( from.t, "taken" ), threshold.of( from.t, "rare" ) )
    param <- of( "t/pos" )
    param$expected.x <- NULL
    by.hand <- train( c( above, list( first, few, gate( "taken", "rare", "replicate", "few", param ) ) ), data )
    expect_null( by.hand$status$taken$shape )
} )

test_that( "a population hidden by cells that the gate leaves out is seen", {
    set.seed( 4 )
    n <- 20000L
    # 70% of the cells are DR+ with a wide spread of the marker; 5% of the DR-
    # cells are dimly positive for it.
    dr <- stats::runif( n ) < 0.7
    dim <- !dr & stats::runif( n ) < 0.05
    data <- cbind( marker = stats::rnorm( n, zero + 0.14 * dim, ifelse( dr, 0.07, 0.04 ) ),
                   DR = stats::rnorm( n, zero + 0.4 * dr, 0.045 ) )
    pair <- function( ... ) list( gate.type = "2dsep", gate.marker.x = "marker", gate.marker.y = "DR",
        populations = lapply( c( ... ), function( r ) list( region = r ) ) )
    kept <- cells.on.kept.side( pair( "x+y-" ), "x", data, seq_len( n ) )
    expect_gt( mean( !dr[ kept ] ), 0.99 )
    expect_setequal( c( kept, cells.on.kept.side( pair( "x+y+|x-y+" ), "x", data, seq_len( n ) ) ), seq_len( n ) )
    expect_length( cells.on.kept.side( pair( "x+y-", "x+y+" ), "x", data, seq_len( n ) ), n )
    shape <- function( events ) population.shape( data[ events, "marker" ], data[ , "marker" ] )
    expect_gt( shape( seq_len( n ) )$mirrored.edge, ag.shape$mirrored )
    expect_lt( shape( kept )$mirrored.edge, ag.shape$mirrored )

    two <- function( region ) list( gate.name = "pair", gate.type = "2dsep", gate.marker.x = "marker", gate.marker.y = "DR",
        parent.gate = "all", parent.popul = "pos", populations = list( pos = list( region = region ) ), algorithm = "blend",
        gate.param = list( algorithm.x = "blend", expected.x = "blend", algorithm.y = "mixture",
                           boundary.shape.x = "straight", boundary.shape.y = "straight" ) )
    data <- cbind( data, all = stats::rnorm( n, zero + 0.35, 0.045 ) )
    first <- gate( "all", "all", "mixture", param = list( fixed.threshold.x = zero ) )
    expect_null( train( list( first, two( "x+y-" ) ), data )$status$pair$shape )
    expect_match( train( list( first, two( "x+y-|x+y+" ) ), data )$status$pair$message, "nearly all cells are negative" )
} )

# B cells with a CD27+ group at `positive`, and as many natural killer cells, whose
# CD27 threshold lies near 0.7.
two.populations <- function( positive = 0.6, share = 0.4, n = 6000L ) {
    set.seed( 3 )
    own <- stats::rnorm( n, ifelse( stats::runif( n ) < share, positive, 0.25 ), 0.05 )
    nk <- stats::rnorm( n, ifelse( stats::runif( n ) < 0.5, 0.55, 0.85 ), 0.04 )
    cbind( CD27 = c( own, nk ), L = rep( c( 0.8, 0.2 ), each = n ) )
}
memory <- function( data, ... ) {
    borrowing <- list( replicate.x = list( population = "lineage/neg", algorithm = "kde_min" ), ... )
    train.boundaries( list( gate( "lineage", "L", "mixture", param = list() ),
                            gate( "memory", "CD27", "replicate", "lineage", borrowing ) ), data )
}

test_that( "a borrowed threshold above the positive cells is not used", {
    data <- two.populations()
    expect_equal( threshold.of( memory( data ), "memory" ), 0.7, tolerance = 0.05 )
    checked <- memory( data, borrowed.x = "kde_min" )
    expect_equal( threshold.of( checked, "memory" ), 0.43, tolerance = 0.1 )
    expect_match( checked$status$memory$message, "beyond the positive cells" )
    # With another algorithm chosen by hand, it is not compared.
    expect_equal( threshold.of( memory( data, borrowed.x = "mixture" ), "memory" ), threshold.of( memory( data ), "memory" ) )
} )

test_that( "a borrowed threshold stays without a group of cells below it", {
    for ( data in list( two.populations( positive = 0.85 ), two.populations( share = 0 ), two.populations( share = 0.01 ) ) )
        expect_equal( threshold.of( memory( data, borrowed.x = "kde_min" ), "memory" ), threshold.of( memory( data ), "memory" ) )
} )

test_that( "the few brightest cells are cut at the dip below them", {
    set.seed( 4 )
    dim <- stats::rnorm( 6000, 0.35, 0.1 )
    all <- c( dim, stats::rnorm( 200, 0.8, 0.03 ) )
    cut <- function( x, ... ) threshold.of( train.boundaries( list( gate( "top", "A", "mixture", param = list() ),
        gate( "bright", "M", "robust_tail", "top", list( ... ) ) ),
        cbind( A = c( rep( 0.8, length( x ) ), rep( 0.2, 2000 ) ) + stats::rnorm( length( x ) + 2000, 0, 0.01 ), M = c( x, rep( 0.1, 2000 ) ) ) ), "bright" )
    found <- cut( all, bright.group.x = "robust_tail" )
    expect_gt( found, 0.65 )
    expect_lt( found, 0.76 )
    expect_equal( cut( dim, bright.group.x = "robust_tail" ), cut( dim ), tolerance = 1e-3 )
} )


test_that( "a group too rare to show in the density of all cells is cut at the dip below it", {
    set.seed( 1 )
    x <- c( stats::rnorm( 1e5, 0.18, 0.025 ), stats::rexp( 300, 30 ) + 0.26, stats::rnorm( 60, 0.65, 0.05 ) )
    expect_true( is.na( dip.above.peak( x, negative.peak( x ) ) ) )
    dip <- dip.beyond.edge( x )
    expect_gt( dip, 0.35 )
    expect_lt( dip, 0.60 )
    expect_true( is.na( dip.beyond.edge( x[ seq_len( 1e5 ) ] ) ) )

    data <- cbind( CD3 = c( stats::rnorm( length( x ), 0.7, 0.03 ), stats::rnorm( 2000, 0.1, 0.03 ) ), Va24 = c( x, stats::rnorm( 2000, 0.18, 0.025 ) ) )
    gate <- function( name, marker, label, ... )
        list( gate.name = name, gate.type = "1dsep", gate.marker.x = marker, populations = stats::setNames( list( list( label = label, region = "above" ) ), label ), ... )
    cut <- function( gp )
        run.gating( list( gate( "T cell", "CD3", "T cell", algorithm = "mixture" ),
                          gate( "iNKT", "Va24", "iNKT", algorithm = "robust_tail", parent.gate = "T cell", parent.popul = "T cell", gate.param = gp ) ),
                    data )$boundaries$iNKT[[ 1 ]]$threshold.x
    expect_gt( cut( list( rare.group.x = "robust_tail" ) ), 0.35 )
    expect_lt( cut( list() ), 0.30 )
} )

test_that( "a gate for both sides keeps its mixture where the cells have more background than the anchor", {
    set.seed( 4 )
    n <- 20000L
    cd4 <- stats::runif( n ) < 0.3
    treg <- cd4 & stats::runif( n ) < 0.15
    data <- cbind( Live = stats::rnorm( n, zero + 0.35, 0.045 ), CD3 = stats::rnorm( n, zero + 0.35 * cd4, 0.045 ),
                   FOXP3 = stats::rnorm( n, zero + 0.25 * cd4 + 0.1 * treg, 0.035 ) )
    both <- gate( "treg", "FOXP3", "mixture", "t" )
    one <- both
    one$populations <- sides[ "pos" ]
    res <- train( c( above, list( both ) ), data )
    expect_no_match( res$status$treg$message %||% "", "most cells are positive" )
    expect_gt( threshold.of( res, "treg" ), zero + 0.28 )
    expect_match( train( c( above, list( one ) ), data )$status$treg$message, "most cells are positive" )
} )
