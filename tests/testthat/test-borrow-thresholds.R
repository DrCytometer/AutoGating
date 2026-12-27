# 30,000 cells: 2% are "rare" on A, half of those "rarer" on B. C has one
# population of negatives with 10% positives, the same in every cell type.
make.rare <- function( n = 30000L, rare = 0.02 ) {
    set.seed( 1 )
    a <- stats::runif( n ) < rare
    b <- stats::runif( n ) < 0.5
    cbind( A = stats::rnorm( n, ifelse( a, 0.8, 0.2 ), 0.03 ),
           B = stats::rnorm( n, ifelse( b, 0.8, 0.2 ), 0.03 ),
           C = stats::rnorm( n, ifelse( stats::runif( n ) < 0.1, 0.8, 0.25 ), 0.05 ) )
}
sides <- list( neg = list( region = "below" ), pos = list( region = "above" ) )
one <- function( name, channel, algorithm, parent = NULL, popul = NULL, param = list() )
    list( gate.name = name, gate.type = "1dsep", gate.marker.x = channel, parent.gate = parent,
          parent.popul = popul, populations = sides, algorithm = algorithm, gate.param = param )
hierarchy <- list( one( "b", "B", "mixture" ), one( "a", "A", "mixture", "b", "pos" ),
                   one( "c", "C", "tail", "a", "pos" ), one( "c.neg", "C", "tail", "a", "neg" ) )
threshold.of <- function( res, gate ) res$boundaries[[ gate ]][[ 1L ]]$threshold.x

test_that( "a tail threshold of a rare population is calculated on the nearest large population", {
    data <- make.rare()
    own <- train.boundaries( hierarchy, data )
    res <- train.boundaries( hierarchy, data, borrow.below = 1000L )
    expect_lt( length( own$parent.events$c ), 1000L )
    expect_equal( res$status$c$borrowed$population, "b/pos" )
    expect_match( res$status$c$message, "tail threshold calculated on b/pos" )
    expect_true( is.na( res$status$c$flag ) )
    on.source <- train.boundaries( c( hierarchy[ 1:2 ], list( one( "c", "C", "replicate", "a", "pos",
        list( replicate.x = list( population = "b/pos", algorithm = "tail" ) ) ) ) ), data )
    expect_equal( threshold.of( res, "c" ), threshold.of( on.source, "c" ) )
    expect_false( isTRUE( all.equal( threshold.of( res, "c" ), threshold.of( own, "c" ) ) ) )
    # Large parents and other algorithms keep their own events.
    expect_null( res$status$c.neg$borrowed )
    expect_equal( threshold.of( res, "c.neg" ), threshold.of( own, "c.neg" ) )
    expect_equal( threshold.of( res, "a" ), threshold.of( own, "a" ) )
} )

test_that( "without a large population above, the gate is trained on its own events and flagged", {
    data <- make.rare( 6000L, 0.1 )
    own <- train.boundaries( hierarchy, data )
    res <- train.boundaries( hierarchy, data, borrow.below = 1000L )
    expect_equal( res$status$c$flag, "few events" )
    expect_equal( threshold.of( res, "c" ), threshold.of( own, "c" ) )
} )

test_that( "only the tail axes of a 2dsep gate are borrowed, and settings are kept", {
    data <- make.rare()
    quad <- list( gate.name = "q", gate.type = "2dsep", gate.marker.x = "A", gate.marker.y = "C",
                  parent.gate = "a", parent.popul = "pos", algorithm = "mixture",
                  populations = list( dn = list( region = "x-y-" ) ),
                  gate.param = list( algorithm.y = "tail", tail.fraction.y = 0.01 ) )
    by.name <- gates.by.name( c( hierarchy, list( quad ) ) )
    b <- borrow.thresholds( quad, by.name, 300L, function( g, p ) if ( g == "b" ) 15000L else 300L, 1000L )
    expect_equal( b$axes, "y" )
    expect_equal( b$gate.def$algorithm, "mixture" )
    expect_equal( b$gate.def$gate.param$algorithm.y, "replicate" )
    expect_equal( b$gate.def$gate.param$tail.fraction.y, 0.01 )
    expect_length( borrow.thresholds( quad, by.name, 1000L, function( g, p ) 15000L, 1000L )$axes, 0L )
    fixed <- one( "f", "C", "tail", "a", "pos", list( fixed.threshold.x = 0.5 ) )
    expect_length( borrow.thresholds( fixed, by.name, 300L, function( g, p ) 15000L, 1000L )$axes, 0L )
} )

test_that( "the donor test uses the borrowed population, also after the model file", {
    data <- make.rare()
    ts <- list( data = data, donor = rep( paste0( "d", 1:6 ), length.out = nrow( data ) ), seed = 1L,
                samples = paste0( "d", 1:6 ), events.per.sample = 0L, rows = seq_len( nrow( data ) ), per.sample = list() )
    model <- record.training( new.agmodel( hierarchy ), train.boundaries( hierarchy, data, borrow.below = 1000L ), ts )
    s <- gate.stability( model, ts )
    expect_equal( s$calculated.on[ s$gate == "c" ], "b/pos" )
    path <- tempfile( fileext = ".agmodel" )
    write.agmodel( model, path )
    back <- read.agmodel( path )
    expect_equal( back$gate.definitions[[ 3L ]]$algorithm, "tail" )
    expect_equal( gate.stability( back, ts )$calculated.on, s$calculated.on )
} )

test_that( "gates below a flagged gate, or using its threshold, are flagged", {
    copy <- one( "copy", "C", "replicate", "b", "neg", list( replicate.x = list( gate = "c" ) ) )
    twin <- list( gate.name = "twin", gate.type = "replicate", origin.gate = "c", parent.gate = "b", parent.popul = "neg" )
    gates <- c( hierarchy, list( one( "d", "B", "mixture", "c", "pos" ), copy, twin ) )
    model <- new.agmodel( gates )
    status <- function( flag = NA_character_ ) list( source = "trained", drift = NA_real_, flag = flag, message = "" )
    model$training.summary <- list( gate_status = list( b = status(), a = status(), c = status( "unstable" ), c.neg = status(),
                                                        d = status(), copy = status(), twin = status() ) )
    expect_message( model <- flag.dependents( model ), "2 gate" )
    flags <- vapply( model$training.summary$gate_status, `[[`, "", "flag" )
    expect_equal( flags, c( b = NA, a = NA, c = "unstable", c.neg = NA, d = "upstream", copy = "upstream", twin = NA ) )
    expect_match( model$training.summary$gate_status$d$message, "depends on gate 'c', flagged unstable" )
} )

test_that( "a robust_tail threshold is calculated above when most of the parent is positive", {
    set.seed( 1 )
    n <- 40000L
    memory <- stats::runif( n ) < 0.3
    positive <- stats::runif( n ) < ifelse( memory, 0.85, 0.02 )
    data <- cbind( B = stats::rnorm( n, ifelse( memory, 0.8, 0.2 ), 0.03 ), C = stats::rnorm( n, ifelse( positive, 0.5, 0.25 ), ifelse( positive, 0.15, 0.08 ) ) )
    gates <- list( one( "all", "B", "otsu", param = list( fixed.threshold.x = -1 ) ), one( "b", "B", "mixture", "all", "pos" ),
                   one( "c", "C", "robust_tail", "b", "pos" ), one( "d", "C", "robust_tail", "b", "neg" ) )
    own <- train.boundaries( gates, data )
    res <- train.boundaries( gates, data, borrow.below = 1000L )
    expect_gt( threshold.of( own, "c" ), 0.7 )
    expect_lt( threshold.of( res, "c" ), 0.65 )
    expect_match( res$status$c$message, "most of the parent's cells are positive" )
    expect_true( is.na( res$status$c$flag ) )
    expect_null( res$status$d$borrowed )
    # Brighter as a whole, without cells at the lower peak: its own threshold.
    data[ , "C" ] <- stats::rnorm( n, ifelse( memory, 0.45, 0.25 ), 0.03 )
    expect_null( train.boundaries( gates, data, borrow.below = 1000L )$status$c$borrowed )
} )
