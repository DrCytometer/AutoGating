test_that( "the logicle width ignores samples whose negatives are outliers", {
    set.seed( 3 )
    real <- lapply( 1:3, function( i ) stats::rnorm( 5000, 1000, 800 ) )
    bright <- lapply( 1:3, function( i ) c( stats::rnorm( 10000, 50000, 5000 ), stats::rnorm( 30, -80000, 40000 ) ) )
    expect_equal( parks.moore.w( c( real, bright ), 262144, 4.5 ), parks.moore.w( real, 262144, 4.5 ) )
    expect_null( parks.moore.w( bright, 262144, 4.5 ) )
    expect_null( parks.moore.w( stats::runif( 3000, 10, 1e5 ), 262144, 4.5 ) )
} )

test_that( "the negative reference is the median of the samples' own estimates", {
    set.seed( 4 )
    samples <- list( stats::rnorm( 4000, 0, 100 ), stats::rnorm( 4000, 0, 1000 ), stats::rnorm( 4000, 0, 10000 ) )
    own <- vapply( samples, function( a ) stats::quantile( a[ a < 0 ], 0.05, names = FALSE ), numeric( 1 ) )
    expect_equal( negative.reference( samples ), stats::median( own ) )
    few <- lapply( 1:3, function( i ) c( stats::rnorm( 2000, 30000, 3000 ), -seq( 100, 2000, length.out = 30 ) ) )
    expect_equal( negative.reference( few ),
                  stats::quantile( unlist( lapply( few, function( a ) a[ a < 0 ] ) ), 0.05, names = FALSE ) )
} )

test_that( "dead cells far below zero hardly change the robust width", {
    set.seed( 5 )
    live <- lapply( 1:3, function( i ) c( stats::rnorm( 6000, 50, 100 ), stats::rnorm( 3000, 8000, 2000 ) ) )
    dead <- lapply( live, function( a ) c( a, stats::rnorm( 1500, -45000, 8000 ) ) )
    clean <- robust.reference( live )$r
    expect_equal( clean, 166, tolerance = 0.15 )      # 5th percentile of the live events below zero
    expect_lt( abs( log10( robust.reference( dead )$r / clean ) ) / 2, 0.15 )
    expect_gt( parks.moore.w( dead, 262144, 4.5 ), parks.moore.w( live, 262144, 4.5 ) + 1 )
} )

test_that( "a matched axis puts zero at the same place whatever the top and noise", {
    for ( top in c( 262144, 4194304 ) ) for ( r in c( 60, 2000 ) ) {
        p <- reference.to.logicle( r, list( id = 1L, scale.t = top, logicle.w = 0.5, logicle.m = 4.5, logicle.a = 0 ), 2, 0.2 )
        expect_equal( make.transform( p )$forward( c( 0, top ) ), c( 0.2, 1 ), tolerance = 1e-6 )
    }
} )

# Two samples of live cells, dead cells and debris; the last two throw CD4 far
# below zero.
scaling.setup <- function() {
    one <- function( live = 6000, dead = 1500, debris = 1500 ) rbind(
        cbind( stats::rnorm( live, 120e3, 12e3 ), stats::rnorm( live, 60e3, 8e3 ), stats::rnorm( live, 0, 400 ),
               ifelse( stats::runif( live ) < 0.3, stats::rnorm( live, 3e4, 5e3 ), stats::rnorm( live, 0, 500 ) ) ),
        cbind( stats::rnorm( dead, 110e3, 15e3 ), stats::rnorm( dead, 65e3, 9e3 ), stats::rnorm( dead, 1e5, 2e4 ),
               stats::rnorm( dead, -6e4, 1e4 ) ),
        cbind( stats::rnorm( debris, 12e3, 4e3 ), stats::rnorm( debris, 9e3, 3e3 ), stats::rnorm( debris, 0, 400 ),
               stats::rnorm( debris, -3e4, 1e4 ) ) )
    raw <- seeded.call( 7L, function() rbind( one(), one() ) )
    colnames( raw ) <- channels <- c( "FSC-A", "SSC-A", "Viability", "CD4" )
    linear <- list( id = 0L, scale.t = 262144, linear.a = 0 )
    logicle <- list( id = 1L, scale.t = 4194304, logicle.w = 0.5, logicle.m = 4.5, logicle.a = 0 )
    params <- list( `FSC-A` = linear, `SSC-A` = linear, Viability = logicle, CD4 = logicle )
    tr <- lapply( params, make.transform )
    for ( ch in channels ) raw[ , ch ] <- tr[[ ch ]]$forward( raw[ , ch ] )
    list( fcs.expr.data = raw, fcs.event.sample = factor( rep( c( "a", "b" ), each = 9000 ) ), fcs.event.n = 18000L,
          fcs.sample = c( "a", "b" ), fcs.sample.filename = c( "a.fcs", "b.fcs" ),
          fcs.channel.map = stats::setNames( nm = channels ),
          ap = list( transform.params = params, transform = lapply( tr, `[[`, "forward" ), transform.inv = lapply( tr, `[[`, "inverse" ),
                     events.per.sample = 5000L, seed = 1L ) )
}
width.of <- function( fs, ch ) fs$ap$transform.params[[ ch ]]$logicle.w

test_that( "scales are fitted on the viable cells, after the scatter and viability gates", {
    fs <- scaling.setup()
    live <- rep( rep( c( TRUE, FALSE ), c( 6000, 3000 ) ), 2L )
    expect_message( gated <- auto.transform( fs ), "Viable cells.*Viability on the cells before" )
    clean <- auto.transform( fs, events = live )
    expect_equal( width.of( gated, "CD4" ), width.of( clean, "CD4" ), tolerance = 0.05 )
    expect_equal( width.of( gated, "Viability" ), width.of( clean, "Viability" ), tolerance = 0.05 )
    expect_gt( width.of( auto.transform( fs, events = TRUE ), "CD4" ), width.of( gated, "CD4" ) + 0.7 )
    expect_error( auto.transform( fs, events = live, model = list() ), "either" )
} )

test_that( "a model's own gates can be used, whatever population is marked as the anchor", {
    fs <- scaling.setup()
    gate <- function( name, type, x, y, parent, region, algorithm )
        list( gate.name = name, gate.number = 1L, gate.type = type, gate.marker.x = x, gate.marker.y = y, parent.gate = parent, parent.popul = parent,
              algorithm = algorithm, gate.param = list(), populations = stats::setNames( list( list( label = name, region = region ) ), name ) )
    defs <- list( gate( "Cells", "free", "FSC-A", "SSC-A", NULL, "inside", "cells" ),
                  gate( "Alive", "1dsep", "Viability", NULL, "Cells", "below", "mixture" ),
                  gate( "CD4 T", "1dsep", "CD4", NULL, "Alive", "above", "mixture" ) )
    defs[[ 3L ]]$populations[[ 1L ]]$anchor <- TRUE
    model <- new.agmodel( defs )
    expect_message( gated <- auto.transform( fs, model = model ), "fitted on Alive" )
    expect_equal( width.of( gated, "CD4" ), width.of( auto.transform( fs ), "CD4" ), tolerance = 0.05 )
    trained <- suppressMessages( define.gates( c( fs, list( fcs.sample.gate.calc = c( "a", "b" ) ) ), fs$ap, model ) )
    expect_equal( width.of( auto.transform( fs, model = trained ), "CD4" ), width.of( gated, "CD4" ), tolerance = 0.05 )
} )

test_that( "without scatter channels every event is used, and it says so", {
    fs <- scaling.setup()
    fs$fcs.expr.data <- fs$fcs.expr.data[ , "CD4", drop = FALSE ]
    fs$fcs.channel.map <- c( CD4 = "CD4" )
    expect_message( all <- auto.transform( fs ), "all events" )
    expect_equal( width.of( all, "CD4" ), width.of( auto.transform( scaling.setup(), events = TRUE ), "CD4" ), tolerance = 0.05 )
} )
