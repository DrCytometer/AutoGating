b.cells <- function( n.bright = 60, seed = 1 ) {
    set.seed( seed )
    blob <- function( n, x, y, sx, sy ) cbind( rnorm( n, x, sx ), rnorm( n, y, sy ) )
    x <- rbind( blob( n.bright, 0.72, 0.80, 0.05, 0.05 ), blob( 3000, 0.20, 0.45, 0.06, 0.08 ), blob( 1500, 0.55, 0.38, 0.07, 0.07 ) )
    colnames( x ) <- c( "CD27", "CD38" )
    list( x = x, bright = seq_len( n.bright ) )
}
bright.gates <- function( ... ) list(
    list( gate.name = "bright", gate.type = "2dsep", gate.marker.x = "CD27", gate.marker.y = "CD38", algorithm = "tail",
          gate.param = utils::modifyList( list( outline = "bright", outline.bright = "y",
                                                algorithm.x = "mixture", algorithm.y = "mixture" ), list( ... ) ),
          populations = list( both = list( label = "both", region = "x+y+" ) ) ),
    list( gate.name = "brighter", gate.type = "1dsep", gate.marker.x = "CD38", algorithm = "mixture",
          parent.gate = "bright", parent.popul = "both", gate.param = list(),
          populations = list( top = list( label = "top", region = "above" ) ) ) )

test_that( "a small bright population gets an ellipse, which a further cut on the same marker leaves whole", {
    d <- b.cells()
    r <- run.gating( bright.gates(), d$x )
    o <- r$boundaries$bright$both$outlines
    expect_equal( vapply( o, `[[`, "", "tissue" ), ag.every.tissue )
    expect_lt( max( abs( colMeans( o[[ 1L ]]$boundary ) - c( 0.72, 0.80 ) ) ), 0.03 )
    inside <- r$events$bright$both
    expect_gt( mean( d$bright %in% inside ), 0.9 )
    expect_gt( mean( inside %in% d$bright ), 0.9 )
    expect_setequal( r$events$brighter$top, inside )
} )

test_that( "without a population apart, and with thresholds set by hand, the thresholds hold", {
    d <- b.cells( 0 )
    r <- run.gating( bright.gates(), d$x )
    b <- r$boundaries$bright$both
    expect_null( b$outlines )
    expect_equal( r$events$bright$both, which( d$x[ , 1 ] >= b$threshold.x & d$x[ , 2 ] >= b$threshold.y ) )
    by.hand <- run.gating( bright.gates( fixed.threshold.x = 0.4, fixed.threshold.y = 0.6 ), b.cells()$x )
    expect_null( by.hand$boundaries$bright$both$outlines )
} )

test_that( "the ellipse holds for every tissue, in a saved model and in a sample with few cells", {
    d <- b.cells()
    trained <- run.gating( bright.gates(), d$x )
    file <- tempfile( fileext = ".agmodel" )
    suppressMessages( write.agmodel( new.agmodel( bright.gates(), trained$boundaries ), file ) )
    model <- suppressMessages( read.agmodel( file ) )
    for ( t in list( "Blood", "Spleen", "", NULL ) )
        expect_equal( run.gating( model$gate.definitions, d$x, reference = model$trained.boundaries, tissue = t )$events, trained$events )
    few <- d$x[ c( 1:4, 61:2000, 3061:4000 ), ]
    again <- run.gating( bright.gates(), few, reference = trained$boundaries, default.mode = "recalculate" )
    expect_equal( again$boundaries$bright$both$outlines, trained$boundaries$bright$both$outlines )
    drawn <- gate.annotations( bright.gates()[[ 1L ]], trained$boundaries$bright, c( "CD27", "CD38" ), c( 0, 1 ), c( 0, 1 ), "Blood" )
    expect_equal( unique( drawn$paths$group ), "outline all" )
    expect_equal( nrow( drawn$lines ), 0L )
} )

test_that( "an outline for all tissues leaves those with their own to them", {
    square <- function( lo, hi ) cbind( c( lo, hi, hi, lo ), c( lo, lo, hi, hi ) )
    b <- list( p = list( outlines = list( list( tissue = "Skin", boundary = square( 0, 0.5 ) ), list( tissue = "all", boundary = square( 0.5, 1 ) ) ) ) )
    x <- c( 0.2, 0.7, 0.2, 0.7 )
    expect_equal( outline.masks( list( p = rep( TRUE, 4 ) ), b, x, x, c( "Skin", "Skin", "", "Lung" ) )$p, c( TRUE, FALSE, FALSE, TRUE ) )
} )

test_that( "the plan of a human panel asks for the ellipse of plasmablasts", {
    map <- list( a = "CD45", b = "CD3", c = "CD19", d = "CD38", e = "CD27" )
    m <- suppressMessages( build.gating.model( plan.populations( c( "T cell", "B cell", "Plasmablast" ), map ), map ) )
    asked <- Filter( function( g ) identical( g$gate.param$outline, "bright" ), m$gate.definitions )
    expect_length( asked, 1L )
    g <- asked[[ 1L ]]
    expect_equal( map[[ g[[ paste0( "gate.marker.", g$gate.param$outline.bright ) ]] ]], "CD38" )
} )

test_that( "cells that run on past the lower edge are no population apart, for either order of the markers", {
    d <- b.cells( 200 )
    set.seed( 3 )
    smear <- cbind( CD27 = rnorm( 800, 0.68, 0.06 ), CD38 = runif( 800, 0.35, 0.72 ) )
    edge <- function( x, bright ) outline.edge.density( x, c( 0.72, 0.80 )[ if ( bright == 2L ) 1:2 else 2:1 ], diag( 0.05^2, 2 ), bright )
    expect_lt( edge( d$x, 2L ), 0.5 )
    expect_gt( edge( rbind( d$x[ 201:4700, ], smear, cbind( 0.72, seq( 0.6, 0.79, 0.01 ) ) ), 2L ), 1 )
    expect_equal( edge( d$x[ , 2:1 ], 1L ), edge( d$x, 2L ) )
    old <- ag.bright.outline
    start <- seq_len( nrow( d$x ) ) %in% d$bright
    expect_false( is.null( outline.bright.population( d$x, start, old ) ) )
    expect_null( outline.bright.population( d$x, start, utils::modifyList( old, list( edge = 0 ) ) ) )
} )

test_that( "a sample gets no ellipse of its own where the data set has none", {
    d <- b.cells()
    trained <- run.gating( bright.gates(), d$x )$boundaries
    trained$bright$both$outlines <- NULL
    again <- run.gating( bright.gates(), d$x, reference = trained, default.mode = "recalculate" )
    expect_null( again$boundaries$bright$both$outlines )
} )

test_that( "backgating draws the ellipse last, so that it moves no threshold", {
    d <- b.cells()
    checked <- function( gates ) backgate( new.agmodel( gates, list() ), d$x )
    with <- checked( bright.gates() )
    without <- checked( bright.gates( outline = "none" ) )
    expect_gt( nrow( with$moves ), 0L )
    expect_equal( with$moves, without$moves )
    at <- function( b ) b$result$boundaries$bright$both[ c( "threshold.x", "threshold.y" ) ]
    expect_equal( at( with ), at( without ) )

    alone <- checked( bright.gates()[ 1L ] )
    expect_length( alone$result$boundaries$bright$both$outlines, 1L )
    expect_equal( alone$model$gate.definitions[[ 1L ]]$gate.param$outline, "bright" )
} )
