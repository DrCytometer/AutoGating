tilted <- function( n, x, y, sx = 0.036, sy = 0.033, r = 0.62 ) {
    u <- rnorm( n )
    cbind( CD11b = x + sx * u, CD45 = y + sy * ( r * u + sqrt( 1 - r^2 ) * rnorm( n ) ) )
}
outline.gate <- function( ... ) list( gate.name = "dim", gate.type = "2dsep", gate.marker.x = "CD11b", gate.marker.y = "CD45",
    algorithm = "tail", gate.param = utils::modifyList( list( fixed.threshold.x = 0.5, algorithm.y = "mixture", mixture.cut.y = "separate",
                                                             within.y = "+", outline = "ellipse" ), list( ... ) ),
    populations = list( dim = list( label = "dim", region = "x+y-" ) ) )
two.tissues <- function() {
    set.seed( 1 )
    x <- rbind( tilted( 600, 0.69, 0.46 ), tilted( 600, 0.75, 0.70 ), tilted( 800, 0.25, 0.68 ),
                tilted( 400, 0.65, 0.41 ), tilted( 600, 0.75, 0.66 ), tilted( 800, 0.25, 0.64 ),
                cbind( runif( 1500, 0.5, 0.85 ), rnorm( 1500, 0.6, 0.06 ) ) )
    list( x = x, tissue = rep( c( "Brain", "Skin", "Spleen" ), c( 2000, 1800, 1500 ) ), low = c( 1:600, 2001:2400 ) )
}

test_that( "each tissue has its own ellipse, and none where the dim cells are no population", {
    d <- two.tissues()
    r <- run.gating( list( outline.gate() ), d$x, tissue = d$tissue )
    o <- r$boundaries$dim$dim$outlines
    expect_setequal( vapply( o, `[[`, "", "tissue" ), c( "Brain", "Skin" ) )
    centre <- vapply( o, function( e ) colMeans( e$boundary ), numeric( 2 ) )
    expect_lt( max( abs( centre - cbind( c( 0.69, 0.46 ), c( 0.65, 0.41 ) ) ) ), 0.01 )
    inside <- r$events$dim$dim
    expect_equal( mean( d$low %in% inside ), ag.outline$width, tolerance = 0.02 )
    expect_lt( mean( !( inside[ d$tissue[ inside ] != "Spleen" ] %in% d$low ) ), 0.01 )
    spleen <- which( d$tissue == "Spleen" )
    b <- r$boundaries$dim$dim
    expect_equal( intersect( inside, spleen ), spleen[ d$x[ spleen, 1 ] >= b$threshold.x & d$x[ spleen, 2 ] < b$threshold.y ] )
} )

test_that( "the width of the ellipse is one setting", {
    d <- two.tissues()
    n <- function( ... ) length( intersect( run.gating( list( outline.gate( ... ) ), d$x, tissue = d$tissue )$events$dim$dim, d$low ) )
    expect_equal( n( outline.width = 0.8 ) / length( d$low ), 0.8, tolerance = 0.04 )
    expect_gt( n( outline.width = 0.99 ), n() )
} )

test_that( "thresholds set by hand, blood and gates without outline keep the thresholds", {
    d <- two.tissues()
    outlines <- function( gate, tissue = d$tissue ) run.gating( list( gate ), d$x, tissue = tissue )$boundaries$dim$dim$outlines
    expect_null( outlines( outline.gate( fixed.threshold.y = 0.56 ) ) )
    expect_null( outlines( outline.gate( outline = "none" ) ) )
    expect_null( outlines( outline.gate(), rep( "Blood", nrow( d$x ) ) ) )
} )

test_that( "an ellipse is applied to samples of its tissue only, also from a saved model", {
    d <- two.tissues()
    gates <- list( outline.gate() )
    trained <- run.gating( gates, d$x, tissue = d$tissue )
    skin <- d$x[ d$tissue == "Skin", ]
    apply.to <- function( reference, tissue ) run.gating( gates, skin, reference = reference, tissue = tissue )$events$dim$dim
    as.skin <- apply.to( trained$boundaries, "Skin" )
    expect_equal( length( as.skin ), sum( d$tissue[ trained$events$dim$dim ] == "Skin" ) )
    b <- trained$boundaries$dim$dim
    cut <- which( skin[ , 1 ] >= b$threshold.x & skin[ , 2 ] < b$threshold.y )
    for ( t in list( "Lung", "", NULL ) ) expect_equal( apply.to( trained$boundaries, t ), cut )

    file <- tempfile( fileext = ".agmodel" )
    suppressMessages( write.agmodel( new.agmodel( gates, trained$boundaries ), file ) )
    again <- suppressMessages( read.agmodel( file ) )$trained.boundaries
    expect_equal( again$dim$dim$outlines, b$outlines, tolerance = 1e-6 )
    expect_equal( apply.to( again, "Skin" ), as.skin )
    old <- trained$boundaries
    old$dim$dim$outlines <- NULL
    expect_equal( apply.to( old, "Skin" ), cut )
} )

test_that( "a figure shows the ellipse of its tissue, or the thresholds beside those of several", {
    d <- two.tissues()
    trained <- run.gating( list( outline.gate() ), d$x, tissue = d$tissue )
    drawn <- function( tissue ) gate.annotations( outline.gate(), trained$boundaries$dim, c( "CD11b", "CD45" ), c( 0, 1 ), c( 0, 1 ), tissue )
    expect_equal( unique( drawn( "Skin" )$paths$group ), "outline Skin" )
    expect_equal( nrow( drawn( "Skin" )$lines ), 0L )
    expect_equal( nrow( drawn( "Spleen" )$paths ), 0L )
    expect_equal( length( unique( drawn( NULL )$paths$group ) ), 2L )
    expect_equal( nrow( drawn( NULL )$lines ), 2L )
} )

test_that( "ellipses follow a change of the transforms", {
    d <- two.tissues()
    trained <- run.gating( list( outline.gate() ), d$x, tissue = d$tissue )
    from <- list( CD11b = list( id = 0L, scale.t = 1, linear.a = 0 ), CD45 = list( id = 0L, scale.t = 1, linear.a = 0 ) )
    to <- list( CD11b = list( id = 0L, scale.t = 2, linear.a = 0 ), CD45 = list( id = 0L, scale.t = 2, linear.a = 0 ) )
    moved <- remap.boundaries( list( outline.gate() ), trained$boundaries, from, to )$boundaries
    expect_equal( apply( moved$dim$dim$outlines[[ 1L ]]$boundary, 2, range ),
                  apply( trained$boundaries$dim$dim$outlines[[ 1L ]]$boundary, 2, range ) / 2, tolerance = 0.01 )
} )

test_that( "a threshold that follows the second channel is the start of the ellipse", {
    d <- two.tissues()
    gate <- outline.gate()
    straight <- run.gating( list( gate ), d$x, tissue = d$tissue )$boundaries$dim
    bent <- straight
    bent$dim$outlines <- NULL
    bent$dim$threshold.x <- 0.2
    bent$dim$curve.x <- cbind( c( 0.2, 0.8 ), c( 0.5, 0.5 ) )
    expect_equal( add.tissue.outlines( gate, bent, d$x, d$tissue )$dim$outlines, straight$dim$outlines, tolerance = 1e-6 )
} )

test_that( "a gate recalculated on one sample keeps the ellipses of other tissues", {
    d <- two.tissues()
    gates <- list( outline.gate() )
    trained <- run.gating( gates, d$x, tissue = d$tissue )$boundaries
    again <- function( reference, tissue, rows ) vapply( run.gating( gates, d$x[ rows, ], reference = reference,
        default.mode = "recalculate", tissue = tissue )$boundaries$dim$dim$outlines, `[[`, "", "tissue" )
    expect_setequal( again( trained, "Skin", d$tissue == "Skin" ), c( "Brain", "Skin" ) )
    expect_equal( again( list( dim = list() ), "Skin", d$tissue == "Skin" ), "Skin" )
} )

test_that( "the width does not change which tissues have an ellipse, and one population of two components is found", {
    d <- two.tissues()
    tissues <- function( ... ) vapply( run.gating( list( outline.gate( ... ) ), d$x, tissue = d$tissue )$boundaries$dim$dim$outlines, `[[`, "", "tissue" )
    expect_equal( tissues( outline.width = 0.5 ), tissues( outline.width = 0.999 ) )
    set.seed( 2 )
    # A dense centre in a wider population.
    x <- rbind( tilted( 1500, 0.69, 0.46, 0.012, 0.011 ), tilted( 1500, 0.69, 0.46 ), tilted( 1000, 0.75, 0.70 ) )
    poly <- outline.dim.population( x, x[ , 2 ] < 0.58 )
    expect_false( is.null( poly ) )
    expect_lt( max( abs( colMeans( poly ) - c( 0.69, 0.46 ) ) ), 0.01 )
} )
