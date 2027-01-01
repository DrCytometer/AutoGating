# B cells of adult and foetal samples: as they mature, CD24 and CD38 fall together
maturing.cells <- function( adults = 3, foetal = 2, seed = 1 ) {
    set.seed( seed )
    along <- function( n, from, sd ) { s <- rnorm( n, from, sd ); cbind( 0.35 + 0.6 * s + rnorm( n, 0, 0.03 ), 0.30 + 0.8 * s + rnorm( n, 0, 0.03 ) ) }
    blob <- function( n, x, y ) cbind( rnorm( n, x, 0.04 ), rnorm( n, y, 0.04 ) )
    one <- function( sample, naive, transitional, memory )
        data.frame( rbind( cbind( along( naive, 0, 0.08 ), blob( naive, 0.2, 0.7 ) ),
                           cbind( along( transitional, 0.5, 0.06 ), blob( transitional, 0.2, 0.7 ) ),
                           cbind( blob( memory, 0.5, 0.25 ), blob( memory, 0.65, 0.2 ) ) ),
                    sample, rep( c( "naive", "transitional", "memory" ), c( naive, transitional, memory ) ) )
    d <- do.call( rbind, c( lapply( seq_len( adults ), function( i ) one( paste0( "adult", i ), 1500, 40, 600 ) ),
                            lapply( seq_len( foetal ), function( i ) one( paste0( "foetal", i ), 300, 1500, 5 ) ) ) )
    list( x = `colnames<-`( as.matrix( d[ , 1:4 ] ), c( "CD24", "CD38", "CD27", "IgD" ) ), sample = d[[ 5 ]], type = d[[ 6 ]] )
}
two <- function( name, x, y, region, ... )
    list( gate.name = name, gate.type = "2dsep", gate.marker.x = x, gate.marker.y = y, algorithm = "blend", gate.param = list( ... ),
          populations = stats::setNames( list( list( label = name, region = region ) ), name ) )
diagonal.gates <- function( ... ) list(
    two( "early", "CD24", "CD38", "x+y+", outline = "diagonal", outline.from = list( population = "naive/naive" ), ... ),
    two( "naive", "CD27", "IgD", "x-y+" ) )

test_that( "the diagonal gate lies above the naive cells of adults and holds for every sample", {
    d <- maturing.cells()
    r <- run.gating( diagonal.gates(), d$x, sample = d$sample )
    o <- r$boundaries$early$early$outlines
    expect_equal( vapply( o, `[[`, "", "tissue" ), ag.every.tissue )
    inside <- seq_along( d$type ) %in% r$events$early$early
    expect_gt( mean( inside[ d$type == "transitional" ] ), 0.95 )
    expect_lt( mean( inside[ d$type == "naive" ] ), 0.03 )
    expect_lt( mean( inside[ d$type == "memory" ] ), 0.01 )
    cut <- o[[ 1L ]]$boundary[ c( 1L, 5L ), ]
    expect_lt( cut[ 1L, 1L ], cut[ 2L, 1L ] )                    # it falls from the upper left to the lower right
    expect_gt( cut[ 1L, 2L ], cut[ 2L, 2L ] )

    adults <- d$sample %in% paste0( "adult", 1:3 )
    alone <- run.gating( diagonal.gates(), d$x[ adults, ], sample = d$sample[ adults ] )
    expect_lt( max( abs( alone$boundaries$early$early$outlines[[ 1L ]]$boundary - o[[ 1L ]]$boundary ) ), 0.03 )
} )

test_that( "the cut falls across a round cloud of naive cells too", {
    set.seed( 4 )
    for ( i in 1:5 ) {
        p <- outline.transitional( cbind( rnorm( 1500, 0.35, 0.05 ), rnorm( 1500, 0.3, 0.05 ) ) )
        expect_equal( ( p[ 1L, 2L ] - p[ 5L, 2L ] ) / ( p[ 5L, 1L ] - p[ 1L, 1L ] ), 1, tolerance = 0.25 )
    }
} )

test_that( "the order of the markers does not matter", {
    d <- maturing.cells()
    gates <- diagonal.gates()
    gates[[ 1L ]][ c( "gate.marker.x", "gate.marker.y" ) ] <- list( "CD38", "CD24" )
    gates[[ 2L ]] <- two( "naive", "IgD", "CD27", "x+y-" )
    turned <- run.gating( gates, d$x, sample = d$sample )$events$early$early
    straight <- run.gating( diagonal.gates(), d$x, sample = d$sample )$events$early$early
    expect_gt( length( intersect( turned, straight ) ) / length( union( turned, straight ) ), 0.98 )
} )

test_that( "without mature cells, naive cells or calculated thresholds, the thresholds hold", {
    d <- maturing.cells( adults = 0 )
    r <- run.gating( diagonal.gates(), d$x, sample = d$sample )
    b <- r$boundaries$early$early
    expect_null( b$outlines )
    expect_match( r$status$early$message, "no sample has 2% or more switched memory B cells" )
    expect_equal( r$events$early$early, which( d$x[ , "CD24" ] >= b$threshold.x & d$x[ , "CD38" ] >= b$threshold.y ) )

    d <- maturing.cells( 1, 0 )
    r <- run.gating( diagonal.gates()[ 1L ], d$x )
    expect_null( r$boundaries$early$early$outlines )
    expect_match( r$status$early$message, "not gated" )
    few <- outline.transitional( d$x[ d$type == "naive", 1:2 ][ 1:150, ] )
    expect_null( few )
    expect_null( outline.transitional( cbind( rnorm( 500 ), 0 ) ) )
    by.hand <- run.gating( diagonal.gates( fixed.threshold.x = 0.5, fixed.threshold.y = 0.5 ), d$x )
    expect_null( by.hand$boundaries$early$early$outlines )
    expect_false( grepl( "diagonal", by.hand$status$early$message ) )
} )

test_that( "a sample of cord blood keeps the trained gate, in a saved model too", {
    d <- maturing.cells()
    trained <- run.gating( diagonal.gates(), d$x, sample = d$sample )
    file <- tempfile( fileext = ".agmodel" )
    suppressMessages( write.agmodel( new.agmodel( diagonal.gates(), trained$boundaries ), file ) )
    model <- suppressMessages( read.agmodel( file ) )
    expect_equal( run.gating( model$gate.definitions, d$x, reference = model$trained.boundaries )$events$early, trained$events$early )
    cord <- d$x[ d$sample == "foetal1", ]
    again <- run.gating( model$gate.definitions, cord, reference = trained$boundaries, default.mode = "recalculate" )
    expect_equal( again$boundaries$early$early$outlines, trained$boundaries$early$early$outlines )
    expect_false( grepl( "diagonal", again$status$early$message ) )
    straight <- trained$boundaries
    straight$early$early$outlines <- NULL
    adult <- d$x[ d$sample == "adult1", ]
    expect_null( run.gating( diagonal.gates(), adult, reference = straight, default.mode = "recalculate" )$boundaries$early$early$outlines )

    drawn <- gate.annotations( diagonal.gates()[[ 1L ]], trained$boundaries$early, c( "CD24", "CD38" ), c( 0, 1 ), c( 0, 1 ) )
    expect_equal( unique( drawn$paths$group ), "outline all" )
    expect_true( all( drawn$labels$x < 0.85 & drawn$labels$y < 1 ) )     # over the part in view
} )

test_that( "backgating draws the gate last, from the final naive cells", {
    d <- maturing.cells()
    out <- backgate( new.agmodel( diagonal.gates(), list() ), d$x, sample = d$sample )
    expect_length( out$result$boundaries$early$early$outlines, 1L )
    gates <- gates.by.name( out$model$gate.definitions )
    expect_equal( gates$early$gate.param$outline, "diagonal" )
    plain <- backgate( new.agmodel( diagonal.gates( outline = "none" ), list() ), d$x, sample = d$sample )
    expect_equal( out$moves, plain$moves )
} )

test_that( "renaming or removing the gate of the naive cells is followed", {
    model <- new.agmodel( diagonal.gates(), list() )
    expect_equal( gate.dependencies( model$gate.definitions[[ 1L ]] ), "naive" )
    renamed <- diagonal.gates()[[ 2L ]]
    renamed$gate.name <- "resting"
    expect_equal( put.gate( model, renamed, "naive" )$gate.definitions[[ 1L ]]$gate.param$outline.from$population, "resting/naive" )
    dropped <- drop.gate( model, "naive" )
    expect_length( dropped$broken, 0L )
    expect_null( dropped$model$gate.definitions[[ 1L ]]$gate.param$outline )
} )

test_that( "the plan of a human panel asks for the diagonal gate where naive B cells are gated", {
    map <- list( a = "CD45", b = "CD3", c = "CD19", d = "CD38", e = "CD27", f = "IgD", g = "CD24" )
    build <- function( ... ) suppressMessages( build.gating.model( plan.populations( c( "B cell", ... ), map ), map ) )
    asked <- function( m ) Filter( function( g ) identical( g$gate.param$outline, "diagonal" ), m$gate.definitions )
    m <- build( "Na\u00efve B cell", "Transitional B cell" )
    expect_length( asked( m ), 1L )
    from <- parse.population.key( asked( m )[[ 1L ]]$gate.param$outline.from$population )
    expect_equal( from[ 2L ], "Na\u00efve B cell" )
    expect_true( from[ 1L ] %in% names( gates.by.name( m$gate.definitions ) ) )
    expect_false( any( grepl( "straight", attr( m, "plan" )$note ) ) )
    alone <- build( "Transitional B cell" )
    expect_length( asked( alone ), 0L )
    expect_match( paste( attr( alone, "plan" )$note, collapse = " " ), "straight thresholds; the diagonal gate needs" )
} )
