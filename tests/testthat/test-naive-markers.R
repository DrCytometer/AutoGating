# Thresholds of activation markers taken from naive T cells
edge <- 0.3 + stats::qnorm( 0.999 ) * 0.05

test_that( "the upper edge follows the negative cells and not the few positive ones", {
    set.seed( 1 )
    naive <- rnorm( 5000, 0.3, 0.05 )
    expect_equal( threshold.upper.edge( naive ), edge, tolerance = 0.06 )
    expect_equal( threshold.upper.edge( c( naive, rnorm( 300, 0.7, 0.08 ) ) ), edge, tolerance = 0.06 )
    # a wide lower side does not move it
    expect_equal( threshold.upper.edge( c( naive, runif( 500, -0.2, 0.3 ) ) ), edge, tolerance = 0.06 )
    expect_lt( threshold.upper.edge( naive, 0.01 ), threshold.upper.edge( naive ) )
    expect_equal( threshold.upper.edge( naive, 1e-6 ), threshold.upper.edge( naive ) )
    expect_equal( compute.threshold( naive, "upper_edge", list( tail.fraction = 1e-4 ) ), threshold.upper.edge( naive ) )
} )

test_that( "two clear groups are divided at the lowest density between them", {
    set.seed( 1 )
    t <- threshold.upper.edge( c( rnorm( 3000, 0.3, 0.05 ), rnorm( 2000, 0.7, 0.05 ) ) )
    expect_gt( t, 0.42 )
    expect_lt( t, 0.6 )
    expect_equal( threshold.upper.edge( rep( 0.3, 200 ) ), 0.3 )
    expect_equal( threshold.upper.edge( numeric( 0 ) ), 0 )
} )

panel <- function( markers ) stats::setNames( as.list( markers ), markers )
model.of <- function( populations, markers, on, extra, species = "mouse" ) {
    map <- panel( c( "CD45", "CD3", "CD19", "CD4", "CD8", "Foxp3", "CD25", markers ) )
    plan <- plan.populations( populations, map, species = species )
    paths <- plan$path
    for ( p in on ) paths <- c( paths, paste0( plan$path[ plan$population == p ], " > ", extra, "+" ) )
    suppressMessages( build.gating.model( plan.hierarchy( paths, map, species = species ), map, species = species ) )
}
source.of <- function( model, gate, axis = "x" )
    Find( function( g ) g$gate.name == gate, model$gate.definitions )$gate.param[[ paste0( "replicate.", axis ) ]]
naive.mouse <- c( "CD4 Tconv", "CD4 Treg", "Na\u00efve CD4 Tconv", "Memory CD4 Tconv", "Na\u00efve CD8", "Memory CD8" )
mouse.model <- function() model.of( naive.mouse, c( "CD44", "CD62L", "PD-1", "CD103", "CD127" ),
                                    c( "CD4 Treg", "CD4 Tconv", "Memory CD4 Tconv", "CD8 Tconv" ), c( "PD-1", "CD103", "CD127" ) )
cd4 <- "Na\u00efve CD4 Tconv & Memory CD4 Tconv/Na\u00efve CD4 Tconv"
cd8 <- "Na\u00efve CD8 & Memory CD8/Na\u00efve CD8"

test_that( "the subsets of a lineage share the threshold of its naive cells", {
    m <- mouse.model()
    for ( on in c( "CD4 Treg", "CD4 Tconv", "Memory CD4 Tconv" ) ) {
        src <- source.of( m, sprintf( "PD-1+ (%s)", on ) )
        expect_equal( src$population, cd4 )
        expect_equal( src$algorithm, "upper_edge" )
        expect_equal( src$beside$population, cd8 )
        expect_true( has.value( src$otherwise$algorithm ) )
    }
    expect_equal( source.of( m, "PD-1+ (CD8 Tconv)" )$population, cd8 )
    # naive cells carry CD127
    expect_false( identical( source.of( m, "CD127+ (CD4 Tconv)" )$algorithm, "upper_edge" ) )
    # the gate of the naive cells keeps its own thresholds
    expect_null( source.of( m, "Na\u00efve CD4 Tconv & Memory CD4 Tconv" )$otherwise )
    expect_match( naive.threshold( list( gate.def = Find( function( g ) g$gate.name == "CD127+ (CD4 Tconv)", m$gate.definitions ),
                                         reason = c( x = "as before" ) ), m$gate.definitions, m$channel.map,
                                   population.cell.types( m$gate.definitions, species = "mouse" ), marker.expression( "mouse" ) )$reason[[ "x" ]], "as before" )
} )

test_that( "without a gate of the naive cells thresholds stay as they were", {
    m <- model.of( c( "CD4 Tconv", "CD4 Treg" ), "PD-1", c( "CD4 Treg", "CD4 Tconv" ), "PD-1" )
    for ( g in m$gate.definitions ) expect_null( g$gate.param$replicate.x$otherwise )
} )

test_that( "human panels take them from the CD45RA+CCR7+ cells", {
    m <- model.of( c( "CD4 Tconv", "CD4 Treg", "CD8 Tconv", "Na\u00efve CD4 Tconv", "CD4 Tconv CM", "CD4 Tconv EM",
                      "Na\u00efve CD8 Tconv", "CD8 Tconv EM" ), c( "CD127", "CD45RA", "CCR7", "PD-1", "CD69", "CD28" ),
                   c( "CD4 Treg", "CD4 Tconv EM", "CD8 Tconv" ), c( "PD-1", "CD69", "CD28" ), "human" )
    for ( k in c( "PD-1", "CD69" ) ) {
        a <- source.of( m, sprintf( "%s+ (CD4 Treg)", k ) )
        expect_match( a$population, "/Na\u00efve CD4 Tconv$" )
        expect_equal( a$population, source.of( m, sprintf( "%s+ (CD4 Tconv EM)", k ) )$population )
        expect_match( source.of( m, sprintf( "%s+ (CD8 Tconv)", k ) )$population, "/Na\u00efve CD8 Tconv$" )
    }
    expect_false( identical( source.of( m, "CD28+ (CD8 Tconv)" )$algorithm, "upper_edge" ) )
} )

test_that( "a tail fraction of one subset does not move the shared threshold", {
    g <- Find( function( g ) g$gate.name == "PD-1+ (CD4 Treg)", mouse.model()$gate.definitions )
    g$gate.param$tail.fraction <- 0.01
    g <- shared.naive.tail( g )
    expect_null( axis.tail.fraction( g, "x", NULL ) )
    expect_equal( g$gate.param$replicate.x$otherwise$tail, 0.01 )
} )

# CD4 and CD8 cells, naive on CD62L, with a marker on the memory cells
cells <- function( n.naive = 3000L, naive.cd8 = 0.3 ) {
    set.seed( 1 )
    data <- rbind( cbind( 0, rnorm( n.naive, 0.3, 0.05 ) ), cbind( 1, rnorm( 2000, 0.55, 0.12 ) ),
                   cbind( 2, rnorm( 3000, naive.cd8, 0.05 ) ), cbind( 3, rnorm( 2000, 0.55, 0.12 ) ) )
    colnames( data ) <- c( "cells", "PD-1" )
    data
}
gate <- function( name, parent, source, beside ) list(
    gate.name = name, gate.type = "1dsep", gate.marker.x = "PD-1", parent.gate = parent[ 1L ], parent.popul = parent[ 2L ],
    algorithm = "replicate", populations = list( pos = list( region = "above" ), neg = list( region = "below" ) ),
    gate.param = list( replicate.x = list( population = source, algorithm = "upper_edge", beside = list( population = beside ),
                                           otherwise = list( algorithm = "mixture" ) ) ) )
split <- function( name, parent, at, below, above ) list(
    gate.name = name, gate.type = "1dsep", gate.marker.x = "cells", parent.gate = parent[ 1L ], parent.popul = parent[ 2L ] %||% "root",
    algorithm = "mixture", gate.param = list( fixed.threshold.x = at ),
    populations = stats::setNames( list( list( region = "below" ), list( region = "above" ) ), c( below, above ) ) )
defs <- list( split( "T", NULL, 1.5, "CD4", "CD8" ), split( "four", c( "T", "CD4" ), 0.5, "naive", "memory" ),
              split( "eight", c( "T", "CD8" ), 2.5, "naive8", "memory8" ),
              gate( "a", c( "four", "memory" ), "four/naive", "eight/naive8" ),
              gate( "b", c( "T", "CD4" ), "four/naive", "eight/naive8" ),
              gate( "c", c( "T", "CD8" ), "eight/naive8", "four/naive" ) )
trained <- function( data ) {
    limits <- list( cells = c( -0.1, 3.1 ), `PD-1` = c( 0, 1 ) )
    run.gating( defs, data, mode = "calculate", axis.limits = limits )
}
messages <- function( r ) paste( vapply( r$status, `[[`, "", "message" ), collapse = " " )
at <- function( r, gate ) r$boundaries[[ gate ]][[ 1L ]]$threshold.x

test_that( "trained subsets have one threshold, and clearly lower naive cells of the other lineage are used", {
    r <- trained( cells() )
    expect_equal( at( r, "a" ), edge, tolerance = 0.06 )
    expect_equal( at( r, "a" ), at( r, "b" ) )
    r <- trained( cells( naive.cd8 = 0.5 ) )
    expect_equal( at( r, "c" ), at( r, "a" ) )
    expect_match( messages( r ), "naive8 carry it; threshold of naive" )
} )

# Naive cells of eight samples, two of them with more background
several <- function( shift = rep( c( 0, 0.15 ), c( 6L, 2L ) ), n = 1500L ) {
    set.seed( 1 )
    parts <- lapply( shift, function( s ) {
        d <- cells( n.naive = n )
        d[ , "PD-1" ] <- d[ , "PD-1" ] + s
        d[ d[ , "cells" ] %in% c( 0, 2 ), "PD-1" ] <- rnorm( n + 3000L, 0.3 + s, 0.05 )
        d
    } )
    list( data = do.call( rbind, parts ), sample = rep( paste0( "s", seq_along( parts ) ), vapply( parts, nrow, 1L ) ) )
}

test_that( "one threshold lies above the background of most samples", {
    params <- list( tail.fraction = 1e-3, axis.lo = -1, axis.hi = 2 )
    edges <- edges.by.sample( c( rnorm( 2000, 0.3, 0.05 ), rnorm( 2000, 0.5, 0.05 ), rnorm( 20, 0.9, 0.05 ) ),
                              rep( c( "a", "b", "c" ), c( 2000, 2000, 20 ) ), 0, params )
    expect_named( edges, c( "a", "b" ) )
    expect_equal( unname( diff( edges ) ), 0.2, tolerance = 0.15 )
    expect_null( edges.by.sample( rnorm( 2000 ), rep( "a", 2000 ), 0, params ) )
    expect_null( edges.by.sample( rnorm( 2000 ), NULL, 0, params ) )
    # one odd sample in eight does not set it
    expect_equal( edge.over.samples( c( rep( 0.4, 7 ), 0.9 ) ), 0.4 )
    expect_gt( edge.over.samples( c( rep( 0.4, 4 ), rep( 0.6, 4 ) ) ), 0.55 )
} )

test_that( "samples with more background are seen in training", {
    gated <- function( x, sample ) run.gating( defs, x$data, sample = sample, mode = "calculate",
                                               axis.limits = list( cells = c( -0.1, 3.1 ), `PD-1` = c( 0, 1.2 ) ) )
    x <- several( rep( c( 0, 0.15 ), c( 4L, 4L ) ) )
    r <- gated( x, x$sample )
    high <- x$sample == "s8" & x$data[ , "cells" ] == 0
    expect_lt( mean( x$data[ high, "PD-1" ] > at( r, "a" ) ), 0.02 )
    expect_match( messages( r ), "background of naive differs between samples" )
    # the same background everywhere: as without samples, and no note
    x <- several( rep( 0, 6L ) )
    r <- gated( x, x$sample )
    expect_equal( at( r, "a" ), at( gated( x, NULL ), "a" ), tolerance = 0.03 )
    expect_no_match( messages( r ), "differs between samples" )
} )

test_that( "the other lineage is compared within the samples", {
    x <- several( rep( 0, 4L ) )
    eight <- x$data[ , "cells" ] == 2
    # CD8 naive cells that carry the marker in every sample take the CD4 threshold
    x$data[ eight, "PD-1" ] <- x$data[ eight, "PD-1" ] + 0.2
    r <- run.gating( defs, x$data, sample = x$sample, mode = "calculate", axis.limits = list( cells = c( -0.1, 3.1 ), `PD-1` = c( 0, 1.2 ) ) )
    expect_equal( at( r, "c" ), at( r, "a" ) )
    expect_match( messages( r ), "naive8 carry it" )
} )

test_that( "with too few naive cells the earlier method is used", {
    r <- trained( cells( n.naive = 60L ) )
    expect_match( messages( r ), "only 60 cells of naive, too few for its threshold" )
    expect_gt( abs( at( r, "b" ) - edge ), 0.02 )
    expect_match( messages( trained( cells( n.naive = 300L ) ) ), "rests on only 300 cells of naive" )
} )

test_that( "the source survives the editor, a rename and the model file", {
    m <- mouse.model()
    i <- match( "PD-1+ (CD4 Treg)", vapply( m$gate.definitions, `[[`, "", "gate.name" ) )
    g <- m$gate.definitions[[ i ]]
    expect_equal( gate.from.form( gate.form.values( g ), g )$gate.param$replicate.x, g$gate.param$replicate.x )
    eight <- Find( function( g ) g$gate.name == "Na\u00efve CD8 & Memory CD8", m$gate.definitions )
    old <- eight$gate.name
    eight$gate.name <- "eight"
    renamed <- put.gate( m, eight, old )
    expect_equal( source.of( renamed, g$gate.name )$beside$population, "eight/Na\u00efve CD8" )
    expect_true( all( c( "eight", "Na\u00efve CD4 Tconv & Memory CD4 Tconv" ) %in% gate.dependencies( renamed$gate.definitions[[ i ]] ) ) )
    dropped <- drop.gate( m, old )
    expect_false( g$gate.name %in% dropped$broken )
    expect_null( source.of( dropped$model, g$gate.name )$beside )
    expect_equal( source.of( dropped$model, g$gate.name )$population, cd4 )
    file <- tempfile( fileext = ".agmodel" )
    write.agmodel( m, file )
    expect_equal( source.of( read.agmodel( file ), g$gate.name )$otherwise, g$gate.param$replicate.x$otherwise )
    expect_equal( source.of( read.agmodel( file ), g$gate.name )$beside, g$gate.param$replicate.x$beside )
} )
