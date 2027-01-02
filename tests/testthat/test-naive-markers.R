# Thresholds of activation markers taken from naive T cells
edge <- 0.3 + stats::qnorm( 1 - ag.defaults$tail.fraction ) * 0.05

upper <- 0.3 + stats::qnorm( 0.999 ) * 0.05
test_that( "the upper edge follows the negative cells and not the few positive ones", {
    set.seed( 1 )
    naive <- rnorm( 5000, 0.3, 0.05 )
    expect_equal( threshold.upper.edge( naive ), upper, tolerance = 0.06 )
    expect_equal( threshold.upper.edge( c( naive, rnorm( 300, 0.7, 0.08 ) ) ), upper, tolerance = 0.06 )
    # a wide lower side does not move it
    expect_equal( threshold.upper.edge( c( naive, runif( 500, -0.2, 0.3 ) ) ), upper, tolerance = 0.06 )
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
        expect_equal( src$algorithm, "robust_tail" )
        expect_equal( src$beside$population, cd8 )
        expect_true( has.value( src$otherwise$algorithm ) )
    }
    expect_equal( source.of( m, "PD-1+ (CD8 Tconv)" )$population, cd8 )
    # naive cells carry CD127
    expect_false( identical( source.of( m, "CD127+ (CD4 Tconv)" )$algorithm, "robust_tail" ) )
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
    expect_false( identical( source.of( m, "CD28+ (CD8 Tconv)" )$algorithm, "robust_tail" ) )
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
    gate.param = list( replicate.x = list( population = source, algorithm = "robust_tail", beside = list( population = beside ),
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

human.states <- function( extra ) model.of( c( "CD4 Tconv", "CD4 Treg", "CD8 Tconv", "Na\u00efve CD4 Tconv", "CD4 Tconv CM", "CD4 Tconv EM",
    "CD4 Tconv TEMRA", "Na\u00efve CD8 Tconv", "CD8 Tconv CM", "CD8 Tconv EM" ), c( "CD45RA", "CCR7", extra ),
    c( "CD4 Treg", "Na\u00efve CD4 Tconv", "CD8 Tconv EM" ), extra, "human" )

test_that( "CD38 of human T cells has one threshold, from the memory CD4 T cells", {
    m <- human.states( "CD38" )
    for ( on in c( "CD4 Treg", "Na\u00efve CD4 Tconv", "CD8 Tconv EM" ) ) {
        src <- Find( function( g ) identical( g$gate.marker.x, "CD38" ) && g$parent.popul == on, m$gate.definitions )$gate.param$replicate.x
        expect_match( src$population, "/CD4 Tconv CM$" )
        expect_match( src$with$population, "/CD4 Tconv EM$" )
        expect_equal( src$algorithm, "mixture" )
        expect_null( src$beside )
    }
    expect_setequal( source.events( list( population = "a/p", with = list( population = "a/q" ) ),
                                    list( events = list( a = list( p = 1:3, q = 3:5 ) ) ) ), 1:5 )
    expect_null( source.events( list( population = "a/r" ), list( events = list( a = list( p = 1:3 ) ) ) ) )
    renamed <- map.source.parts( list( population = "a/p", with = list( population = "a/q" ) ), function( s ) list( population = paste0( s$population, "2" ), with = s$with ) )
    expect_equal( renamed$with$population, "a/q2" )
    # without the memory cells, the rule is not used
    m <- model.of( c( "CD8 Tconv", "Na\u00efve CD8 Tconv", "CD8 Tconv EM" ), c( "CD45RA", "CCR7", "CD38" ), "CD8 Tconv EM", "CD38", "human" )
    for ( g in m$gate.definitions ) expect_null( g$gate.param$replicate.x$otherwise )
} )

test_that( "the threshold of HLA-DR has an upper limit", {
    m <- human.states( "HLA-DR" )
    src <- Find( function( g ) identical( g$gate.marker.x, "HLA-DR" ) && g$parent.popul == "CD8 Tconv EM", m$gate.definitions )$gate.param$replicate.x
    expect_equal( src$at.least.above, 0.005 )
    expect_match( src$population, "/Na\u00efve CD8 Tconv$" )
    expect_null( source.of( mouse.model(), "PD-1+ (CD8 Tconv)" )$at.least.above )
    wide <- cells()
    below <- which( wide[ , "cells" ] == 0 & wide[ , "PD-1" ] < 0.3 )
    wide[ below, "PD-1" ] <- 0.3 - 4 * ( 0.3 - wide[ below, "PD-1" ] )
    naive <- wide[ wide[ , "cells" ] == 0, "PD-1" ]
    limit <- function( share ) {
        g <- defs[[ 4L ]]
        g$gate.param$replicate.x[ c( "beside", "at.least.above" ) ] <- list( NULL, share )
        r <- run.gating( c( defs[ 1:3 ], list( g ) ), wide, mode = "calculate", axis.limits = list( cells = c( -0.1, 3.1 ), `PD-1` = c( 0, 1 ) ) )
        mean( naive > at( r, "a" ) )
    }
    expect_lt( limit( NULL ), 0.001 )
    expect_equal( limit( 0.005 ), 0.005, tolerance = 0.2 )
} )
