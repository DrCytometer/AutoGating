# CD44 between naive and memory T cells, calculated on the CD62L+ cells
memory.at <- 0.65
cells <- function( naive, memory, at = 0.3, n = 4000L )
    c( rnorm( round( n * naive ), at, 0.06 ), rnorm( round( n * memory ), memory.at, 0.05 ) )

test_that( "nearly all naive cells are cut at their upper edge", {
    set.seed( 1 )
    other <- cells( 0.1, 0.9 )
    t <- threshold.naive( cells( 0.98, 0.02 ), other )
    expect_equal( t, 0.3 + qnorm( 0.99 ) * 0.06, tolerance = 0.05 )
    # two levels of CD44 on naive cells are not naive and memory cells
    two <- c( rnorm( 1500, 0.3, 0.05 ), rnorm( 2500, 0.45, 0.04 ) )
    t <- threshold.naive( two, other )
    expect_lt( mean( two > t ), 0.05 )
    expect_lt( mean( other[ other > 0.55 ] < t ), 0.03 )
} )

test_that( "naive and central memory cells are cut where their mixture crosses", {
    set.seed( 1 )
    x <- cells( 0.5, 0.5 )
    expect_equal( threshold.naive( x, cells( 0.05, 0.95 ) ), threshold.mixture( x ) )
    # most CD62L+ cells of old mice can be memory cells
    x <- cells( 0.2, 0.8 )
    t <- threshold.naive( x, cells( 0.05, 0.95 ) )
    expect_gt( t, 0.42 )
    expect_lt( t, 0.55 )
} )

test_that( "a few stray bright cells are not taken for the memory peak", {
    set.seed( 1 )
    other <- cells( 0.1, 0.9 )
    x <- rnorm( 200, 0.3, 0.06 )
    expect_equal( threshold.naive( c( x, rnorm( 4, 0.9, 0.005 ) ), other ), threshold.naive( x, other ), tolerance = 0.1 )
} )

test_that( "without naive cells all cells of the gate are used", {
    set.seed( 1 )
    other <- cells( 0.1, 0.9 )
    few <- rnorm( 40, 0.3, 0.06 )
    expect_true( is.na( threshold.naive( few, other ) ) )
    expect_true( is.na( threshold.naive( rnorm( 2000, memory.at, 0.05 ), other ) ) )
    expect_true( is.na( threshold.naive( rep( 0.3, 200 ), other ) ) )
    params <- list( mixture.cut = "naive", other.cells = other )
    expect_equal( compute.threshold( few, "mixture", params ), threshold.blend( c( few, other ) ) )
} )

channels <- c( "CD45", "CD3", "CD19", "CD4", "CD8", "Foxp3", "CD25", "CD44", "CD62L" )
mouse <- stats::setNames( as.list( channels ), channels )
memory.model <- function( populations, species = "mouse" ) {
    plan <- plan.populations( populations, mouse, species = species )
    suppressMessages( build.gating.model( plan, mouse, species = species ) )$gate.definitions
}
on.cd44 <- function( defs ) Filter( function( g ) "CD44" %in% c( g$gate.marker.x, g$gate.marker.y ), defs )
axis.on <- function( g, marker ) if ( g$gate.marker.x == marker ) "x" else "y"

test_that( "CD4 and CD8 T cells have their own thresholds and regulatory T cells copy them", {
    defs <- on.cd44( memory.model( c( "CD4 Tconv", "CD4 Treg", "Na\u00efve CD4 Tconv", "Memory CD4 Tconv",
                                      "Na\u00efve CD4 Treg", "Memory CD4 Treg", "Na\u00efve CD8", "Memory CD8" ) ) )
    expect_length( defs, 3L )
    own <- vapply( defs, has.naive.cut, logical( 1 ) )
    expect_equal( sum( own ), 2L )
    for ( g in defs[ own ] ) {
        expect_equal( g$gate.param[[ paste0( "within.", axis.on( g, "CD44" ) ) ]], "+" )
        expect_equal( g$gate.param[[ paste0( "algorithm.", axis.on( g, "CD44" ) ) ]], "mixture" )
    }
    treg <- defs[ !own ][[ 1L ]]
    source <- Filter( function( g ) grepl( "CD4 Tconv", g$gate.name ), defs[ own ] )[[ 1L ]]
    for ( axis in c( "x", "y" ) ) {
        expect_equal( treg$gate.param[[ paste0( "algorithm.", axis ) ]], "replicate" )
        expect_equal( treg$gate.param[[ paste0( "replicate.", axis ) ]], list( gate = source$gate.name ) )
        expect_null( treg$gate.param[[ paste0( "mixture.cut.", axis ) ]] )
    }
} )

test_that( "the editor of the app keeps the cut between naive and memory cells", {
    g <- Filter( has.naive.cut, memory.model( c( "Na\u00efve CD8", "Memory CD8" ) ) )[[ 1L ]]
    axis <- axis.on( g, "CD44" )
    fields <- gate.form.values( g )
    expect_equal( fields[[ paste0( "mixture.", axis ) ]], "2.naive" )
    back <- gate.from.form( fields, g )
    expect_equal( back$gate.param[[ paste0( "mixture.cut.", axis ) ]], "naive" )
    expect_equal( back$gate.param[[ paste0( "within.", axis ) ]], "+" )
} )
