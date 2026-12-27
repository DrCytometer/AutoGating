as.panel <- function( ... ) { m <- c( ... ); stats::setNames( as.list( m ), m ) }
scatter <- c( "FSC-A", "FSC-H", "SSC-A" )
model.of <- function( map ) {
    types <- gateable.populations( map, species = "mouse" )$cell_type
    suppressMessages( build.gating.model( plan.populations( intersect( c( "T cell", "B cell", "CD4" ), types ), map, species = "mouse" ),
                                          map, species = "mouse" ) )
}
on.marker <- function( model, channel ) Filter( function( g ) identical( g$gate.marker.x, channel ), model$gate.definitions )

test_that( "one allele is split once and copied to the cell types", {
    map <- as.panel( scatter, "viability", "CD45", "CD45.1", "CD3", "CD19", "CD4", "CD8" )
    m <- model.of( map )
    own <- on.marker( m, "CD45.1" )
    expect_length( own, 1 )
    expect_equal( own[[ 1L ]]$gate.type, "1dsep" )
    expect_equal( own[[ 1L ]]$algorithm, "mixture" )
    copies <- Filter( function( g ) identical( g$origin.gate, own[[ 1L ]]$gate.name ), m$gate.definitions )
    expect_gte( length( copies ), 3L )
    parents <- vapply( m$gate.definitions, function( g ) g$parent.gate %||% "", "" )
    expect_false( any( vapply( copies, `[[`, "", "gate.name" ) %in% parents ) )
} )

test_that( "both alleles share a gate on two markers", {
    m <- model.of( as.panel( scatter, "viability", "CD45", "CD45.1", "CD45.2", "CD3", "CD19", "CD4", "CD8" ) )
    own <- Filter( function( g ) setequal( c( g$gate.marker.x, g$gate.marker.y ), c( "CD45.1", "CD45.2" ) ), m$gate.definitions )
    expect_length( own, 1 )
    expect_equal( own[[ 1L ]]$gate.type, "2dsep" )
    expect_setequal( names( own[[ 1L ]]$populations ), c( "CD45.1+ CD45.2-", "CD45.1- CD45.2+", "CD45.1+ CD45.2+" ) )
} )

test_that( "CD45.2 alone is the marker of leukocytes", {
    m <- model.of( as.panel( scatter, "viability", "CD45.2", "CD3", "CD19", "CD4", "CD8" ) )
    expect_equal( vapply( on.marker( m, "CD45.2" ), `[[`, "", "gate.name" ), "Leukocyte" )
} )

test_that( "injected CD45 is cut below the uppermost of three components", {
    for ( name in c( "injected CD45", "ivCD45", "injCD45" ) ) {
        own <- on.marker( model.of( as.panel( scatter, "viability", "CD45", name, "CD3", "CD19", "CD4", "CD8" ) ), name )
        expect_length( own, 1 )
        expect_equal( own[[ 1L ]]$gate.param$mixture.components, 3L )
        expect_equal( own[[ 1L ]]$gate.param$mixture.cut, "upper" )
    }
    set.seed( 1 )
    x <- c( stats::rnorm( 4000, 0.2, 0.03 ), stats::rnorm( 1500, 0.4, 0.04 ), stats::rnorm( 1500, 0.8, 0.04 ) )
    t <- threshold.mixture( x, 3L, "upper" )
    expect_true( t > 0.5 && t < 0.72 )
} )

test_that( "human panels get no genotype gates", {
    map <- as.panel( scatter, "viability", "CD45", "CD45.1", "CD3", "CD19", "CD4", "CD8" )
    plan <- plan.populations( c( "T cell", "B cell" ), map )
    expect_false( any( grepl( "CD45.1", plan$path, fixed = TRUE ) ) )
} )

test_that( "the CD45 threshold does not divide cells that are all positive", {
    set.seed( 1 )
    x <- c( stats::rnorm( 6000, 0.55, 0.04 ), stats::rnorm( 4000, 0.47, 0.05 ) )
    expect_equal( threshold.without.negatives( x, 0.52, 0.15 ), 0.35, tolerance = 0.03 )
    y <- c( x, stats::rnorm( 6000, 0.16, 0.04 ) )
    expect_equal( threshold.without.negatives( y, 0.33, 0.15 ), 0.33 )
    few <- c( x, stats::rnorm( 500, 0.16, 0.04 ) )
    t <- threshold.without.negatives( few, threshold.mixture( few ), 0.15 )
    expect_true( t > 0.22 && t < 0.4 )
} )
