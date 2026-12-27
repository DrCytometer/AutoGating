gate <- function( name, x, y = NULL, parent = NULL ) c(
    list( gate.name = name, gate.number = match( name, letters ), gate.type = if ( is.null( y ) ) "1dsep" else "2dsep", gate.marker.x = x ),
    if ( !is.null( y ) ) list( gate.marker.y = y ),
    if ( !is.null( parent ) ) list( parent.gate = parent, parent.popul = "pos" ),
    list( populations = if ( is.null( y ) ) list( pos = list( label = "pos", region = "above" ) )
              else list( dp = list( label = "dp", region = "x+y+" ) ), algorithm = "blend", gate.param = list() ) )
model <- new.agmodel( list( gate( "a", "BV421-A" ), gate( "b", "PE-A", "APC-A", "a" ), gate( "c", "FITC-A", parent = "a" ) ),
                      channel.map = list( `BV421-A` = "CD3", `PE-A` = "CCR7", `APC-A` = "CD8", `FITC-A` = "CD56", `BV510-A` = "CD45" ),
                      transforms = list( `BV421-A` = list( id = 0L, scale.t = 1000 ), `BV510-A` = list( id = 0L, scale.t = 1000 ) ) )
panel <- data.frame( dye = c( "BV421-A", "PE-A", "BV605-A", "APC-A" ), antigen = c( "CD3", "CD25", "CCR7", "CD8" ),
                     type = "lineage", stringsAsFactors = FALSE )

test_that( "channels are matched on antigen, then on name", {
    al <- align.model.channels( model, panel )
    row <- function( ch ) al[ al$channel == ch, ]
    expect_equal( row( "BV421-A" )$method, "exact" )
    expect_equal( row( "PE-A" )$match, "CCR7" )
    expect_equal( row( "PE-A" )$method, "antigen" )
    expect_true( is.na( row( "FITC-A" )$match ) )
    expect_false( "BV510-A" %in% al$channel )
} )

test_that( "an unmatched channel takes its gates and those below them out", {
    al <- align.model.channels( model, panel )
    out <- apply.model.alignment( model, stats::setNames( al$match, al$channel ), panel )
    expect_equal( out$removed, "c" )
    g <- gates.by.name( out$model$gate.definitions )
    expect_named( g, c( "a", "b" ) )
    expect_equal( c( g$b$gate.marker.x, g$b$gate.marker.y ), c( "CCR7", "CD8" ) )
    expect_true( all( names( out$model$transforms ) %in% panel$antigen ) )
    expect_error( apply.model.alignment( model, c( `BV421-A` = "CD3", `PE-A` = "CD3" ), panel ), "more than one" )
} )
