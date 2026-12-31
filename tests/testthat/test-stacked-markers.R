# Several markers on one channel, with the sign the user writes between them.

panel.of <- function( antigens ) data.frame( dye = c( "FSC-A", paste0( "D", seq_along( antigens ), "-A" ), "Empty-A" ),
                                              antigen = c( "FSC-A", antigens, "Empty-A" ),
                                              type = c( "scatter", rep( "lineage", length( antigens ) + 1L ) ), stringsAsFactors = FALSE )

test_that( "labels are divided at the chosen sign and known names stay whole", {
    expect_equal( unname( stacked.markers( c( "CD4_IgM", "CD3" ) ) ), c( "CD4_IgM", "CD3" ) )
    map <- stacked.markers( c( "CD4/IgM", "F4/80", "F4/80/CD3", "CD19" ), "/" )
    expect_equal( unname( map ), c( "CD4_IgM", "F4/80", "F4/80_CD3", "CD19" ) )
    expect_equal( names( map ), c( "CD4/IgM", "F4/80", "F4/80/CD3", "CD19" ) )
    map <- stacked.markers( c( "GATA-3-CD23", "pd-1", "HLA-DR", "CD4 - IgM", "T_bet-CD123" ), "-" )
    expect_equal( unname( map ), c( "GATA-3_CD23", "pd-1", "HLA-DR", "CD4_IgM", "T bet_CD123" ) )
    expect_equal( stacked.markers( list( `B1-A` = "CD4+IgM" ), "+" ), c( `B1-A` = "CD4_IgM" ) )
} )

test_that( "the separator is one sign", {
    for ( bad in list( "", "a", " ", NA_character_, c( "_", "/" ), 1 ) ) expect_error( stacked.markers( "CD3", bad ), "sign between the markers" )
    ap <- function( ... ) get.autogating.param( "aurora", data.dir = ".", panel.filename = "p.csv", experiment.filename = "e.csv", ... )
    expect_equal( ap()$stacked.separator, "_" )
    expect_equal( ap( stacked.separator = "/" )$stacked.separator, "/" )
    expect_error( ap( stacked.separator = "" ), "stacked.separator" )
} )

test_that( "scatter channels and channels without an antigen are not divided", {
    panel <- panel.of( c( "CD4-IgM", "CD3" ) )
    map <- panel.channel.map( panel$antigen, panel, "-" )
    expect_equal( unname( map ), c( "FSC-A", "CD4_IgM", "CD3", "Empty-A" ) )
    expect_equal( several.markers( map, panel ), c( `CD4-IgM` = "CD4 and IgM" ) )
} )

test_that( "every sign reads the same panel and builds the same gates", {
    markers <- c( "Viability", "CD45", "CD3", "CD19", "CD8_CD14", "CD4_CD20", "CD27", "CD38" )
    types <- c( "CD4", "CD8", "B cell" )
    built <- function( sign ) {
        antigens <- gsub( "_", sign, markers, fixed = TRUE )
        panel <- panel.of( antigens )
        map <- panel.channel.map( panel$antigen, panel, sign )
        expect_true( all( types %in% gateable.populations( map, panel )$cell_type ) )
        model <- build.gating.model( plan.populations( types, map, panel ), map, panel )
        dyes <- stats::setNames( panel$dye, panel$antigen )
        lapply( model$gate.definitions, function( g ) list( g$gate.name, g$gate.type, g$algorithm, unname( dyes[ gate.channels( g ) ] ) ) )
    }
    usual <- built( "_" )
    for ( sign in c( "/", "-", "+", "|" ) ) expect_equal( built( sign ), usual )
    panel <- panel.of( gsub( "_", "/", markers, fixed = TRUE ) )
    expect_false( "CD8" %in% gateable.populations( panel$antigen, panel )$cell_type )
} )

test_that( "a model takes the markers of the data and keeps them in its file", {
    panel <- panel.of( c( "CD4/IgM", "CD3" ) )
    transforms <- stats::setNames( rep( list( list( id = 0, limits = c( 0, 1 ) ) ), 2L ), c( "CD4/IgM", "CD3" ) )
    gate <- list( gate.name = "T", gate.number = 1L, gate.type = "1dsep", gate.marker.x = "CD4/IgM", parent.popul = "root",
                  algorithm = "mixture", populations = list( T = list( label = "T", region = "above" ) ), gate.param = list() )
    setup <- list( ap = list( transform.params = transforms ), fcs.channel.map = panel.channel.map( panel$antigen, panel, "/" ),
                   fcs.expr.data = matrix( 0, 1, 2, dimnames = list( NULL, names( transforms ) ) ) )
    model <- prepare.model( new.agmodel( list( gate ), transforms = transforms ), setup )$model
    expect_equal( model$channel.map[ c( "CD4/IgM", "CD3" ) ], list( `CD4/IgM` = "CD4_IgM", CD3 = "CD3" ) )
    file <- tempfile( fileext = ".agmodel" )
    write.agmodel( model, file, panel )
    expect_equal( suppressMessages( read.agmodel( file, panel ) )$gate.definitions[[ 1L ]]$gate.marker.x, "CD4/IgM" )
    # On another fluorophore, and with another sign.
    other <- panel
    other$dye <- paste0( "Other ", other$dye )
    other$antigen[ 2L ] <- "CD4-IgM"
    expect_equal( suppressMessages( read.agmodel( file, other ) )$gate.definitions[[ 1L ]]$gate.marker.x, "CD4-IgM" )
} )
