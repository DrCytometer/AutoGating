workspace.xml <- '<?xml version="1.0" encoding="UTF-8"?>
<Workspace version="20.0" flowJoVersion="10.10.0" xmlns:gating="http://www.isac-net.org/std/Gating-ML/v2.0/gating" xmlns:data-type="http://www.isac-net.org/std/Gating-ML/v2.0/datatypes">
<SampleList><Sample>
<Keywords><Keyword name="$P1N" value="FSC-A"/><Keyword name="$P2N" value="SSC-A"/><Keyword name="$P3N" value="Comp-BV421-A"/><Keyword name="$P3S" value="CD3"/></Keywords>
<SampleNode name="s1.fcs" sampleID="1" count="1000"><Subpopulations>
<Population name="Cells" count="800"><Gate gating:id="g1"><gating:PolygonGate eventsInside="1">
<gating:dimension><data-type:fcs-dimension data-type:name="FSC-A"/></gating:dimension>
<gating:dimension><data-type:fcs-dimension data-type:name="SSC-A"/></gating:dimension>
<gating:vertex><gating:coordinate data-type:value="50000"/><gating:coordinate data-type:value="10000"/></gating:vertex>
<gating:vertex><gating:coordinate data-type:value="200000"/><gating:coordinate data-type:value="10000"/></gating:vertex>
<gating:vertex><gating:coordinate data-type:value="200000"/><gating:coordinate data-type:value="150000"/></gating:vertex>
</gating:PolygonGate></Gate><Subpopulations>
<Population name="T/cells" count="300"><Gate gating:id="g2"><gating:RectangleGate eventsInside="1">
<gating:dimension gating:min="2000"><data-type:fcs-dimension data-type:name="Comp-BV421-A"/></gating:dimension>
</gating:RectangleGate></Gate></Population>
</Subpopulations></Population>
</Subpopulations></SampleNode></Sample></SampleList></Workspace>'

test_that( "a FlowJo workspace imports as gates with their shapes as drawn", {
    path <- tempfile( fileext = ".wsp" )
    writeLines( workspace.xml, path )
    ws <- read.flowjo.workspace( path )
    src <- fj.default.source( ws )
    expect_equal( fj.gated.parameters( src ), c( "FSC-A", "SSC-A", "Comp-BV421-A" ) )
    panel <- data.frame( dye = c( "FSC-A", "SSC-A", "BV421-A" ), antigen = c( "FSC-A", "SSC-A", "CD3" ),
                         type = c( "scatter", "scatter", "lineage" ) )
    lin <- list( id = 0L, scale.t = 262144, linear.a = 0 )
    exp <- fj.experiment( panel, list( `FSC-A` = lin, `SSC-A` = lin, CD3 = lin ) )
    al <- align.flowjo.parameters( fj.gated.parameters( src ), src$labels, exp, ws$affixes )
    expect_equal( al$channel, c( "FSC-A", "SSC-A", "CD3" ) )
    res <- fj.build.gate.definitions( src, stats::setNames( al$channel, al$parameter ), exp )
    g <- gates.by.name( res$gate.definitions )
    expect_named( g, c( "Cells", "T∕cells" ) )
    expect_equal( g$Cells$gate.type, "free" )
    expect_equal( g$Cells$proposed.algorithm, "cells" )
    expect_equal( g[[ 2 ]]$gate.type, "1dsep" )
    expect_equal( g[[ 2 ]]$populations[[ 1 ]]$region, "above" )
    expect_equal( g[[ 2 ]]$proposed.algorithm, "mixture" )
    expect_equal( g[[ 2 ]]$template[[ 1 ]]$range[ 1 ], 2000 / 262144 )
    set.seed( 1 )
    data <- cbind( `FSC-A` = stats::runif( 2000, 0.3, 0.7 ), `SSC-A` = stats::runif( 2000, 0.1, 0.4 ),
                   CD3 = c( stats::rnorm( 1400, 0, 0.002 ), stats::rnorm( 600, 0.05, 0.005 ) ) )
    conv <- convert.imported.gates( res$gate.definitions, data, exp$transforms )
    expect_true( all( vapply( conv$gate.definitions, function( x ) x$algorithm != "imported", logical( 1 ) ) ) )
    expect_equal( nrow( conv$proposals ), 2L )
} )

time.workspace.xml <- sub( '</Subpopulations></Population>\n</Subpopulations></SampleNode>',
    '</Subpopulations></Population>\n</Subpopulations></Population></Subpopulations></SampleNode>',
    sub( '<Subpopulations>\n<Population name="Cells"', paste0( '<Subpopulations>\n',
        '<Population name="Time Gate" count="950"><Gate gating:id="g0"><gating:RectangleGate eventsInside="1">\n',
        '<gating:dimension gating:min="0" gating:max="90000"><data-type:fcs-dimension data-type:name="Time"/></gating:dimension>\n',
        '<gating:dimension gating:min="0" gating:max="262144"><data-type:fcs-dimension data-type:name="SSC-A"/></gating:dimension>\n',
        '</gating:RectangleGate></Gate><Subpopulations>\n<Population name="Cells"' ),
        sub( '<Keyword name="$P3N"', '<Keyword name="$P4N" value="Time"/><Keyword name="$P3N"', workspace.xml, fixed = TRUE ),
        fixed = TRUE ), fixed = TRUE )

test_that( "a gate on time is skipped and the gates below it start from its parent", {
    path <- tempfile( fileext = ".wsp" )
    writeLines( time.workspace.xml, path )
    ws <- read.flowjo.workspace( path )
    src <- fj.default.source( ws )
    lin <- list( id = 0L, scale.t = 262144, linear.a = 0 )
    for ( with.time in c( TRUE, FALSE ) ) {
        panel <- data.frame( dye = c( "FSC-A", "SSC-A", "Time", "BV421-A" ),
                             antigen = c( "FSC-A", "SSC-A", "Time", "CD3" ),
                             type = c( "scatter", "scatter", "time", "lineage" ) )
        if ( !with.time ) panel <- panel[ panel$type != "time", ]
        exp <- fj.experiment( panel, list( `FSC-A` = lin, `SSC-A` = lin, CD3 = lin ) )
        al <- align.flowjo.parameters( fj.gated.parameters( src ), src$labels, exp, ws$affixes )
        res <- fj.build.gate.definitions( src, stats::setNames( al$channel, al$parameter ), exp )
        g <- gates.by.name( res$gate.definitions )
        expect_named( g, c( "Cells", "T\u2215cells" ) )
        expect_null( g$Cells$parent.gate )
        expect_equal( names( res$plan$skipped ), "Time Gate" )
        expect_length( res$plan$dropped, 0L )
        expect_match( fj.plan.messages( res$plan ), "^Skipped 'Time Gate'" )
    }
} )

test_that( "an import that leaves no gate stops with the reasons", {
    path <- tempfile( fileext = ".wsp" )
    writeLines( workspace.xml, path )
    panel <- data.frame( dye = "BV421-A", antigen = "CD3", type = "lineage" )
    fcs.setup <- list( fcs.panel = panel, ap = list( transform.params = list( CD3 = list( id = 0L, scale.t = 262144, linear.a = 0 ) ) ) )
    expect_error( suppressMessages( import.flowjo.workspace( path, fcs.setup, list() ) ),
                  "No gates could be imported.*Dropped 'Cells'" )
} )

box.piece <- function( x0, x1, y0, y1 ) list( shape = list( boundary = rect.polygon( x0, x1, y0, y1 ) ) )

test_that( "a sibling layout keeps a parameter that separates no two shapes", {
    plan <- fj.quadrant.layout( list( box.piece( 0.35, 0.8, 0.25, 0.7 ), box.piece( 0.05, 0.3, 0.05, 0.7 ) ) )
    expect_equal( plan$gate.type, "2dsep" )
    expect_equal( plan$regions, c( "x+y+", "x-y-|x-y+" ) )
} )

test_that( "sibling shapes keep an axis whose edges leave out events", {
    set.seed( 2 )
    n <- 6000
    kind <- sample( 0:2, n, replace = TRUE, prob = c( 0.6, 0.35, 0.05 ) )
    data <- cbind( CD16 = ifelse( kind == 1, stats::rnorm( n, 0.75, 0.05 ), stats::rnorm( n, 0.2, 0.05 ) ),
                   SSC = ifelse( kind == 0, stats::rnorm( n, 0.15, 0.04 ), stats::rnorm( n, 0.7, 0.06 ) ) )
    drawn <- function( neut, eos ) list( gate.name = "Gran", gate.type = "2dsep", gate.marker.x = "CD16",
        gate.marker.y = "SSC", algorithm = "imported",
        populations = list( Neut = list( region = "x+y+" ), Eos = list( region = "x-y+" ) ),
        template = list( Neut = list( shape.channels = c( "CD16", "SSC" ), boundary = neut ),
                         Eos = list( shape.channels = c( "CD16", "SSC" ), boundary = eos ) ) )
    expect_null( fj.separating.axis.dropped( drawn( rect.polygon( 0.55, 1, 0.4, 1 ),
                                                    rect.polygon( 0, 0.45, 0.5, 1 ) ), data ) )
    whole <- drawn( rect.polygon( 0.55, 1, -0.2, 1.2 ), rect.polygon( -0.2, 0.45, -0.2, 1.2 ) )
    expect_identical( fj.separating.axis.dropped( whole, data ), "y" )
    one <- fj.without.axis( whole, "y" )
    expect_equal( c( one$gate.type, one$gate.marker.x ), c( "1dsep", "CD16" ) )
    expect_equal( vapply( one$populations, `[[`, "", "region" ), c( Neut = "above", Eos = "below" ) )
} )
