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

test_that( "a viability gate stays on the viability dye when few cells are dead", {
    set.seed( 3 )
    data <- cbind( Viability = c( stats::rnorm( 4985, 0.2, 0.03 ), stats::rnorm( 15, 0.8, 0.03 ) ), `SSC-A` = c( stats::rnorm( 4990, 0.4, 0.08 ), rep( 0.9, 10 ) ) )
    live <- list( gate.name = "Live", gate.type = "2dsep", gate.marker.x = "Viability", gate.marker.y = "SSC-A", algorithm = "imported",
                  populations = list( Live = list( region = "x-y-" ) ),
                  template = list( Live = list( shape.channels = c( "Viability", "SSC-A" ), boundary = rect.polygon( 0, 0.5, 0, 0.8 ) ) ) )
    expect_identical( fj.separating.axis.dropped( live, data ), "y" )
} )

shape.piece <- function( name, boundary, chans = c( "PE", "APC" ) )
    list( pop = list( key = name, name = name ), channels = chans, signs = c( "+", "+" ), singlets = FALSE,
          notes = character( 0 ), shape = list( shape.channels = chans, boundary = boundary ) )

group.regions <- function( pieces ) {
    groups <- fj.group.siblings( pieces, TRUE )
    lapply( groups, function( g ) stats::setNames( fj.plan.gate( g )$regions,
                                                   vapply( g, function( p ) p$pop$name, "" ) ) )
}

test_that( "single-marker siblings keep their double positives", {
    out <- group.regions( list( shape.piece( "CD25+", rect.polygon( 0.45, 1, -0.02, 1 ) ),
                                shape.piece( "CD69+", rect.polygon( -0.02, 1, 0.5, 1 ) ) ) )
    expect_equal( out, list( c( `CD25+` = "x+y-|x+y+", `CD69+` = "x-y+|x+y+" ) ) )
} )

test_that( "overlapping quadrant siblings form one gate", {
    l.shape <- rbind( c( -0.02, -0.02 ), c( 1, -0.02 ), c( 1, 0.31 ), c( 0.416, 0.31 ), c( 0.416, 1 ),
                      c( -0.02, 1 ), c( -0.02, -0.02 ) )
    out <- group.regions( list( shape.piece( "Tnaive", rect.polygon( 0.416, 1, 0.31, 1 ) ),
                                shape.piece( "Tcm", rect.polygon( -0.02, 0.416, 0.31, 1 ) ),
                                shape.piece( "Tem", rect.polygon( -0.02, 0.416, -0.02, 0.31 ) ),
                                shape.piece( "Temra", rect.polygon( 0.416, 1, -0.02, 0.31 ) ),
                                shape.piece( "Memory", l.shape ) ) )
    expect_equal( out, list( c( Tnaive = "x+y+", Tcm = "x-y+", Tem = "x-y-", Temra = "x+y-",
                                Memory = "x-y-|x+y-|x-y+" ) ) )
} )

test_that( "a shape with another edge goes to its own gate", {
    out <- group.regions( list( shape.piece( "PD1+", rect.polygon( -0.02, 1, 0.39, 1 ) ),
                                shape.piece( "CXCR5+", rect.polygon( 0.4, 1, -0.02, 1 ) ),
                                shape.piece( "gcTfh", rect.polygon( 0.4, 1, 0.669, 1 ) ),
                                shape.piece( "mTfh", rect.polygon( 0.4, 1, -0.02, 0.669 ) ) ) )
    expect_equal( out, list( c( `PD1+` = "x-y+|x+y+" ),
                             c( `CXCR5+` = "x+y-|x+y+", gcTfh = "x+y+", mTfh = "x+y-" ) ) )
} )

test_that( "scatter siblings apart on one channel become a 1dsep gate", {
    scatter <- function( name, b ) {
        p <- shape.piece( name, b, c( "FSC-A", "SSC-A" ) )
        p$signs <- c( NA_character_, NA_character_ )
        p
    }
    groups <- fj.group.siblings( list( scatter( "Mono", rect.polygon( 0.2, 0.8, 0.35, 0.7 ) ),
                                       scatter( "Other", rect.polygon( 0.15, 0.7, 0.05, 0.33 ) ) ), TRUE )
    expect_length( groups, 1L )
    plan <- fj.plan.gate( groups[[ 1L ]] )
    expect_equal( plan[ c( "gate.type", "sep", "regions" ) ],
                  list( gate.type = "1dsep", sep = 2L, regions = c( "above", "below" ) ) )
    apart <- fj.group.siblings( list( scatter( "A", rect.polygon( 0.2, 0.8, 0.2, 0.7 ) ),
                                      scatter( "B", rect.polygon( 0.3, 0.9, 0.3, 0.8 ) ) ), TRUE )
    expect_length( apart, 2L )
    expect_equal( fj.plan.gate( apart[[ 1L ]] )$gate.type, "free" )
} )

drawn.gate <- function( name, type, x, y, shapes, regions, parent = NULL, parent.pop = "root" ) {
    chans <- c( x, y )
    template <- lapply( names( shapes ), function( p ) {
        s <- shapes[[ p ]]
        if ( is.numeric( s ) && !is.matrix( s ) )
            list( shape.channels = x, range = s, boundary = rect.polygon( s[ 1L ], s[ 2L ] ) )
        else list( shape.channels = chans, boundary = s )
    } )
    names( template ) <- names( shapes )
    pops <- lapply( names( shapes ), function( p ) list( label = p, label.pos = 1L, region = regions[[ p ]] ) )
    names( pops ) <- names( shapes )
    g <- list( gate.name = name, gate.type = type, gate.marker.x = x )
    g[ "gate.marker.y" ] <- list( y )
    g[ "parent.gate" ] <- list( parent )
    c( g, list( parent.popul = parent.pop, sep.axis = "x", algorithm = "imported", proposal.rule = "fraction",
                gate.param = list(), populations = pops, template = template ) )
}

test_that( "a gate repeating the gate above it is reported", {
    top <- drawn.gate( "Q", "2dsep", "A", "B", list( PP = rect.polygon( 0.5, 1, 0.4, 1 ), NN = rect.polygon( 0, 0.5, 0, 0.4 ) ),
                       list( PP = "x+y+", NN = "x-y-" ) )
    again <- drawn.gate( "Q again", "2dsep", "A", "B",
                         list( PP2 = rect.polygon( 0.51, 1, 0.41, 1 ), NN2 = rect.polygon( 0, 0.51, 0, 0.41 ) ),
                         list( PP2 = "x+y+", NN2 = "x-y-" ), "Q", "PP" )
    other <- drawn.gate( "Q other", "2dsep", "A", "B", list( P3 = rect.polygon( 0.7, 1, 0.4, 1 ) ),
                         list( P3 = "x+y+" ), "Q", "PP" )
    defs <- list( top, again, other )
    expect_identical( fj.repeated.ancestor( again, defs ), "Q" )
    expect_null( fj.repeated.ancestor( other, defs ) )
    expect_null( fj.repeated.ancestor( top, defs ) )
} )

test_that( "siblings with two edges offer three-component cuts", {
    pos <- drawn.gate( "M+", "1dsep", "M", NULL, list( `M+` = c( 0.35, 1 ) ), list( `M+` = "above" ), "Sub", "Sub" )
    bright <- drawn.gate( "M++", "1dsep", "M", NULL, list( `M++` = c( 0.65, 1 ) ), list( `M++` = "above" ), "Sub", "Sub" )
    expect_equal( fj.three.component.cuts( pos, list( pos, bright ) ), list( M = "lower" ) )
    expect_equal( fj.three.component.cuts( bright, list( pos, bright ) ), list( M = "upper" ) )
    expect_equal( fj.three.component.cuts( bright, list( bright ) ), list() )
} )

test_that( "tail is kept unless a mixture agrees clearly better", {
    expect_equal( fj.pick.fit( c( tail = 0.80, mixture = 0.84 ) ), "tail" )
    expect_equal( fj.pick.fit( c( tail = 0.80, mixture = 0.86 ) ), "mixture" )
    fit <- c( `tail|tail` = 0.70, `tail|mixture` = 0.90, `mixture|tail` = 0.72, `mixture|mixture` = 0.93 )
    expect_equal( fj.pick.fit( fit ), c( "tail", "mixture" ) )
    agree <- fj.axis.agreements( fit, c( "tail", "mixture" ) )
    expect_equal( agree[[ 1L ]], list( tail = 0.90, tail.label = "tail", mixture = 0.93, label = "mixture" ) )
    expect_equal( agree[[ 2L ]], list( tail = 0.70, tail.label = "tail", mixture = 0.90, label = "mixture" ) )
    expect_equal( fj.pick.fit( c( `|tail` = 0.6, `|mixture` = 0.7 ) ), c( "", "mixture" ) )
} )

test_that( "a scatter shape that cuts no debris becomes a threshold gate", {
    set.seed( 8 )
    data <- rbind( cbind( FSC = stats::rnorm( 6000, 0.45, 0.06 ), SSC = stats::rnorm( 6000, 0.2, 0.04 ) ),
                   cbind( FSC = stats::rnorm( 3000, 0.5, 0.06 ), SSC = stats::rnorm( 3000, 0.55, 0.06 ) ) )
    nk <- drawn.gate( "NK", "free", "FSC", "SSC", list( NK = rect.polygon( 0.2, 0.75, 0.05, 0.35 ) ),
                      list( NK = "inside" ) )
    nk$gate.number <- 1L
    nk$proposal.rule <- NULL
    nk$proposed.algorithm <- "cells"
    conv <- convert.imported.gates( list( nk ), data )
    g <- conv$gate.definitions[[ 1L ]]
    expect_equal( c( g$gate.type, g$gate.marker.x, g$gate.marker.y, g$sep.axis ), c( "1dsep", "SSC", "FSC", "y" ) )
    expect_equal( g$populations$NK$region, "below" )
    expect_true( g$algorithm %in% c( "tail", "mixture" ) )
    expect_equal( conv$proposals$imported.type, "free" )
} )

imported <- function( gate, number, parent.gate = NULL, parent.popul = "root" ) {
    gate$gate.number <- number
    gate[ "parent.gate" ] <- list( parent.gate )
    gate$parent.popul <- parent.popul
    gate$algorithm <- "imported"
    gate$proposal.rule <- "fraction"
    gate$proposed.algorithm <- "tail"
    gate
}

test_that( "a marker most of the parent carries is replicated from a population above", {
    set.seed( 9 )
    cells <- function( n, a, b, c ) cbind( A = stats::rnorm( n, a, 0.04 ), B = stats::rnorm( n, b, 0.04 ),
                                           C = stats::rnorm( n, c, 0.04 ) )
    data <- rbind( cells( 4000, 0.2, 0.2, 0.2 ), cells( 4000, 0.7, 0.2, 0.7 ), cells( 1000, 0.7, 0.7, 0.7 ),
                   cells( 100, 0.2, 0.7, 0.7 ) )
    all <- rect.polygon( -0.2, 1, -0.2, 1 )
    defs <- list(
        imported( drawn.gate( "live", "1dsep", "C", "A", list( live = all ), list( live = "above" ) ), 1L ),
        imported( drawn.gate( "C", "1dsep", "C", "A", list( `C+` = rect.polygon( 0.45, 1, -0.2, 1 ) ),
                              list( `C+` = "above" ) ), 2L, "live", "live" ),
        imported( drawn.gate( "sub", "2dsep", "A", "B", list( `A+B+` = rect.polygon( 0.45, 1, 0.45, 1 ) ),
                              list( `A+B+` = "x+y+" ) ), 3L, "C", "C+" ) )
    r <- train.boundaries( defs, data )
    ctx <- gate.context( transforms = list() )
    up <- fj.upstream.reference( defs[[ 3L ]], "x", defs, data, r, "live/live", ctx )
    expect_equal( up$upstream1$population, "live/live" )
    expect_equal( up$upstream1$threshold, 0.45, tolerance = 0.1 )
    expect_null( fj.upstream.reference( defs[[ 3L ]], "y", defs, data, r, "live/live", ctx ) )
    g <- convert.imported.gates( defs, data )$gate.definitions[[ 3L ]]
    expect_equal( g$gate.param$algorithm.x, "replicate" )
    expect_equal( g$gate.param$replicate.x$algorithm, "mixture" )
} )

test_that( "a threshold can be calculated on one side of the other", {
    set.seed( 10 )
    data <- rbind( cbind( A = stats::rnorm( 2000, 0.2, 0.03 ), B = stats::rnorm( 2000, 0.2, 0.03 ) ),
                   cbind( A = stats::rnorm( 2000, 0.2, 0.03 ), B = stats::rnorm( 2000, 0.5, 0.03 ) ),
                   cbind( A = stats::rnorm( 9000, 0.7, 0.03 ), B = stats::rnorm( 9000, 0.8, 0.03 ) ) )
    g <- drawn.gate( "g", "2dsep", "A", "B", list( p = rect.polygon( 0.45, 1, 0.35, 1 ) ), list( p = "x+y+" ) )
    g$algorithm <- "mixture"
    g$gate.param <- list( algorithm.x = "mixture", algorithm.y = "mixture" )
    y <- function( d ) calculate.gate( data, d, gate.context( transforms = list() ) )[[ 1L ]]$threshold.y
    expect_gt( y( g ), 0.5 )
    g$gate.param$within.y <- "-"
    expect_equal( y( g ), 0.35, tolerance = 0.1 )
} )

test_that( "a shape around the double negatives covers three quadrants", {
    l <- rbind( c( 0.3, 0.6 ), c( 0.3, 0.8 ), c( 0.7, 0.8 ), c( 0.7, 0.4 ), c( 0.5, 0.4 ), c( 0.5, 0.6 ), c( 0.3, 0.6 ) )
    piece <- function( b ) list( shape = list( boundary = b ) )
    layout <- fj.corner.layout( piece( l ) )
    expect_equal( region.quadrants( layout$regions ), region.quadrants( "x+y-|x-y+|x+y+" ) )
    expect_equal( unname( layout$thresholds ), c( 0.5, 0.6 ), tolerance = 0.05 )
    expect_null( fj.corner.layout( piece( rect.polygon( 0.3, 0.7, 0.4, 0.8 ) ) ) )
} )

test_that( "a leaning shape that reaches below zero takes the side its cells lie on", {
    set.seed( 12 )
    n <- 6000
    kind <- sample( 0:3, n, replace = TRUE, prob = c( 0.6, 0.2, 0.1, 0.1 ) )
    marker <- function( positive ) ifelse( kind %in% positive, stats::rnorm( n, 0.5, 0.07 ), stats::rnorm( n, 0.02, 0.05 ) )
    data <- cbind( CD19 = marker( c( 1, 2 ) ), CD20 = marker( c( 1, 3 ) ) )
    leaning <- rbind( c( -0.03, 0.6 ), c( 0.6, -0.03 ), c( 0.9, 0.5 ), c( 0.5, 0.9 ), c( -0.03, 0.6 ) )
    convert <- function( shape, region, type = "2dsep" ) {
        g <- drawn.gate( "g", type, "CD19", "CD20", list( P = shape ), list( P = region ) )
        g$gate.number <- 1L
        g <- convert.imported.gates( list( g ), data )$gate.definitions[[ 1L ]]
        fit <- calculate.gate( data, g, gate.context( transforms = list() ) )
        list( gate = g, cells = population.masks( g, fit, data )$P )
    }
    out <- convert( leaning, "x-y-" )
    drawn <- inside.polygon( data[ , 1L ], data[ , 2L ], leaning )
    expect_equal( out$gate$populations$P$region, "x+y+" )
    expect_gt( 2 * sum( out$cells & drawn ) / ( sum( out$cells ) + sum( drawn ) ), 0.85 )
    expect_equal( convert( rect.polygon( -0.2, 0.25, -0.2, 0.25 ), "x-y-" )$gate$populations$P$region, "x-y-" )
    expect_equal( convert( rect.polygon( 0.25, 0.9, -0.2, 0.25 ), "x+y-" )$gate$populations$P$region, "x+y-" )

    region <- function( shape, region, type = "2dsep" )
        fj.drawn.side( drawn.gate( "g", type, "CD19", "CD20", list( P = shape ), list( P = region ) ),
                       data, c( CD19 = 0, CD20 = 0 ) )$populations$P$region
    # CD19+CD20- cells, drawn with a corner cut off.
    expect_equal( region( rbind( c( 0.2, -0.2 ), c( 0.9, -0.2 ), c( 0.9, 0.3 ), c( 0.35, 0.3 ), c( 0.2, 0.1 ) ),
                          "x-y-|x+y-|x+y+" ), "x+y-" )
    # Cells positive for either marker.
    either <- rbind( c( 0.25, -0.2 ), c( 0.9, -0.2 ), c( 0.9, 0.9 ), c( -0.2, 0.9 ), c( -0.2, 0.25 ), c( 0.25, 0.25 ) )
    expect_equal( region( either, "x+y-|x-y+|x+y+" ), "x+y-|x-y+|x+y+" )
    # A shape over both sides of CD20 says nothing about it.
    expect_equal( region( rect.polygon( 0.25, 0.9, -0.3, 1 ), "x+y-" ), "x+y-" )
    # One marker.
    expect_equal( region( c( -0.01, 0.2 ), "below", "1dsep" ), "below" )
    expect_equal( region( rbind( c( -0.01, 1 ), c( 0.35, -0.3 ), c( 1, -0.3 ), c( 1, 1 ) ), "below", "1dsep" ), "above" )
} )

test_that( "cells high on side scatter behind a debris cut take a threshold there", {
    set.seed( 11 )
    data <- rbind( cbind( FSC = stats::rnorm( 6000, 0.4, 0.05 ), SSC = stats::rnorm( 6000, 0.2, 0.03 ) ),
                   cbind( FSC = stats::rnorm( 2000, 0.45, 0.08 ), SSC = stats::rnorm( 2000, 0.5, 0.05 ) ) )
    mono <- drawn.gate( "Monocytes", "free", "FSC", "SSC", list( Monocytes = rect.polygon( 0.36, 0.9, 0.35, 0.9 ) ),
                        list( Monocytes = "inside" ) )
    mono$gate.number <- 1L
    mono$proposal.rule <- NULL
    mono$proposed.algorithm <- "cells"
    g <- convert.imported.gates( list( mono ), data )$gate.definitions[[ 1L ]]
    expect_equal( c( g$gate.type, g$gate.marker.x, g$algorithm ), c( "1dsep", "SSC", "mixture" ) )
    expect_equal( g$populations$Monocytes$region, "above" )
} )

test_that( "a three-component cut that moves with the number of events is not a candidate", {
    set.seed( 12 )
    v <- c( stats::rnorm( 3000, 0.2, 0.03 ), stats::rnorm( 3000, 0.5, 0.03 ), stats::rnorm( 3000, 0.8, 0.03 ) )
    v <- sample( v )
    expect_equal( fj.stable.three.component.cuts( c( "lower", "upper" ), v, v ), c( "lower", "upper" ) )
    expect_length( fj.stable.three.component.cuts( "lower", v, c( v, v ) / 2 ), 0L )
} )
