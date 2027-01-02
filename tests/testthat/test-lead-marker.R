# The marker that leads the macrophage gate.

channel.map <- function( markers ) stats::setNames( as.list( markers ), markers )
panel <- function( ... ) channel.map( c( "CD45", "CD3", "CD19", "CD11b", "Ly6G", "Ly6C", ... ) )
macrophage.model <- function( map, types = c( "Macrophage", "Monocyte" ) )
    suppressMessages( build.gating.model( plan.populations( types, map, species = "mouse" ), map, species = "mouse" ) )
macrophage.cells <- function( fit ) fit$result$events[[ macrophage.gate( fit$model$gate.definitions )$gate.name ]]$Macrophage
macrophage.cuts <- function( fit ) fit$result$boundaries[[ macrophage.gate( fit$model$gate.definitions )$gate.name ]]$Macrophage$tissue.cuts
macrophage.gate <- function( defs ) Filter( function( g ) "Macrophage" %in% names( g$populations ), defs )[[ 1L ]]

# T cells, B cells, neutrophils, other CD11b+ cells and macrophages.
cells <- function( levels, n = c( 2000, 2000, 1000, 2000, 1500 ), markers = character( 0 ) ) {
    set.seed( 1 )
    means <- rbind( CD45 = c( .7, .7, .7, .7, .7 ), CD3 = c( .7, .2, .2, .2, .2 ), CD19 = c( .2, .7, .2, .2, .2 ),
                    CD11b = c( .2, .2, .7, .6, .6 ), Ly6G = c( .2, .2, .7, .2, .2 ), Ly6C = c( .2, .2, .4, .7, .2 ), do.call( rbind, levels ) )
    x <- sapply( rownames( means ), function( m ) rnorm( sum( n ), rep( means[ m, ], n ), 0.04 ) )
    list( x = x, mac = which( rep( 1:5, n ) == 5L ) )
}
trained <- function( map, d ) {
    checked <- suppressMessages( backgate( macrophage.model( map ), d$x ) )
    gate <- macrophage.gate( checked$model$gate.definitions )
    list( gate = gate, found = checked$result$events[[ gate$gate.name ]]$Macrophage, model = checked$model )
}

test_that( "the marker that divides the cells best leads, the classical ones second", {
    map <- panel( "CD64", "F4/80", "CD206" )
    low <- rep( .2, 5 )
    d <- cells( list( CD64 = c( low[ 1:4 ], .3 ), `F4/80` = low, CD206 = c( low[ 1:4 ], .7 ) ) )
    fit <- trained( map, d )
    expect_equal( c( fit$gate$gate.marker.x, fit$gate$gate.marker.y, fit$gate$gate.param$lead$marker ), c( "CD206", "CD64", "CD206" ) )
    expect_gt( mean( d$mac %in% fit$found ), 0.9 )
    expect_gt( mean( fit$found %in% d$mac ), 0.95 )

    d <- cells( list( CD64 = low, `F4/80` = c( low[ 1:4 ], .7 ), CD206 = low ) )
    fit <- trained( map, d )
    expect_equal( fit$gate$gate.param$lead$marker, "F4/80" )
    expect_gt( mean( d$mac %in% fit$found ), 0.9 )
} )

test_that( "the choice is kept when the gates are trained again", {
    map <- panel( "CD64", "F4/80" )
    low <- rep( .2, 5 )
    first <- trained( map, cells( list( CD64 = low, `F4/80` = c( low[ 1:4 ], .7 ) ) ) )
    other <- cells( list( CD64 = c( low[ 1:4 ], .7 ), `F4/80` = low ) )
    again <- suppressMessages( backgate( first$model, other$x ) )$model$gate.definitions
    expect_equal( macrophage.gate( again )$gate.marker.x, "F4/80" )
} )

test_that( "without two groups the gate needs CD64 and F4/80, or is led by the classical marker", {
    low <- rep( .2, 5 )
    fit <- trained( panel( "CD64", "F4/80" ), cells( list( CD64 = low, `F4/80` = low ) ) )
    expect_equal( fit$gate$gate.param$lead$marker, "both" )
    fit <- trained( panel( "CD64", "CD206" ), cells( list( CD64 = low, CD206 = low ) ) )
    expect_equal( fit$gate$gate.marker.x, "CD64" )
} )

test_that( "the higher fraction decides between markers that divide the cells about equally", {
    compared <- data.frame( marker = c( "CD64", "F4/80", "CD206" ), tissue = "", dip = c( .05, .045, .01 ), p = 0, fraction = c( .2, .4, .9 ), together = 4 )
    expect_equal( best.lead.marker( compared ), "F4/80" )
    compared$p <- 1
    expect_true( is.na( best.lead.marker( compared ) ) )
    expect_true( is.na( best.lead.marker( NULL ) ) )
} )

test_that( "the second marker divides two groups, and takes nothing from one", {
    set.seed( 1 )
    expect_lt( abs( threshold.parted( c( rnorm( 800, 0.3, 0.03 ), rnorm( 800, 0.6, 0.03 ) ) ) - 0.45 ), 0.05 )
    one <- rexp( 3000, 10 ) + rnorm( 3000, 0.1, 0.03 )
    expect_gt( mean( one > threshold.parted( one ) ), 0.95 )
} )

test_that( "a human panel, or one with a single marker, has no marker to choose", {
    expect_null( macrophage.gate( macrophage.model( panel( "F4/80" ) )$gate.definitions )$gate.param$lead )
    human <- suppressMessages( build.gating.model( plan.populations( "B cell", channel.map( c( "CD45", "CD3", "CD19", "CD14", "CD64", "CD206" ) ) ),
                                                   channel.map( c( "CD45", "CD3", "CD19", "CD14", "CD64", "CD206" ) ) ) )
    expect_false( any( vapply( human$gate.definitions, function( g ) is.list( g$gate.param$lead ), logical( 1 ) ) ) )
} )

test_that( "Siglec F+ cells without CD64 are kept out of the macrophages", {
    map <- panel( "CD64", "F4/80", "Siglec F" )
    plan <- plan.populations( c( "Macrophage", "Eosinophil" ), map, species = "mouse" )
    expect_equal( plan$gate_markers[ plan$cell_type %in% "Non-eosinophil" ], "any CD64+;Siglec F-" )
    gates <- suppressMessages( build.gating.model( plan, map, species = "mouse" ) )$gate.definitions
    g <- Filter( function( g ) "Non-eosinophil" %in% names( g$populations ), gates )[[ 1L ]]
    region <- strsplit( g$populations[[ "Non-eosinophil" ]]$region, "|", fixed = TRUE )[[ 1L ]]
    left.out <- if ( g$gate.marker.x == "CD64" ) "x-y+" else "x+y-"
    expect_setequal( region, setdiff( ag.quadrant.regions, left.out ) )
} )

test_that( "a marker with one peak does not lead because a tissue has many cells", {
    set.seed( 1 )
    x <- cbind( CD64 = c( rnorm( 9000, 0.2, 0.05 ), rnorm( 9000, 0.3, 0.05 ) ), `F4/80` = rnorm( 18000, 0.3, 0.05 ) )
    compared <- compare.lead.markers( x, c( CD64 = "CD64", `F4/80` = "F4/80" ) )
    compared$p <- 0.001
    expect_true( is.na( best.lead.marker( compared ) ) )
    compared$together <- c( 4, 1 )
    expect_equal( best.lead.marker( compared ), "CD64" )
} )

# Lung: CD64 high, F4/80 dim macrophages; spleen: F4/80 bright, CD64 dim ones; blood: none.
tissue.cells <- function() {
    low <- rep( .2, 5 )
    lung <- cells( list( CD64 = c( low[ 1:4 ], .7 ), `F4/80` = low ) )
    spleen <- cells( list( CD64 = c( low[ 1:4 ], .3 ), `F4/80` = c( low[ 1:4 ], .7 ) ) )
    blood <- cells( list( CD64 = low, `F4/80` = low ), n = c( 2000, 2000, 1000, 2000, 0 ) )
    n <- c( nrow( lung$x ), nrow( spleen$x ), nrow( blood$x ) )
    list( x = rbind( lung$x, spleen$x, blood$x ), tissue = rep( c( "Lung", "Spleen", "Blood" ), n ),
          mac = c( lung$mac, n[ 1L ] + spleen$mac ) )
}

test_that( "a tissue whose macrophages the gate of all tissues misses has its own marker and cuts", {
    d <- tissue.cells()
    map <- panel( "CD64", "F4/80" )
    fit <- suppressMessages( backgate( macrophage.model( map ), d$x, tissue = d$tissue ) )
    gate <- macrophage.gate( fit$model$gate.definitions )
    expect_equal( gate$gate.param$lead$tissues, list( Lung = "CD64", Spleen = "F4/80" ) )
    cuts <- macrophage.cuts( fit )
    expect_equal( lapply( cuts, `[`, c( "tissue", "channel.x" ) ), list( list( tissue = "Lung", channel.x = "CD64" ) ) )
    expect_null( cuts[[ 1L ]]$threshold.y )      # F4/80 does not divide the lung macrophages
    found <- macrophage.cells( fit )
    for ( t in c( "Lung", "Spleen" ) ) {
        of <- which( d$tissue == t )
        expect_gt( mean( intersect( d$mac, of ) %in% found ), 0.9 )
        expect_gt( mean( intersect( found, of ) %in% d$mac ), 0.95 )
    }

    # A sample of one tissue takes its cuts from the model, and one of unknown tissue the shared ones.
    defs <- fit$model$gate.definitions
    alone <- function( t, mode = "fixed" ) run.gating( defs, d$x[ d$tissue == "Lung", ], reference = fit$result$boundaries, default.mode = mode, tissue = t )
    expect_equal( alone( "Lung" )$events[[ gate$gate.name ]]$Macrophage, intersect( found, which( d$tissue == "Lung" ) ) )
    expect_equal( alone( "Lung", "recalculate" )$boundaries[[ gate$gate.name ]]$Macrophage$tissue.cuts, cuts )
    shared <- lapply( fit$result$boundaries, lapply, function( e ) { e$tissue.cuts <- NULL; e } )
    expect_equal( alone( NULL )$events[[ gate$gate.name ]], run.gating( defs, d$x[ d$tissue == "Lung", ], reference = shared )$events[[ gate$gate.name ]] )
} )

test_that( "only tissues whose macrophages the gate of all tissues misses have cuts of their own", {
    low <- rep( .2, 5 )
    high <- c( low[ 1:4 ], .7 )
    lung <- cells( list( CD64 = high, `F4/80` = low ) )$x
    with.cuts <- function( liver ) {
        fit <- suppressMessages( backgate( macrophage.model( panel( "CD64", "F4/80" ) ), rbind( lung, liver ), tissue = rep( c( "Lung", "Liver" ), each = nrow( lung ) ) ) )
        vapply( macrophage.cuts( fit ), `[[`, "", "tissue" )
    }
    expect_length( with.cuts( cells( list( CD64 = c( low[ 1:4 ], .6 ), `F4/80` = low ) )$x ), 0L )
    # F4/80 of the liver macrophages sets a cut above that of the lung macrophages.
    expect_equal( with.cuts( cells( list( CD64 = high, `F4/80` = high ) )$x ), "Lung" )
} )

test_that( "events of one tissue, or without a tissue, have one gate", {
    d <- cells( list( CD64 = c( rep( .2, 4 ), .7 ), `F4/80` = rep( .2, 5 ) ) )
    for ( t in list( NULL, rep( "Lung", nrow( d$x ) ), rep( "", nrow( d$x ) ) ) ) {
        fit <- suppressMessages( backgate( macrophage.model( panel( "CD64", "F4/80" ) ), d$x, tissue = t ) )
        expect_null( macrophage.cuts( fit ) )
    }
} )

test_that( "the cuts of a tissue follow the channels, the scales and the file of a model", {
    gate <- list( gate.name = "Macrophage", gate.type = "2dsep", gate.marker.x = "CD64", gate.marker.y = "F4/80",
                  populations = list( Macrophage = list( label = "Macrophage", region = "x+y+" ) ) )
    entry <- list( threshold.x = .5, threshold.y = .5, region = "x+y+",
                   tissue.cuts = list( list( tissue = "Lung", channel.x = "CD206", channel.y = "CD64", threshold.x = .4, threshold.y = .3 ) ) )
    model <- list( gate.definitions = list( gate ), trained.boundaries = list( Macrophage = list( Macrophage = entry ) ) )
    renamed <- rename.model.channels( model, c( CD206 = "PE-A", CD64 = "APC-A" ) )
    expect_setequal( intersect( model.channels( renamed ), c( "PE-A", "APC-A" ) ), c( "PE-A", "APC-A" ) )
    expect_equal( renamed$trained.boundaries$Macrophage$Macrophage$tissue.cuts[[ 1L ]]$channel.x, "PE-A" )
    expect_equal( entry.from.json( jsonlite::fromJSON( jsonlite::toJSON( entry.to.json( entry ), auto_unbox = TRUE ), simplifyVector = FALSE ) )$tissue.cuts, entry$tissue.cuts )
    to <- function( top ) lapply( list( CD64 = 1, `F4/80` = 1, CD206 = 1 ), function( x ) list( id = 0L, scale.t = top, linear.a = 0 ) )
    moved <- remap.boundaries( list( gate ), model$trained.boundaries, to( 1 ), to( 2 ) )$boundaries$Macrophage$Macrophage$tissue.cuts[[ 1L ]]
    expect_equal( unlist( moved[ c( "threshold.x", "threshold.y" ) ] ), c( threshold.x = .2, threshold.y = .15 ), tolerance = 1e-6 )
    x <- cbind( CD64 = c( .35, .2, .6 ), `F4/80` = c( .1, .9, .6 ), CD206 = c( .6, .6, .1 ) )
    inside <- function( t, data = x ) population.masks( gate, model$trained.boundaries$Macrophage, data, tissue = t )$Macrophage
    expect_equal( inside( "Lung" ), c( TRUE, FALSE, FALSE ) )
    expect_equal( inside( "Spleen" ), c( FALSE, FALSE, TRUE ) )
    expect_equal( inside( c( "Lung", "Spleen", "Spleen" ) ), c( TRUE, FALSE, TRUE ) )
    expect_equal( inside( "Lung", x[ , 1:2 ] ), c( FALSE, FALSE, TRUE ) )      # CD206 is not in the data
} )

test_that( "figures show the cuts of a tissue", {
    gate <- list( gate.name = "Macrophage", gate.type = "2dsep", gate.marker.x = "F4/80", gate.marker.y = "CD64",
                  populations = list( Macrophage = list( label = "Macrophage", region = "x+y+" ) ) )
    entries <- list( Macrophage = list( threshold.x = .5, threshold.y = .6, region = "x+y+",
                     tissue.cuts = list( list( tissue = "Lung", channel.x = "CD64", channel.y = "F4/80", threshold.x = .4, threshold.y = .3 ) ) ) )
    drawn <- function( tissue ) gate.annotations( gate, entries, c( "F4/80", "CD64" ), c( 0, 1 ), c( 0, 1 ), tissue )
    lung <- drawn( c( "Lung", "Spleen" ) )
    expect_equal( lung$paths$x, c( .3, .3, 1 ) )
    expect_equal( lung$paths$y, c( 1, .4, .4 ) )
    expect_equal( lung$lines$at, c( .5, .6 ) )
    expect_equal( nrow( drawn( "Spleen" )$paths ), 0L )
    entries$Macrophage$tissue.cuts[[ 1L ]]$threshold.y <- NULL
    one <- drawn( "Lung" )
    expect_equal( one$paths$y, c( 1, .4, .4 ) )
    expect_equal( one$paths$x, c( 0, 0, 1 ) )
    local <- gate.in.tissue( gate, entries, "Lung" )
    expect_equal( local$gate.def$gate.marker.x, "CD64" )
    expect_equal( local$boundary$Macrophage$threshold.x, .4 )
    expect_null( gate.in.tissue( gate, entries, "Spleen" ) )
} )

test_that( "macrophages are gated without T cells, B cells and neutrophils", {
    low <- rep( .2, 5 )
    for ( markers in list( c( "CD64", "F4/80" ), c( "CD64", "F4/80", "Siglec F" ) ) ) {
        map <- do.call( panel, as.list( markers ) )
        d <- cells( list( CD64 = c( .7, low[ 2:4 ], .7 ), `F4/80` = c( .7, low[ 2:4 ], .7 ), `Siglec F` = low ) )
        fit <- suppressMessages( backgate( macrophage.model( map ), d$x ) )
        found <- macrophage.cells( fit )
        expect_gt( mean( d$mac %in% found ), 0.9 )
        expect_lt( mean( found <= 5000 ), 0.01 )         # the T cells, as bright, the B cells and the neutrophils
    }
} )
