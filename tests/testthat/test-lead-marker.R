# The marker that leads the macrophage gate.

channel.map <- function( markers ) stats::setNames( as.list( markers ), markers )
panel <- function( ... ) channel.map( c( "CD45", "CD3", "CD19", "CD11b", "Ly6G", "Ly6C", ... ) )
macrophage.model <- function( map, types = c( "Macrophage", "Monocyte" ) )
    suppressMessages( build.gating.model( plan.populations( types, map, species = "mouse" ), map, species = "mouse" ) )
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
