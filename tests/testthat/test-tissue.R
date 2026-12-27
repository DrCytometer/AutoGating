# Cell types of single tissues and the macrophages with little CD45.

channel.map <- function( markers ) stats::setNames( as.list( markers ), markers )
mouse.panel <- channel.map( c( "Viability", "CD45", "CD3", "CD19", "CD11b", "F4/80", "Ly6G", "CD206", "CD11c" ) )
human.panel <- channel.map( c( "Viability", "CD45", "CD3", "CD19", "CD14", "CD68", "HLA-DR", "CD206", "CD207" ) )
offered <- function( panel, species, tissue = NULL ) gateable.populations( panel, species = species, tissue = tissue )$cell_type

test_that( "tissues are read from file names", {
    found <- detect.tissue( c( "Brain_mouse_001.fcs", "WT/mouseSpleen 2.fcs", "mLN-3.fcs", "BATF_4.fcs", "Learning.fcs", NA ) )
    expect_setequal( names( found ), c( "Brain", "Spleen", "Lymph node" ) )
    expect_equal( found$Brain, "Brain_mouse_001.fcs" )
    expect_length( detect.tissue( "sample 1.fcs" ), 0L )
    expect_length( detect.tissue( character( 0 ) ), 0L )
} )

test_that( "tissue-resident cell types are offered for their tissue only", {
    expect_false( any( c( "Microglia", "DAM", "BAM" ) %in% offered( mouse.panel, "mouse" ) ) )
    expect_false( "Microglia" %in% offered( mouse.panel, "mouse", c( "Spleen", "Tissue" ) ) )
    expect_true( all( c( "Microglia", "DAM", "BAM" ) %in% offered( mouse.panel, "mouse", "Brain" ) ) )
    for ( tissue in list( NULL, "Spleen", "Brain" ) ) expect_true( "CD45low macrophage" %in% offered( mouse.panel, "mouse", tissue ) )
} )

test_that( "human macrophages are offered for any tissue but blood", {
    expect_false( "Macrophage" %in% offered( human.panel, "human" ) )
    expect_false( "Macrophage" %in% offered( human.panel, "human", "Blood" ) )
    for ( tissue in list( "Tissue", "Spleen", c( "Blood", "Liver" ) ) ) expect_true( "Macrophage" %in% offered( human.panel, "human", tissue ) )
    expect_equal( vapply( c( "Skin", "Liver" ), function( t ) "Langerhans cell" %in% offered( human.panel, "human", t ), TRUE ), c( Skin = TRUE, Liver = FALSE ) )
} )

test_that( "a cell type asked for by name is planned for any tissue", {
    expect_true( "Microglia" %in% plan.populations( "Microglia", mouse.panel, species = "mouse" )$cell_type )
} )

test_that( "the CD45 threshold is lowered for CD11b+ cells only", {
    set.seed( 1 )
    cd45  <- c( rnorm( 3000, 0.7, 0.04 ), rnorm( 400, 0.4, 0.03 ), rnorm( 300, 0.4, 0.03 ), rnorm( 2000, 0.1, 0.03 ) )
    cd11b <- c( rnorm( 2500, 0.15, 0.04 ), rnorm( 500, 0.7, 0.05 ), rnorm( 400, 0.7, 0.05 ), rnorm( 2300, 0.15, 0.04 ) )
    dim <- 3001:3400
    knots <- stepped.threshold( cd45, cd11b, threshold = 0.55, floor = 0.15 )
    inside <- cd45 > threshold.function( knots, 0.55 )( cd11b )
    expect_gt( mean( inside[ dim ] ), 0.98 )
    expect_equal( sum( inside[ 3401:5700 ] ), 0 )
    expect_null( stepped.threshold( cd45, rnorm( length( cd45 ), 0.2, 0.05 ), 0.55, 0.15 ) )
} )

test_that( "dim cells are cut from the others where both are there, and else below the other cells", {
    set.seed( 1 )
    others <- rnorm( 2000, 0.7, 0.05 )
    both <- threshold.separate( c( rnorm( 500, 0.4, 0.04 ), rnorm( 500, 0.7, 0.05 ) ), others )
    expect_gt( both, 0.48 )
    expect_lt( both, 0.62 )
    only <- rnorm( 500, 0.4, 0.04 )
    expect_gt( mean( only < threshold.separate( only, others ) ), 0.98 )
    expect_lt( mean( others < threshold.separate( others[ 1:500 ], others ) ), 0.05 )
} )

test_that( "a population of one tissue is left out of samples from other tissues", {
    expect_equal( lives.here( "Brain", c( "Brain", "Blood", "", "Brain;Spleen" ) ), c( TRUE, FALSE, TRUE, TRUE ) )
    expect_equal( lives.here( "Tissue", c( "Blood", "Spleen" ) ), c( FALSE, TRUE ) )
    expect_true( lives.here( NULL, "Blood" ) )
    gate <- function( name, x, parent = NULL, tissue = NULL ) list( gate.name = name, gate.type = "1dsep", gate.marker.x = x,
        parent.gate = parent, parent.popul = parent, algorithm = "mixture", gate.param = list( fixed.threshold.x = 0.5 ),
        populations = stats::setNames( list( c( list( label = name, region = "above" ), if ( !is.null( tissue ) ) list( tissue = tissue ) ) ), name ) )
    gates <- list( gate( "all", "a" ), gate( "microglia", "b", "all", "Brain" ), gate( "dam", "c", "microglia", "Brain" ) )
    x <- matrix( rep( c( 0.2, 0.8 ), each = 300 ), 600, 3, dimnames = list( NULL, c( "a", "b", "c" ) ) )
    x <- x + 1e-3 * rep( 1:100, 6 )
    tissue <- rep( c( "Brain", "Blood" ), 300 )
    pooled <- run.gating( gates, x, tissue = tissue )
    n <- length( pooled$events$all$all )
    expect_gt( n, 0 )
    expect_true( all( tissue[ pooled$events$dam$dam ] == "Brain" ) )
    expect_equal( length( pooled$events$dam$dam ), n / 2 )
    run <- function( tissue ) run.gating( gates, x, reference = pooled$boundaries, tissue = tissue )
    blood <- run( "Blood" )
    expect_equal( population.table( gates, blood, nrow( x ) )$population, "all" )
    expect_true( all( is.na( vapply( blood$status, `[[`, "", "flag" ) ) ) )
    for ( t in list( "Brain", "", NULL ) ) expect_equal( length( run( t )$events$dam$dam ), n )
} )

test_that( "a plan marks the populations of one tissue, also in a saved model", {
    plan <- plan.populations( c( "Microglia", "CD45low macrophage" ), mouse.panel, species = "mouse" )
    model <- suppressMessages( build.gating.model( plan, mouse.panel, species = "mouse" ) )
    marked <- function( model ) unlist( lapply( model$gate.definitions, function( g ) lapply( g$populations, `[[`, "tissue" ) ) )
    expect_equal( marked( model ), c( Microglia = "Brain" ) )
    file <- tempfile( fileext = ".agmodel" )
    suppressMessages( write.agmodel( model, file ) )
    expect_equal( marked( suppressMessages( read.agmodel( file ) ) ), c( Microglia = "Brain" ) )
} )
