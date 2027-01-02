# Discovery of groups of cells without a name.  Simulated lineages: CD4 T cells of
# which a fifth are bright for CD304 in the normal samples only, and cells
# that are neither T nor B cells.

quiet <- function( x ) suppressMessages( x )

# Every test is fast with fewer random halves.
few.repeats <- function( n = 3L, env = parent.frame() ) {
    settings <- ag.discovery
    settings$repeats <- n
    local_mocked_bindings( ag.discovery = settings, .env = env, .package = "AutoGating" )
}

# Cells of one starting population as discovery.cells() gives them.
pool.of <- function( n.samples = 4L, n = 2000L, bright = function( s ) 0.2, seed = 1L ) seeded.call( seed, function() {
    X <- do.call( rbind, lapply( seq_len( n.samples ), function( s ) cbind(
        CD304 = stats::rnorm( n, ifelse( seq_len( n ) <= bright( s ) * n, 0.6, 0.25 ), 0.05 ), GITR = stats::rnorm( n, 0.4, 0.1 ), CD69 = stats::rgamma( n, 4, 20 ) ) ) )
    samples <- paste0( "M", seq_len( n.samples ) )
    list( X = X, sample = rep( samples, each = n ), markers = colnames( X ), key = "CD4/CD4", n = stats::setNames( rep( n, n.samples ), samples ) )
} )
one.batch <- function( x ) stats::setNames( rep( "all", length( x$n ) ), names( x$n ) )

test_that( "two groups of cells are found, and one peak is not divided", {
    two <- seeded.call( 1L, function() c( stats::rnorm( 1900L, 0.2, 0.05 ), stats::rnorm( 100L, 0.6, 0.05 ) ) )
    r <- divide.sample( two )
    expect_equal( r[[ "ok" ]], 1 )
    expect_true( r[[ "cut" ]] > 0.3 && r[[ "cut" ]] < 0.5 )
    expect_gt( r[[ "apart" ]], 2.5 )
    flat <- seeded.call( 1L, function() vapply( 1:40, function( i ) max( divide.sample( stats::rnorm( 2000L ) )[[ "ok" ]], divide.sample( stats::rgamma( 2000L, 3 ) )[[ "ok" ]] ), 1 ) )
    expect_equal( sum( flat ), 0 )
    expect_true( all( is.na( divide.sample( two[ 1:100 ] ) ) ) )
} )

test_that( "a split needs more than half of the samples", {
    few.repeats()
    tree <- function( x ) seeded.call( 1L, function() population.tree( x$X, seq_along( x$sample ), x$sample, x$markers, one.batch( x ) ) )
    t <- tree( pool.of() )
    expect_equal( t$marker, "CD304" )
    expect_equal( vapply( tree.nodes( t ), function( n ) paste( n$signs, collapse = " " ), "" ), c( "", "CD304+", "CD304-" ) )
    expect_null( tree( pool.of( bright = function( s ) if ( s <= 2L ) 0.2 else 0 ) )$marker )
} )

test_that( "the cut follows the batch", {
    few.repeats()
    x <- pool.of()
    late <- x$sample %in% c( "M3", "M4" )
    x$X[ late, "CD304" ] <- x$X[ late, "CD304" ] + 0.3
    batch <- c( M1 = "a", M2 = "a", M3 = "b", M4 = "b" )
    t <- seeded.call( 1L, function() population.tree( x$X, seq_along( x$sample ), x$sample, x$markers, batch ) )
    expect_equal( t$cut[[ "b" ]] - t$cut[[ "a" ]], 0.3, tolerance = 0.15 )
    found <- groups.of.cells( "CD4", x, list( `all samples` = t ), batch )
    share <- with( found$table[ found$table$population == "CD304+", ], stats::setNames( fraction.of.parent, sample ) )
    expect_equal( unname( share ), rep( 0.2, 4 ), tolerance = 0.03 )
} )

test_that( "a group of cells found in one condition is counted in all samples with the same cut", {
    few.repeats()
    x <- pool.of( 6L, bright = function( s ) if ( s <= 3L ) 0.2 else 0 )
    trees <- lapply( list( normal = paste0( "M", 1:3 ), knockout = paste0( "M", 4:6 ) ), function( s )
        seeded.call( 1L, function() population.tree( x$X, which( x$sample %in% s ), x$sample, x$markers, one.batch( x ) ) ) )
    found <- groups.of.cells( "CD4", x, trees, one.batch( x ) )
    expect_equal( found$splits$group, "normal" )
    expect_equal( found$populations$found.in, c( "normal", "normal" ) )
    expect_equal( nrow( found$table ), 12L )
    share <- found$table$fraction.of.parent[ found$table$population == "CD304+" ]
    expect_equal( share[ 1:3 ], rep( 0.2, 3 ), tolerance = 0.03 )
    expect_true( all( share[ 4:6 ] < 0.01 ) )
    expect_setequal( found$tested$group, c( "normal", "knockout" ) )
} )

test_that( "the basic lineages are marked for both species", {
    for ( species in c( "human", "mouse" ) ) {
        db <- gating.database( species )
        expect_true( all( c( "CD4", "CD8", "B cell", "NK", "DC", "Neutrophil" ) %in% db$cell_type[ db$discovery == "lineage" ] ) )
        expect_equal( db$cell_type[ db$discovery == "left over" ], "Non-T non-B" )
        expect_setequal( unique( db$discovery ), c( "", "lineage", "left over" ) )
    }
} )

test_that( "exploring starts where no subset is gated", {
    markers <- c( "CD45", "CD3", "CD19", "CD4", "CD8", "CD44", "CD62L", "CD11b", "CX3CR1", "PD-1" )
    map <- stats::setNames( markers, markers )
    wanted <- function( types ) build.gating.model( plan.populations( types, map, species = "mouse" ), map, species = "mouse" )
    m <- quiet( wanted( c( "Leukocyte", "T cell", "CD4", "CD8", "B cell", "Non-T non-B" ) ) )
    s <- discovery.starts( m, markers )
    expect_setequal( names( s ), c( "CD4", "CD8", "B cell", "Left-over Non-T non-B" ) )
    expect_true( all( c( "CD44", "CD62L", "PD-1" ) %in% s$CD4$markers ) )
    expect_false( any( c( "CD45", "CD3", "CD4", "CD8" ) %in% s$CD4$markers ) )
    expect_equal( s[[ "Left-over Non-T non-B" ]]$cd11b, "CD11b" )
    expect_false( "CD11b" %in% s[[ "Left-over Non-T non-B" ]]$markers )
    m <- quiet( wanted( c( "Leukocyte", "T cell", "CD4", "CD8", "Naïve CD4 Tconv", "B cell" ) ) )
    expect_false( any( c( "T cell", "CD4" ) %in% names( discovery.starts( m, markers ) ) ) )
    expect_named( discovery.starts( m, markers, wanted = "CD4" ), "CD4" )
    expect_error( discovery.starts( m, markers, wanted = "Mast cell" ), "Mast cell" )
} )

test_that( "left-over cells are divided by CD11b at the level of the T cells", {
    rec <- function( limit ) list( starts = list( rest = list( n = 400L, events = cbind( CD11b = rep( c( 100000L, 700000L ), c( 150L, 50L ) ), CX3CR1 = 1L ) ) ), cd11b = limit )
    cells <- discovery.cells( list( a = rec( 0.3 ), b = rec( 0.4 ) ), list( rest = list( key = "r/r", markers = "CX3CR1", cd11b = "CD11b" ) ), c( a = "all", b = "all" ) )
    expect_named( cells, c( "rest CD11b+", "rest CD11b-" ) )
    expect_equal( cells[[ 1L ]]$n, c( a = 100, b = 100 ) )
    expect_equal( nrow( cells[[ 2L ]]$X ), 300L )
} )

test_that( "a run explores only when asked, by the groups of the experiment file", {
    few.repeats()
    ap <- batch.experiment( control = FALSE )
    tbl <- utils::read.csv( ap$experiment.filename )
    tbl <- tbl[ !grepl( "fmo", tbl$sample ), ]
    utils::write.csv( tbl, ap$experiment.filename, row.names = FALSE )
    fs <- quiet( setup.autogating( ap ) )
    model <- quiet( define.gates( fs, fs$ap, batch.gates() ) )
    plain <- quiet( run.autogating( fs, model, fs$ap ) )
    expect_null( plain$discovery )
    expect_false( dir.exists( file.path( ap$statistics.dir, "discovery_events" ) ) )
    fs$ap$discovery <- TRUE
    g <- quiet( run.autogating( fs, model, fs$ap ) )
    expect_equal( g$population.table, plain$population.table )
    d <- g$discovery
    expect_equal( d$starts, "T" )
    expect_setequal( unique( d$groups ), c( "A", "B" ) )
    share <- d$table[ d$table$population == "CD39+", ]
    expect_equal( nrow( share ), 6L )
    expect_equal( share$fraction.of.parent, rep( 0.25, 6 ), tolerance = 0.1 )
    expect_equal( share$n.parent, plain$population.table$n.events[ plain$population.table$key == "T cells/T" ] )
    expect_true( all( file.exists( file.path( ap$statistics.dir, paste0( "discovered_populations", c( "", "_list", "_splits" ), ".csv" ) ) ) ) )
    together <- discover.populations( g, seed = 3L )
    expect_equal( unique( together$splits$group ), "all samples" )
    expect_s3_class( discovery.split.figure( g ), "ggplot" )
    figure <- discovery.figure( g, d$groups )
    expect_equal( as.character( ggplot2::ggplot_build( figure )$layout$layout$panel ), paste( "level", sort( unique( d$table$level ) ) ) )
    ggplot2::ggplot_build( discovery.split.figure( g, markers = "TNF" ) )
    stats <- quiet( discovery.statistics( g, tbl, group.column = "Group" ) )
    expect_setequal( stats$frequencies$feature, unique( d$table$key ) )
    file <- tempfile( fileext = ".html" )
    write.result.report( file, g, sections = c( "Samples", "Discovery" ) )
    expect_match( paste( readLines( file, encoding = "UTF-8" ), collapse = "" ), "<section id=\"discovery\">.*CD39\\+" )
    expect_error( discover.populations( g, start = "B cell" ), "B cell" )
    expect_error( discover.populations( plain ), "discovery = TRUE" )
    fs$ap$discovery.condition <- "genotype"
    expect_error( quiet( run.autogating( fs, model, fs$ap ) ), "genotype" )
} )

test_that( "the app's run script explores only when the box is ticked", {
    env <- app.functions()
    ap <- batch.experiment( control = FALSE )
    script <- function( options ) paste( env$run.script( tempdir(), env$run.parameters( ap, list( panel.filename = "p.csv", experiment.filename = "e.csv" ), options ) ), collapse = "\n" )
    expect_no_match( script( list( time.qc = FALSE ) ), "discovery = TRUE" )
    text <- script( list( discovery = TRUE, discovery.condition = "Group", discovery.start = "T cells/T" ) )
    expect_match( text, "discovery = TRUE", fixed = TRUE )
    expect_match( text, "discovery.condition = \"Group\"", fixed = TRUE )
    expect_match( text, "discovery.start = \"T cells/T\"", fixed = TRUE )
    expect_no_error( parse( text = text ) )
} )
