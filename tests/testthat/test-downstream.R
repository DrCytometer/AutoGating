sim <- simulated.gating( shift = 1, seed = 3L )
gating <- sim$gating
samples <- sim$samples
gating$population.table$gate <- sub( "/.*$", "", gating$population.table$key )
gating$population.table$fraction.of.parent <- gating$population.table$n.events / gating$population.table$n.parent
gating$status <- data.frame( sample = character( 0 ), gate = character( 0 ), flag = character( 0 ), message = character( 0 ) )
pd1 <- "PD1+ (CD8)/PD1+"

test_that( "counts are tested against an anchor with both models", {
    strong <- simulated.gating( shift = 2, seed = 3L )$gating
    for ( method in c( "moderated", if ( requireNamespace( "edgeR", quietly = TRUE ) ) "ql" ) ) {
        s <- suppressMessages( differential.statistics( strong, samples, run.markers = FALSE, run.counts = TRUE, counts.anchor = "Live/Live cells",
                                                        counts.method = method ) )
        expect_true( s$counts$significant[ s$counts$feature == pd1 ] )
        expect_false( any( s$counts$significant[ s$counts$feature %in% sprintf( "%s+ (CD4)/%s+", cd4.markers, cd4.markers ) ] ) )
        expect_false( "Live/Live cells" %in% s$counts$feature )
    }
} )

test_that( "the shares of the variation are found again", {
    set.seed( 2 )
    group <- rep( c( "A", "B" ), 30L )
    y <- cbind( a = 2 * ( group == "B" ) + rnorm( 60 ), b = rnorm( 60 ), c = rnorm( 60 ), d = rnorm( 60 ) )
    rownames( y ) <- seq_len( 60 )
    v <- variance.table( y, group )
    share <- v$variance.percent[ v$term == "Group" ]
    expect_gt( share[ 1L ], 30 )
    expect_lt( max( share[ -1L ] ), 15 )
    expect_equal( unname( tapply( v$variance.percent, v$feature, sum ) ), rep( 100, 4 ), ignore_attr = TRUE, tolerance = 0.02 )
} )

aged <- gating
at <- match( aged$population.table$sample, samples$sample )
grows <- aged$population.table$key == pd1
aged$population.table$n.events[ grows ] <- round( aged$population.table$n.parent[ grows ] * stats::plogis( -4 + 0.06 * samples$age[ at ][ grows ] ) )

test_that( "a trend is found with its shape, slope and scaled p-values", {
    r <- suppressMessages( trend.statistics( aged, samples, "age", "years", run.markers = FALSE, patterns = 2L ) )
    row <- r$frequencies$table[ r$frequencies$table$feature == pd1, ]
    expect_true( row$significant )
    expect_equal( row$slope, 0.06 / log( 2 ), tolerance = 0.01 )
    expect_equal( row$direction, "up" )
    fit <- limma::eBayes( limma::lmFit( t( r$frequency.data ), cbind( 1, samples$age ) ) )
    expect_equal( r$frequencies$table$slope.P.Value, unname( fit$p.value[ r$frequencies$table$feature, 2L ] ) )
    fig <- trend.plot( r, pd1, percent = TRUE )
    expect_equal( nrow( fig$data ), 40L )
    expect_null( trend.composition( aged, r, pd1 )$none )
    expect_error( trend.statistics( aged, samples, "weight" ), "no column 'weight'" )
} )

test_that( "states follow a number, and features of one shape are counted", {
    many <- aged
    hit <- many$population.table$key %in% sprintf( "%s+ (CD8)/%s+", cd8.markers, cd8.markers )
    # Each marker has its own noise: a set that moves as one in every relabelling cannot stand out.
    set.seed( 4 )
    many$population.table$n.events[ hit ] <- stats::rbinom( sum( hit ), many$population.table$n.parent[ hit ],
                                                            stats::plogis( -3 + 0.04 * samples$age[ at ][ hit ] + rnorm( sum( hit ), 0, 0.4 ) ) )
    e <- suppressMessages( trend.enrichment( many, samples, "age", library = planted.library(), anchor = "Live/Live cells", permutations = 200L ) )
    p <- stats::setNames( e$states$P.Value, e$states$immune_state )
    expect_lt( p[[ "Planted" ]], 0.05 )
    expect_gt( p[[ "Null" ]], 0.05 )
    expect_lt( e$states$any.P.Value[ e$states$immune_state == "Planted" ], 0.02 )
    again <- suppressMessages( trend.enrichment( many, samples, "age", library = planted.library(), anchor = "Live/Live cells", permutations = 200L ) )
    expect_equal( e$states, again$states )
    keys <- unique( many$population.table$key )
    shapes <- stats::setNames( ifelse( keys %in% many$population.table$key[ hit ], "rises", "" ), keys )
    q <- pattern.states( shapes, e$matching )
    expect_equal( q$overlap[ q$immune_state == "Planted" ], 6L )
    expect_equal( q$P.Value[ q$immune_state == "Planted" ], 1 / choose( length( keys ), 6L ) )
} )

test_that( "a trend is permuted between samples that could change places", {
    d <- trend.design( rep( c( 1, 2, 3, 4, 5, 6, 7, 8 ), each = 2L ), rep( c( "A", "B" ), 8L ), pairing = rep( letters[ 1:8 ], each = 2L ), interaction = FALSE )
    set.seed( 1 )
    p <- trend.permutation( d )
    expect_setequal( p, seq_along( d$rows ) )
    if ( d$absorbed ) expect_equal( d$group[ p ], d$group )
} )

test_that( "coherence is found where features move together", {
    e <- suppressMessages( immune.state.enrichment( gating, samples, library = planted.library(), anchor = "Live/Live cells", permutations = 100L ) )
    k <- suppressMessages( state.coherence( gating, samples, e, relabellings = 100L, bootstrap = 50L ) )
    # Every marker of a donor shares the donor's shift (standard deviation 0.4 beside 0.5).
    expect_true( all( k$coherence$coherence.group > 0.05 & k$coherence$coherence.group < 0.8 ) )
    expect_true( all( k$coherence$low.group <= k$coherence$coherence.group & k$coherence$coherence.group <= k$coherence$high.group ) )
    expect_equal( nrow( k$edges ), 1L )
    expect_s3_class( coherence.figure( k ), "ggplot" )
    expect_s3_class( state.network.figure( k ), "ggplot" )
    expect_error( suppressMessages( state.coherence( gating, samples, e, min.group.samples = 25L ) ), "at least 25 samples" )
} )

test_that( "rank correlation uses the samples two features share", {
    set.seed( 5 )
    x <- matrix( rnorm( 120 ), 40L )
    r <- rank.correlation( x )$r
    expect_equal( r, stats::cor( x, method = "spearman" ) )
    x[ 1:25, 1L ] <- NA
    expect_true( is.na( rank.correlation( x )$r[ 1L, 2L ] ) )
} )

test_that( "samples are mapped and predicted from their populations", {
    s <- suppressMessages( differential.statistics( gating, samples, run.markers = FALSE ) )
    labels <- stats::setNames( unique( gating$population.table$key ), unique( gating$population.table$key ) )
    p <- sample.pca( s, labels, n.loadings = 5L )
    expect_equal( nrow( p$loadings ), 5L )
    expect_lt( stats::t.test( p$scores$PC1 ~ s$groups[ p$scores$sample ] )$p.value, 0.05 )
    skip_if_not_installed( "glmnet" )
    x <- sample.features( s, labels, log.frequencies = TRUE )
    g <- group.prediction( x, s$groups, "B", "A", models = "lasso", repeats = 2L )
    expect_gt( g$performance$AUC, 0.8 )
    expect_true( all( g$importance$key[ 1L ] %in% sprintf( "%s+ (CD8)/%s+", cd8.markers, cd8.markers ) ) )
    expect_error( group.prediction( x[ 1:22, ], s$groups, "B", "A" ), "at least 10 samples" )
} )

test_that( "the age model predicts what follows age and corrects its gap", {
    skip_if_not_installed( "glmnet" )
    s <- suppressMessages( differential.statistics( aged, samples, run.markers = FALSE ) )
    labels <- stats::setNames( nm = unique( aged$population.table$key ) )
    x <- sample.features( s, labels, log.frequencies = TRUE )
    m <- immune.age.model( x, stats::setNames( samples$age, samples$sample ), repeats = 2L, permutations = 19L )
    expect_gt( m$performance$R2, 0.8 )
    expect_equal( m$performance$P.Value, 0.05 )
    expect_equal( m$importance$key[ 1L ], pd1 )
} )

test_that( "the folds keep individuals whole and groups balanced", {
    set.seed( 1 )
    y <- rep( c( TRUE, FALSE ), c( 12L, 24L ) )
    block <- c( rep( 1:6, each = 2L ), rep( 7:18, each = 2L ) )
    fold <- stratified.folds( y, 3L, block )
    expect_true( all( tapply( fold, block, function( f ) length( unique( f ) ) ) == 1L ) )
    expect_equal( unname( c( table( fold[ y ] ) ) ), rep( 4L, 3L ) )
} )

# Display events: CD8 x CD4 of the T cells, the CD8 T cells in the lower right.
with.events <- function( dir ) {
    set.seed( 1 )
    names <- samples$sample[ c( 1:3, 21:23 ) ]
    dir.create( file.path( dir, display.events.folder ), recursive = TRUE )
    files <- stats::setNames( sprintf( "sample_%04d.rds", seq_along( names ) ), names )
    for ( s in names ) {
        cd8 <- rep( c( TRUE, FALSE ), c( 150L, 250L ) )
        events <- cbind( CD8 = ifelse( cd8, 0.7, 0.2 ) + rnorm( 400, 0, 0.05 ), CD4 = ifelse( cd8, 0.2, 0.7 ) + rnorm( 400, 0, 0.05 ), other = 0 )
        saveRDS( list( events = events, populations = list( `T cells/T cells` = 1:400, `CD4 & CD8/CD8` = which( cd8 ), `CD4 & CD8/CD4` = which( !cd8 ) ) ),
                 file.path( dir, display.events.folder, files[[ s ]] ) )
    }
    gating$display <- list( dir = dir, files = files )
    gating
}

test_that( "events are pooled with an equal share of each sample", {
    dir <- tempfile()
    g <- with.events( dir )
    expect_true( has.display.events( g ) )
    expect_false( has.display.events( gating ) )
    p <- pooled.population( g, "CD4 & CD8/CD8", samples$sample[ 1:3 ], max.events = 300L )
    expect_equal( nrow( p$events ), 300L )
    expect_equal( sum( p$fractions ), 1 )
    expect_equal( colnames( p$events ), c( "CD8", "CD4" ) )
    all <- pooled.populations( g, c( "CD4 & CD8/CD8", pd1 ), samples$sample[ 1:3 ] )
    expect_equal( unname( all[[ 1L ]]$fractions[ "CD8" ] ), 150 / 400 )
    expect_null( pooled.population( g, "CD4 & CD8/CD8", "nobody" ) )
} )

test_that( "a population is drawn with the values of every sample", {
    s <- suppressMessages( differential.statistics( gating, samples, run.markers = FALSE ) )
    f <- population.figure( gating, pd1, s$groups, s$group.levels, s )
    expect_length( f$biplots, 0L )
    expect_equal( nrow( f$values$data ), 40L )
    expect_match( f$values$labels$subtitle, "FDR = .*\\*" )
    expect_equal( f$values$data$value, unname( 100 * with( gating$population.table, n.events / n.parent )[ gating$population.table$key == pd1 ] ) )
    trend <- suppressMessages( trend.statistics( aged, samples, "age", run.markers = FALSE ) )
    expect_match( population.figure( aged, pd1, trend$groups, "all", trend )$values$labels$subtitle, "curve FDR" )
    n.open <- length( grDevices::dev.list() )
    for ( type in c( "png", "pdf", "svg" ) ) {
        file <- tempfile( fileext = paste0( ".", type ) )
        write.population.figure( f, file )
        expect_gt( file.size( file ), 1000 )
    }
    expect_equal( length( grDevices::dev.list() ), n.open )
    expect_error( population.figure( gating, "x/y", s$groups ), "no population" )
} )

test_that( "the report holds the sections with results", {
    s <- suppressMessages( differential.statistics( gating, samples, run.markers = FALSE ) )
    file <- tempfile( fileext = ".html" )
    write.result.report( file, gating, statistics = s, populations = pd1, title = "A <test>" )
    text <- paste( readLines( file, encoding = "UTF-8" ), collapse = "\n" )
    expect_match( text, "<h1>A &lt;test&gt;</h1>", fixed = TRUE )
    for ( id in c( "samples", "statistics", "populations" ) ) expect_match( text, sprintf( "<section id=\"%s\">", id ), fixed = TRUE )
    expect_no_match( text, "<section id=\"enrichment\">", fixed = TRUE )
    trend <- suppressMessages( trend.statistics( aged, samples, "age", run.markers = FALSE ) )
    write.result.report( file, aged, statistics = trend, populations = pd1, sections = c( "Statistics", "Populations" ) )
    expect_match( paste( readLines( file, encoding = "UTF-8" ), collapse = "\n" ), "Trend with age", fixed = TRUE )
} )
