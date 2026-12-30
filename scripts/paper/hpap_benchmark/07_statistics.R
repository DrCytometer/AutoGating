# 07_statistics.R
#
# Differential abundance between disease groups and between tissues, with
# the same model for every method, and recovery of the published findings.
#
# Methods, in the order that separates the effect of the statistics from
# the effect of the gating:
#   Authors, published test   the authors' frequencies and tests
#                             (hpap_published_tests.csv, 07a_published_tests.R);
#   Authors, mixed model      the authors' frequencies, model below;
#   FlowJo                    counts_flowjo.csv;
#   AutoGating                counts_autogating.csv;
#   FlowSOM nodes, FlowSOM metaclusters (every k), PhenoGraph: cluster counts
#                             of the result files of 02 and 03.
#
# Features.  Gated populations are the columns of the authors' table
# (hpap_column_paths.csv: FlowJo path of the population and of its
# denominator, which is the authors' "% of" population).  Clusters are
# tested as a fraction of all kept events ("CD45+") and as a fraction of
# the clusters sharing their oracle L1 label ("lineage").
#
# Model.  Counts: binomial mixed model of the feature out of its
# denominator, with a random intercept for donor (when donors have several
# samples) and for sample (overdispersion); Wald tests.  The authors' table
# holds percentages only: linear mixed model of the logit, random intercept
# for donor.  The instrument (FCS keyword CYTNUM) is a fixed effect in the
# disease contrasts when cfg$stats.batch says so ("auto": when disease
# group and instrument are associated across donors, Fisher's exact test
# p < 0.05).  p-values are adjusted (BH) within method, clustering,
# denominator, design and contrast.
#
# Designs:
#   disease:<pool>   ND, AAb+, T1D in one tissue pool: AAb+ vs ND, T1D vs ND,
#                    T1D vs AAb+;
#   tissue:<a>-<b>   two tissue pools, within donor (large differences
#                    expected).
#
# Published findings.  The reference set is the populations of the
# published heatmap (p < 0.01 in a contrast).  A gating method recovers a
# population when one of its published significant contrasts (p <= 0.05)
# has the same direction here with an unadjusted p of at most
# cfg$stats.alpha: the authors do not adjust across populations, and no
# disease contrast of their own table survives that adjustment under the
# donor-level model.  A clustering recovers it when a cluster with at least
# cfg$stats.match.fraction of its scoring cells in that population (FlowJo
# labels and activation calls, rules in hpap_column_paths.csv) meets the
# same criterion.  The count under the adjusted p-value is given beside it.
#
# Tissue contrasts.  Here differences do survive adjustment, so the gating
# methods are also compared with the authors' table under the same model:
# populations significant in both with the same direction, and the
# correlation of the effects.
#
# The map FlowJo path -> population key of the two gatings is taken from
# the workspace import and the model's population map, and kept in
# cfg$out.dir/population_keys.csv: delete that file after changing the
# workspace or the model.
#
# Writes in cfg$out.dir:
#   stats_group_by_batch.csv  donors per disease group and instrument;
#   stats/<method>.csv        one row per feature, design and contrast:
#                             estimate (log odds ratio), se, p, q, size of
#                             the feature (median % of CD45+), and for
#                             clusters the oracle labels and the published
#                             populations they match;
#   stats_summary.csv         per method, clustering, denominator, design and
#                             contrast: tests, hits, estimated fraction of
#                             non-null features (pi1), and tests and hits
#                             per size class;
#   stats_recovery.csv        per method, clustering, denominator and tissue
#                             pool: published populations, those that can be
#                             evaluated, those recovered (unadjusted and
#                             adjusted p), and for gating methods the
#                             Spearman correlation of the effects with the
#                             authors' differences over all populations and
#                             contrasts;
#   stats_tissue_agreement.csv  per gating method and tissue contrast, against
#                             the authors' table under the same model:
#                             populations tested in both, significant
#                             (q) in each, significant in both with the same
#                             direction, and the Spearman correlation of
#                             the effects.
#
# Result files in stats/ are skipped when they exist (delete to redo).
# Run in R from the scripts folder, after 01b, 02 and 03:
#   source( "07_statistics.R" )

source( "compare_config.R" )

alpha <- cfg$stats.alpha
dir.create( file.path( cfg$out.dir, "stats" ), showWarnings = FALSE )
stats.file <- function( tag ) file.path( cfg$out.dir, "stats", paste0( tag, ".csv" ) )

# ---- Samples, tissue pools and instrument --------------------------------------------

samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )
samples$pool <- NA_character_
for ( p in names( cfg$stats.pools ) ) samples$pool[ samples$tissue %in% cfg$stats.pools[[ p ]] ] <- p

batch.file <- file.path( cfg$out.dir, "sample_batch.csv" )
if ( !file.exists( batch.file ) )
    utils::write.csv( data.frame( sample = samples$sample, batch = vapply( samples$filename, function( f )
        unname( AutoSpectral::readFCSheader( file.path( cfg$data.dir, f ) )[[ 1L ]][ "CYTNUM" ] ), "" ) ),
        batch.file, row.names = FALSE )
batch <- utils::read.csv( batch.file, stringsAsFactors = FALSE, colClasses = "character" )
samples$batch <- batch$batch[ match( samples$sample, batch$sample ) ]

donors <- unique( samples[ c( "donor", "group", "batch" ) ] )
group.by.batch <- table( group = donors$group, batch = donors$batch )
utils::write.csv( as.data.frame.matrix( group.by.batch ), file.path( cfg$out.dir, "stats_group_by_batch.csv" ) )
adjust.batch <- if ( identical( cfg$stats.batch, "auto" ) )
    stats::fisher.test( group.by.batch )$p.value < 0.05 else isTRUE( cfg$stats.batch )
message( "Instrument in the disease models: ", adjust.batch )

# ---- Designs -------------------------------------------------------------------------

groups <- c( "ND", "AAb+", "T1D" )
designs <- c(
    lapply( cfg$stats.disease.pools, function( p )
        list( id = paste0( "disease:", p ), rows = which( samples$pool == p ), term = "group",
              levels = groups, batch = adjust.batch ) ),
    lapply( cfg$stats.tissue.contrasts, function( tc )
        list( id = paste0( "tissue:", paste( tc, collapse = "-" ) ), rows = which( samples$pool %in% tc ),
              term = "pool", levels = tc, batch = FALSE ) ) )

#' Contrasts of a fitted factor `f` with levels `lv`: each level against
#' the first and, with three levels, the third against the second.
#' `b`, `V` are the fixed effects and their covariance, `df` the degrees of
#' freedom of each coefficient (NULL for a normal reference).
factor.contrasts <- function( b, V, lv, df = NULL ) {
    nm <- paste0( "f", lv[ -1L ] )
    if ( !all( nm %in% names( b ) ) ) return( NULL )
    est <- unname( b[ nm ] ); se <- sqrt( unname( diag( V )[ nm ] ) ); d <- if ( is.null( df ) ) NULL else unname( df[ nm ] )
    name <- paste( lv[ -1L ], "vs", lv[ 1L ] )
    if ( length( lv ) == 3L ) {
        est <- c( est, est[ 2L ] - est[ 1L ] )
        se <- c( se, sqrt( V[ nm[ 1L ], nm[ 1L ] ] + V[ nm[ 2L ], nm[ 2L ] ] - 2 * V[ nm[ 1L ], nm[ 2L ] ] ) )
        if ( !is.null( d ) ) d <- c( d, min( d ) )
        name <- c( name, paste( lv[ 3L ], "vs", lv[ 2L ] ) )
    }
    p <- if ( is.null( d ) ) 2 * stats::pnorm( -abs( est / se ) ) else 2 * stats::pt( -abs( est / se ), d )
    data.frame( contrast = name, estimate = est, se = se, p = p, stringsAsFactors = FALSE )
}

#' Fixed-effect formula terms and random-effect structure of a design for
#' the samples in `x` (data frame with f, donor, batch).
model.terms <- function( x, dg ) {
    fixed <- if ( dg$batch && nlevels( x$batch ) > 1L ) "f + batch" else "f"
    list( fixed = fixed, donor = anyDuplicated( x$donor ) > 0L )
}

#' Binomial mixed model of n out of N for one feature and design.
fit.counts <- function( n, N, x, dg ) {
    ok <- !is.na( N ) & N > 0 & !is.na( n )
    x <- cbind( x[ ok, , drop = FALSE ], n = n[ ok ], N = N[ ok ] )
    x$batch <- droplevels( x$batch )
    if ( sum( x$n ) < cfg$stats.min.events || all( x$n == x$N ) || any( table( x$f ) == 0L ) ) return( NULL )
    tm <- model.terms( x, dg )
    form <- stats::as.formula( paste( "cbind( n, N - n ) ~", tm$fixed,
                                      if ( tm$donor ) "+ ( 1 | donor ) + ( 1 | sample )" else "+ ( 1 | sample )" ) )
    fit <- tryCatch( suppressWarnings( suppressMessages(
        lme4::glmer( form, data = x, family = stats::binomial, nAGQ = cfg$stats.nAGQ ) ) ), error = function( e ) NULL )
    if ( is.null( fit ) ) return( NULL )
    out <- factor.contrasts( lme4::fixef( fit ), as.matrix( stats::vcov( fit ) ), dg$levels )
    if ( !is.null( out ) ) out$n.samples <- nrow( x )
    out
}

#' Linear (mixed) model of the logit of a percentage for one feature and design.
fit.percentages <- function( pct, x, dg ) {
    ok <- !is.na( pct )
    x <- cbind( x[ ok, , drop = FALSE ], y = stats::qlogis( pmin( pmax( pct[ ok ] / 100, 5e-5 ), 1 - 5e-5 ) ) )
    x$batch <- droplevels( x$batch )
    if ( nrow( x ) < 6L || stats::sd( x$y ) == 0 || any( table( x$f ) == 0L ) ) return( NULL )
    tm <- model.terms( x, dg )
    form <- stats::as.formula( paste( "y ~", tm$fixed ) )
    out <- tryCatch( {
        if ( tm$donor ) {
            fit <- nlme::lme( form, random = ~ 1 | donor, data = x )
            factor.contrasts( nlme::fixef( fit ), as.matrix( stats::vcov( fit ) ), dg$levels, fit$fixDF$X )
        } else {
            fit <- stats::lm( form, data = x )
            b <- stats::coef( fit )
            factor.contrasts( b, as.matrix( stats::vcov( fit ) ), dg$levels,
                              stats::setNames( rep( fit$df.residual, length( b ) ), names( b ) ) )
        } }, error = function( e ) NULL )
    if ( !is.null( out ) ) out$n.samples <- nrow( x )
    out
}

# The models are fitted in cfg$test.workers R sessions, started at first use.
fit.sessions <- NULL
over.features <- function( tasks, FUN ) {
    workers <- min( cfg$test.workers, length( tasks ) )
    if ( workers <= 1L ) return( lapply( tasks, FUN ) )
    if ( is.null( fit.sessions ) ) {
        fit.sessions <<- parallel::makeCluster( cfg$test.workers )
        parallel::clusterExport( fit.sessions, c( "cfg", "factor.contrasts", "model.terms", "fit.counts", "fit.percentages" ) )
    }
    parallel::parLapplyLB( fit.sessions, tasks, FUN, chunk.size = 4L )
}
fit.task <- function( task ) if ( is.null( task$N ) ) fit.percentages( task$n, task$x, task$design ) else
    fit.counts( task$n, task$N, task$x, task$design )

#' Every design for every feature.  `value` is a samples x features matrix
#' (rows in the order of `samples`) of counts, with `denominator` a matrix
#' of the same shape or a vector, or of percentages when `denominator` is
#' NULL.  Returns feature, design, contrast, estimate, se, p, n.samples, q.
test.features <- function( value, denominator = NULL, what = "" ) {
    features <- colnames( value )
    if ( length( cfg$stats.features.test ) ) features <- utils::head( features, cfg$stats.features.test )
    t0 <- Sys.time()
    tasks <- list()
    for ( dg in designs ) {
        x <- data.frame( sample = samples$sample[ dg$rows ], donor = samples$donor[ dg$rows ],
                         f = factor( samples[[ dg$term ]][ dg$rows ], levels = dg$levels ),
                         batch = factor( samples$batch[ dg$rows ] ), stringsAsFactors = FALSE )
        keep <- !is.na( x$f )
        for ( j in features ) tasks[[ length( tasks ) + 1L ]] <- list(
            feature = j, design = dg, x = x[ keep, ], n = value[ dg$rows, j ][ keep ],
            N = if ( !is.null( denominator ) )
                ( if ( is.matrix( denominator ) ) denominator[ dg$rows, j ] else denominator[ dg$rows ] )[ keep ] )
    }
    fits <- over.features( tasks, fit.task )
    rows <- lapply( which( !vapply( fits, is.null, NA ) ), function( i )
        cbind( feature = tasks[[ i ]]$feature, design = tasks[[ i ]]$design$id, fits[[ i ]], stringsAsFactors = FALSE ) )
    out <- if ( length( rows ) ) do.call( rbind, rows ) else
        data.frame( feature = character( 0 ), design = character( 0 ), contrast = character( 0 ),
                    estimate = numeric( 0 ), se = numeric( 0 ), p = numeric( 0 ), n.samples = integer( 0 ) )
    out$q <- stats::ave( out$p, out$design, out$contrast, FUN = function( p ) stats::p.adjust( p, "BH" ) )
    message( sprintf( "%s: %d features, %d tests, %.0f s", what, length( features ), nrow( out ),
                      as.numeric( difftime( Sys.time(), t0, units = "secs" ) ) ) )
    out
}

id.columns <- c( "method", "grid", "k", "seed", "n.clusters", "denominator" )
with.id <- function( d, method, grid = NA, k = NA, seed = NA, n.clusters = NA, denominator )
    cbind( method = method, grid = grid, k = k, seed = seed, n.clusters = n.clusters,
           denominator = denominator, d, stringsAsFactors = FALSE )

# ---- Published tests -----------------------------------------------------------------

paths <- utils::read.csv( file.path( cfg$compare.dir, cfg$column.paths ), check.names = FALSE, stringsAsFactors = FALSE )
paths[ is.na( paths ) ] <- ""
published <- utils::read.csv( file.path( cfg$compare.dir, cfg$published.tests ), check.names = FALSE, stringsAsFactors = FALSE )
published.contrasts <- c( "AAb+ vs ND" = "AAb_ND", "T1D vs ND" = "T1D_ND", "T1D vs AAb+" = "T1D_AAb" )
published.means <- list( "AAb+ vs ND" = c( "tmean.AAb", "tmean.ND" ), "T1D vs ND" = c( "tmean.T1D", "tmean.ND" ),
                         "T1D vs AAb+" = c( "tmean.T1D", "tmean.AAb" ) )

# The published tests in the layout of the other methods; estimate is the
# difference in trimmed means (percentage points), q the published p-value
# (adjusted over the three contrasts of a population only).
published.long <- do.call( rbind, lapply( names( published.contrasts ), function( cn ) data.frame(
    feature = published$population, design = paste0( "disease:", published$tissue ), contrast = cn,
    estimate = published[[ published.means[[ cn ]][ 1L ] ]] - published[[ published.means[[ cn ]][ 2L ] ]],
    se = NA_real_, p = published[[ paste0( "p.", published.contrasts[[ cn ]] ) ]],
    n.samples = published$n.ND + published$n.AAb + published$n.T1D,
    q = published[[ paste0( "p.", published.contrasts[[ cn ]] ) ]], stringsAsFactors = FALSE ) ) )
utils::write.csv( with.id( cbind( published.long, median.pct = NA_real_, published.name = published.long$feature ),
                           "Authors, published test", denominator = "parent" ),
                  stats.file( "authors_published" ), row.names = FALSE )

# ---- Authors' table, mixed model -----------------------------------------------------

if ( !file.exists( stats.file( "authors_mixed" ) ) ) {
    a <- utils::read.csv( file.path( cfg$data.dir, cfg$authors.csv ), check.names = FALSE, stringsAsFactors = FALSE )
    a <- a[ match( samples$sample, paste( a$`HPAP Donor`, a$Tissue, sep = "_" ) ), paths$csv.column ]
    pct <- sapply( a, function( v ) suppressWarnings( as.numeric( sub( "%$", "", v ) ) ) )
    r <- test.features( pct, what = "Authors, mixed model" )
    r$median.pct <- NA_real_
    r$published.name <- paths$published.name[ match( r$feature, paths$csv.column ) ]
    utils::write.csv( with.id( r, "Authors, mixed model", denominator = "parent" ), stats.file( "authors_mixed" ), row.names = FALSE )
}

# ---- FlowJo and AutoGating -----------------------------------------------------------

keys.file <- file.path( cfg$out.dir, "population_keys.csv" )
if ( !file.exists( keys.file ) ) {
    library( AutoGating )
    ctx <- setup.comparison( cfg )
    pop.map <- utils::read.csv( file.path( cfg$hpap.dir, cfg$population.map ), stringsAsFactors = FALSE )
    utils::write.csv( rbind(
        data.frame( method = "flowjo", flowjo.path = names( ctx$flowjo$populations ),
                    key = unname( unlist( ctx$flowjo$populations ) ), stringsAsFactors = FALSE ),
        data.frame( method = "autogating", flowjo.path = pop.map$flowjo.path[ pop.map$present ],
                    key = pop.map$model.key[ pop.map$present ], stringsAsFactors = FALSE ) ), keys.file, row.names = FALSE )
}
keys <- utils::read.csv( keys.file, stringsAsFactors = FALSE, check.names = FALSE )

for ( m in c( "flowjo", "autogating" ) ) {
    name <- c( flowjo = "FlowJo", autogating = "AutoGating" )[[ m ]]
    if ( file.exists( stats.file( m ) ) ) next
    tab <- utils::read.csv( file.path( cfg$out.dir, paste0( "counts_", m, ".csv" ) ), stringsAsFactors = FALSE, check.names = FALSE )
    counts <- tapply( tab$n.events, list( tab$sample, tab$key ), sum )
    counts[ is.na( counts ) ] <- 0
    counts <- counts[ match( samples$sample, rownames( counts ) ), , drop = FALSE ]
    key.of <- function( path ) {
        k <- keys$key[ keys$method == m ][ match( path, keys$flowjo.path[ keys$method == m ] ) ]
        ifelse( k %in% colnames( counts ), k, NA )
    }
    k.num <- key.of( paths$flowjo.path ); k.den <- key.of( paths$denominator.path ); k.anchor <- key.of( cfg$anchor.flowjo )
    found <- !is.na( k.num ) & !is.na( k.den )
    if ( !all( found ) )
        message( name, ": ", sum( !found ), " columns without a population or denominator: ",
                 paste( paths$csv.column[ !found ], collapse = "; " ) )
    n <- counts[ , k.num[ found ], drop = FALSE ]; N <- counts[ , k.den[ found ], drop = FALSE ]
    colnames( n ) <- colnames( N ) <- paths$csv.column[ found ]
    r <- test.features( n, N, what = name )
    size <- apply( 100 * n / counts[ , k.anchor ], 2, stats::median, na.rm = TRUE )
    r$median.pct <- unname( size[ r$feature ] )
    r$published.name <- paths$published.name[ match( r$feature, paths$csv.column ) ]
    utils::write.csv( with.id( r, name, denominator = "parent" ), stats.file( m ), row.names = FALSE )
}

# ---- Clusterings ---------------------------------------------------------------------

fs.files <- file.path( cfg$out.dir, "flowsom", sprintf( "grid%d_seed%d.rds", rep( cfg$flowsom.grid, each = length( cfg$stats.flowsom.seeds ) ),
                                                         cfg$stats.flowsom.seeds ) )
pg.files <- file.path( cfg$out.dir, "phenograph", sprintf( "k%d_seed%d.rds", rep( cfg$phenograph.k, each = length( cfg$stats.phenograph.seeds ) ),
                                                            cfg$stats.phenograph.seeds ) )
cluster.files <- c( fs.files, pg.files )
cluster.files <- cluster.files[ file.exists( cluster.files ) ]
cluster.tag <- function( f ) paste0( basename( dirname( f ) ), "_", sub( "\\.rds$", "", basename( f ) ) )
todo <- cluster.files[ !file.exists( stats.file( cluster.tag( cluster.files ) ) ) ]

# Published populations that the scoring labels can identify.
targets <- paths[ paths$published.name %in% published$population[ published$fig2a.filter ] & paths$score.level != "", ]

if ( length( todo ) > 0L ) {
    score.set <- read.score.set( cfg, samples$sample )
    score.set$expr <- NULL
    ref <- list( L1 = score.set$labels$flowjo.L1, L2 = score.set$labels$flowjo.L2 )
    calls <- score.set$act.flowjo
    scored <- ref$L1 != outside.label
    split.list <- function( s ) if ( nzchar( s ) ) strsplit( s, ";", fixed = TRUE )[[ 1L ]] else character( 0 )

    # Scoring cells x published populations: in the population (1), not (0),
    # or not known (NA, when an activation call is missing from the gating).
    member <- sapply( seq_len( nrow( targets ) ), function( i ) {
        m <- ref[[ targets$score.level[ i ] ]] %in% split.list( targets$score.label[ i ] )
        for ( s in split.list( targets$score.pos[ i ] ) ) m <- m & calls[ , s ]
        for ( s in split.list( targets$score.neg[ i ] ) ) m <- m & !calls[ , s ]
        as.integer( m )
    } )
    member <- matrix( unlist( member ), length( scored ), nrow( targets ) )
    colnames( member ) <- targets$published.name
    evaluable <- colnames( member )[ colSums( is.na( member[ scored, , drop = FALSE ] ) ) == 0L ]
    utils::write.csv( data.frame( published.name = targets$published.name, evaluable = targets$published.name %in% evaluable ),
                      file.path( cfg$out.dir, "stats", "cluster_targets.csv" ), row.names = FALSE )
    member <- member[ , evaluable, drop = FALSE ]

    #' Tests of one clustering: `clusters` of the scoring events, `counts`
    #' samples x clusters (columns named by cluster).
    test.clustering <- function( clusters, counts, method, grid, k, seed ) {
        ids <- colnames( counts )
        f <- factor( clusters[ scored ], levels = ids )
        oracle <- lapply( ref, function( r ) {
            tab <- table( f, r[ scored ] )
            ifelse( rowSums( tab ) > 0, colnames( tab )[ max.col( tab, ties.method = "first" ) ], NA )
        } )
        n.scored <- tabulate( f, length( ids ) )
        frac <- rowsum( member[ scored, , drop = FALSE ], f, reorder = TRUE )
        frac <- frac[ match( ids, rownames( frac ) ), , drop = FALSE ] / n.scored
        match.names <- apply( frac, 1, function( v )
            paste( colnames( frac )[ !is.na( v ) & v >= cfg$stats.match.fraction ], collapse = ";" ) )

        counts <- counts[ match( samples$sample, rownames( counts ) ), , drop = FALSE ]
        total <- rowSums( counts )
        lineage <- sapply( seq_along( ids ), function( j )
            if ( is.na( oracle$L1[ j ] ) ) rep( NA_real_, nrow( counts ) ) else
                rowSums( counts[ , which( oracle$L1 == oracle$L1[ j ] ), drop = FALSE ] ) )
        colnames( lineage ) <- ids
        alone <- is.na( oracle$L1 ) | table( oracle$L1 )[ oracle$L1 ] < 2L
        what <- sprintf( "%s grid %s k %s seed %s", method, grid, k, seed )
        r <- rbind( cbind( denominator = "CD45+", test.features( counts, total, paste( what, "of CD45+" ) ),
                           stringsAsFactors = FALSE ),
                    cbind( denominator = "lineage", test.features( counts[ , !alone, drop = FALSE ],
                                                                    lineage[ , !alone, drop = FALSE ],
                                                                    paste( what, "of lineage" ) ), stringsAsFactors = FALSE ) )
        j <- match( r$feature, ids )
        r$median.pct <- apply( 100 * counts / total, 2, stats::median, na.rm = TRUE )[ j ]
        r$oracle.L1 <- oracle$L1[ j ]; r$oracle.L2 <- oracle$L2[ j ]; r$n.scored <- n.scored[ j ]
        r$published.match <- match.names[ j ]
        cbind( method = method, grid = grid, k = k, seed = seed, n.clusters = length( ids ), r, stringsAsFactors = FALSE )
    }

    for ( file in todo ) {
        res <- readRDS( file )
        if ( !is.null( res$nodes ) ) {
            node.counts <- res$node.counts
            colnames( node.counts ) <- seq_len( ncol( node.counts ) )
            out <- list( test.clustering( res$nodes, node.counts, "FlowSOM nodes", res$grid, res$grid^2, res$seed ) )
            for ( k in names( res$meta ) ) {
                meta <- res$meta[[ k ]]
                out[[ k ]] <- test.clustering( meta[ res$nodes ], t( rowsum( t( node.counts ), meta ) ),
                                               "FlowSOM", res$grid, as.integer( k ), res$seed )
            }
            out <- do.call( rbind, out )
        } else out <- test.clustering( res$clusters, res$counts, "PhenoGraph", NA, res$k, res$seed )
        utils::write.csv( out, stats.file( cluster.tag( file ) ), row.names = FALSE )
    }
}

if ( !is.null( fit.sessions ) ) parallel::stopCluster( fit.sessions )

# ---- Summary and recovery of the published findings ----------------------------------

read.stats <- function( f ) {
    d <- utils::read.csv( f, stringsAsFactors = FALSE, check.names = FALSE )
    d$feature <- as.character( d$feature )
    for ( col in c( "published.name", "published.match", "oracle.L1", "oracle.L2" ) )
        d[[ col ]] <- if ( is.null( d[[ col ]] ) ) "" else ifelse( is.na( d[[ col ]] ), "", as.character( d[[ col ]] ) )
    if ( is.null( d$n.scored ) ) d$n.scored <- NA_integer_
    d
}
results <- lapply( c( stats.file( c( "authors_published", "authors_mixed", "flowjo", "autogating" ) ),
                      stats.file( cluster.tag( cluster.files ) ) ), read.stats )
cols <- Reduce( intersect, lapply( results, names ) )
results <- do.call( rbind, lapply( results, `[`, cols ) )
results$id <- do.call( paste, c( results[ id.columns ], sep = "|" ) )

size.breaks <- c( 0, 0.01, 0.1, 1, 10, Inf )
size.names <- c( "below.0.01", "0.01.to.0.1", "0.1.to.1", "1.to.10", "above.10" )

summary <- do.call( rbind, lapply( split( results, paste( results$id, results$design, results$contrast, sep = "|" ) ), function( d ) {
    hit <- !is.na( d$q ) & d$q <= alpha
    size <- cut( d$median.pct, size.breaks, labels = size.names, right = FALSE )
    by.size <- c( stats::setNames( as.list( table( size ) ), paste0( "tests.", size.names ) ),
                  stats::setNames( as.list( table( size[ hit ] ) ), paste0( "hits.", size.names ) ) )
    cbind( d[ 1L, c( id.columns, "design", "contrast" ) ], tests = sum( !is.na( d$p ) ), hits = sum( hit ),
           hit.rate = sum( hit ) / sum( !is.na( d$p ) ),
           pi1 = max( 0, 1 - mean( d$p > 0.5, na.rm = TRUE ) / 0.5 ), as.data.frame( by.size ) )
} ) )
rownames( summary ) <- NULL
utils::write.csv( summary, file.path( cfg$out.dir, "stats_summary.csv" ), row.names = FALSE )

target.file <- file.path( cfg$out.dir, "stats", "cluster_targets.csv" )
cluster.evaluable <- if ( file.exists( target.file ) ) {
    ct <- utils::read.csv( target.file, stringsAsFactors = FALSE ); ct$published.name[ ct$evaluable ] } else character( 0 )

recovery <- do.call( rbind, lapply( split( results, results$id ), function( d ) {
    clustering <- !( d$method[ 1L ] %in% c( "Authors, published test", "Authors, mixed model", "FlowJo", "AutoGating" ) )
    do.call( rbind, lapply( unique( published$tissue ), function( pool ) {
        pub <- published[ published$tissue == pool, ]
        r <- d[ d$design == paste0( "disease:", pool ), ]
        tg <- pub[ pub$fig2a.filter, ]
        of.target <- function( t ) if ( clustering )
            vapply( strsplit( r$published.match, ";", fixed = TRUE ), function( s ) t %in% s, NA ) else r$published.name == t
        # Whether each published population is recovered under the p-value `pv`.
        recovered.by <- function( pv ) vapply( seq_len( nrow( tg ) ), function( i ) {
            t <- tg$population[ i ]
            can <- if ( clustering ) t %in% cluster.evaluable else any( r$published.name == t & !is.na( r$p ) )
            if ( !can ) return( NA )
            for ( cn in names( published.contrasts ) ) {
                dir <- tg[[ paste0( "dir.", published.contrasts[[ cn ]] ) ]][ i ]
                if ( is.na( dir ) || dir == "" ) next
                if ( any( r$contrast == cn & !is.na( pv ) & pv <= alpha &
                          sign( r$estimate ) == c( up = 1, down = -1 )[[ dir ]] & of.target( t ) ) ) return( TRUE )
            }
            FALSE
        }, NA )
        state <- recovered.by( r$p )
        state.adjusted <- recovered.by( r$q )
        rho <- NA_real_
        if ( !clustering ) {
            e <- do.call( rbind, lapply( names( published.contrasts ), function( cn ) {
                x <- r[ r$contrast == cn, ]
                i <- match( x$published.name, pub$population )
                data.frame( ours = x$estimate, theirs = pub[[ published.means[[ cn ]][ 1L ] ]][ i ] - pub[[ published.means[[ cn ]][ 2L ] ]][ i ] )
            } ) )
            e <- e[ stats::complete.cases( e ), ]
            if ( nrow( e ) > 2L ) rho <- stats::cor( e$ours, e$theirs, method = "spearman" )
        }
        cbind( d[ 1L, id.columns ], pool = pool, published = nrow( tg ), evaluable = sum( !is.na( state ) ),
               recovered = sum( state, na.rm = TRUE ), recovered.adjusted = sum( state.adjusted, na.rm = TRUE ),
               effect.correlation = rho )
    } ) )
} ) )
rownames( recovery ) <- NULL
utils::write.csv( recovery, file.path( cfg$out.dir, "stats_recovery.csv" ), row.names = FALSE )

# Tissue contrasts of the gating methods against the authors' table under the same model.
tissue <- results[ grepl( "^tissue:", results$design ), ]
reference <- tissue[ tissue$method == "Authors, mixed model", ]
agreement <- do.call( rbind, lapply( c( "FlowJo", "AutoGating" ), function( m )
    do.call( rbind, lapply( unique( reference$design ), function( dg ) {
        a <- reference[ reference$design == dg, ]
        b <- tissue[ tissue$method == m & tissue$design == dg, ]
        b <- b[ match( a$feature, b$feature ), ]
        both <- !is.na( a$p ) & !is.na( b$p )
        hit.a <- both & a$q <= alpha; hit.b <- both & b$q <= alpha
        data.frame( method = m, design = dg, populations = sum( both ), hits.authors = sum( hit.a ), hits.method = sum( hit.b ),
                    hits.both.same.direction = sum( hit.a & hit.b & sign( a$estimate ) == sign( b$estimate ) ),
                    effect.correlation = if ( sum( both ) > 2L )
                        stats::cor( a$estimate[ both ], b$estimate[ both ], method = "spearman" ) else NA_real_,
                    stringsAsFactors = FALSE )
    } ) ) ) )
utils::write.csv( agreement, file.path( cfg$out.dir, "stats_tissue_agreement.csv" ), row.names = FALSE )
message( sprintf( "Summarised %d methods and clusterings.", length( unique( results$id ) ) ) )
