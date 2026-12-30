# 04c_separation.R
#
# How well each method separates the reference populations, what that costs
# in compute time, what the clusters beyond one per population are, and
# three error measures that do not assume the reference is right.  Reads
# stored outputs only: the scoring events (01b), the FlowSOM and PhenoGraph
# result files (02, 03), scores_populations.csv (04), the count tables and
# sample_batch.csv (07).
#
# Separation.  A population is separated by a labelling under three
# criteria: oracle F1 of at least each value of cfg$sep.f1, and "owns a
# cluster", oracle recall of at least cfg$sep.recall (with oracle annotation
# a population with recall 0.5 or more is the plurality label of at least
# one cluster; for an L3 activation state at least one cluster is called
# positive within the parent).  Catch-all labels (cfg$sep.catch.all) are
# left out.  A clustering configuration (FlowSOM grid and k, FlowSOM nodes
# of a grid, PhenoGraph k) separates a population when at least
# cfg$sep.min.seeds of its seeds do.  Per family (FlowSOM with its nodes;
# PhenoGraph), level and criterion, the configuration chosen is the first,
# in order of median number of clusters, that separates every population,
# or, when none does, the one separating the largest fraction.  Levels: L1
# and L2 labels (hpap_levels.csv) and L3 activation states.  AutoGating is
# scored on its own labels and calls.
#
# Sensitivity.  The same with the oracle annotation learned on the scoring
# cells of half the donors (drawn within disease group, cfg$seed) and
# applied to the other half; every labelling is scored on that other half.
#
# Compute time of the configurations chosen: single run (FlowSOM build,
# metaclustering at that k and mapping; PhenoGraph kNN search, Jaccard
# weights, graph and Louvain), median over seeds; cumulative time of the
# sweep up to and including it in seed 1, in order of grid and then k
# (FlowSOM) or of k (PhenoGraph); clusters to annotate; seconds per million
# events processed (FlowSOM: built plus mapped).  AutoGating: setup and
# training (median of the runs in hpap/training_time.csv, time_training.R,
# when that file exists; shown apart as training.seconds) plus application
# of the trained model to every sample (events_summary.csv).
#
# Extraneous clusters, in seed 1 of the configurations chosen under full
# annotation, with the oracle labels of the level they were chosen for (L2
# for L3).  Extraneous: clusters minus the non-catch-all populations of the
# level.  Every cluster other than the largest of its oracle label is
# classified, in this order:
#   batch-driven  at least cfg$extra.donor.share of its scoring cells come
#                 from one donor, or the share of one instrument in it
#                 exceeds that instrument's share of the cluster's
#                 reference population by at least cfg$extra.batch.share;
#   untestable    it or its pair (below) has fewer than cfg$island.min.cells
#                 scoring cells;
#   over-split    paired with the nearest cluster of the same label
#                 (Euclidean distance between median profiles), cells
#                 projected onto the axis between the two medians,
#                 Hartigan's dip test (BH within the configuration): no
#                 density gap, adjusted p of at least 0.05;
#   distinct      a gap; listed with the three markers that differ most.
# The same dip test on the gatings: each L2 population against its nearest
# L2 sibling within the same L1 population, and each activation state
# against the rest of its parent.  It is done in the 23-marker space only,
# not in each gate's own channels.  At most cfg$island.max.cells cells per
# side, the same number on both sides.
#
# Reliability.  Intraclass correlation (one-way, ICC(1)) of each feature's
# logit proportion over the pLN parts within donor, for donors with at
# least two parts: the authors' table, FlowJo and AutoGating (columns of
# hpap_column_paths.csv, % of parent) and seed 1 of every clustering
# (clusters as % of all counted events).  Counts enter as (n + 0.5) /
# (N + 1), percentages clamped to [0.005%, 99.995%].
#
# Stability.  For every clustering configuration, the fraction of scoring
# cells whose oracle L2 label differs between two seeds, over all seed
# pairs.  AutoGating retrained on other training donors is not part of this
# script.
#
# External agreement.  Per sample and column of the authors' table, against
# FlowJo, AutoGating and seed 1 of every clustering: median absolute
# difference (percentage points) and Pearson r over samples.  A clustering
# gives a column when the column has a scoring rule (hpap_column_paths.csv)
# and its denominator is the anchor or a column with a rule: a cluster
# belongs to a population when at least cfg$stats.match.fraction of its
# scoring cells do, and percentages come from the cluster counts (FlowSOM:
# kept events; PhenoGraph: scoring events).
#
# Writes in cfg$out.dir/separation:
#   separation_configs.csv     per annotation (full, half), labelling or
#                              configuration, level and criterion: seeds,
#                              median clusters, populations, separated,
#                              fraction, all, failing populations;
#   separation_first.csv       per annotation, family, level and criterion:
#                              the configuration chosen, whether every
#                              population is separated, and its compute time;
#   scores_half.csv            population scores under half annotation;
#   extraneous_clusters.csv    every cluster of the configurations chosen:
#                              label, cells, largest of its label, donor and
#                              instrument shares, pair, dip, p, adjusted p,
#                              class, markers;
#   extraneous_summary.csv     per configuration chosen: clusters,
#                              populations, extraneous, and clusters per class;
#   gate_siblings_dip.csv      gating, kind, population, against, cells,
#                              dip, p, adjusted p, continuum;
#   reliability_features.csv   per method or configuration and feature: ICC,
#                              donors, median % of CD45+;
#   reliability_summary.csv    median ICC overall and per size class;
#   stability.csv              per configuration: seed pairs and the median,
#                              minimum and maximum fraction of cells changing
#                              oracle L2 label;
#   external_agreement.csv     per method or configuration and column:
#                              samples, median absolute difference, r;
#   external_summary.csv       medians of those over columns.
#
# Run in a fresh R session from the scripts folder, after 01b, 02, 03, 04 and 07:
#   source( "04c_separation.R" )

source( "compare_config.R" )
if ( !requireNamespace( "diptest", quietly = TRUE ) ) stop( "04c_separation.R needs the package diptest." )

sep.dir <- file.path( cfg$out.dir, "separation" )
dir.create( sep.dir, showWarnings = FALSE )
write.out <- function( d, f ) {
    rownames( d ) <- NULL
    utils::write.csv( d, file.path( sep.dir, f ), row.names = FALSE )
}
t.start <- Sys.time()
elapsed <- function() sprintf( "%.1f min", as.numeric( difftime( Sys.time(), t.start, units = "mins" ) ) )

# ---- Inputs --------------------------------------------------------------------------

samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )
batch.file <- file.path( cfg$out.dir, "sample_batch.csv" )
if ( !file.exists( batch.file ) ) stop( "04c_separation.R needs sample_batch.csv, written by 07_statistics.R." )
batch <- utils::read.csv( batch.file, stringsAsFactors = FALSE, colClasses = "character" )
samples$batch <- batch$batch[ match( samples$sample, batch$sample ) ]
activation <- utils::read.csv( file.path( cfg$compare.dir, "hpap_activation.csv" ),
                               stringsAsFactors = FALSE, check.names = FALSE )
paths <- utils::read.csv( file.path( cfg$compare.dir, cfg$column.paths ), check.names = FALSE, stringsAsFactors = FALSE )
paths[ is.na( paths ) ] <- ""

score.set <- read.score.set( cfg, samples$sample )
x <- score.set$expr[ , cfg$cluster.markers, drop = FALSE ]
score.set$expr <- NULL
ref <- list( L1 = score.set$labels$flowjo.L1, L2 = score.set$labels$flowjo.L2 )
ag <- list( L1 = score.set$labels$autogating.L1, L2 = score.set$labels$autogating.L2 )
calls <- score.set$act.flowjo
calls.ag <- score.set$act.autogating
scored <- ref$L1 != outside.label
cell.sample <- match( score.set$sample, samples$sample )
cell.donor <- samples$donor[ cell.sample ]
cell.batch <- samples$batch[ cell.sample ]
n.cells <- length( scored )
message( sprintf( "%d scoring cells, %d scored (%s)", n.cells, sum( scored ), elapsed() ) )

# Half of the donors in each disease group learn the oracle annotation; the
# other half are scored.
set.seed( cfg$seed )
donors <- unique( samples[ c( "donor", "group" ) ] )
train.donors <- unlist( lapply( split( donors$donor, donors$group ), function( d )
    d[ sample.int( length( d ), floor( length( d ) / 2 ) ) ] ) )
train <- scored & cell.donor %in% train.donors
test <- scored & !( cell.donor %in% train.donors )

# ---- Separation (full annotation, from scores_populations.csv) -----------------------

criteria <- c( stats::setNames( as.list( cfg$sep.f1 ), sprintf( "F1 >= %g", cfg$sep.f1 ) ),
               list( "owns a cluster" = NA ) )
config.key <- function( method, grid, k ) paste( method, grid, k, sep = "|" )
family.of <- function( method ) ifelse( method == "PhenoGraph", "PhenoGraph",
                                        ifelse( method == "AutoGating", "AutoGating", "FlowSOM" ) )

separation.table <- function( sc ) {
    sc <- sc[ !( sc$population %in% cfg$sep.catch.all ), , drop = FALSE ]
    sc$seed[ is.na( sc$seed ) ] <- 0L
    sc$config <- config.key( sc$method, sc$grid, sc$k )
    out <- list()
    for ( crit in names( criteria ) ) {
        sc$sep <- if ( is.na( criteria[[ crit ]] ) ) !is.na( sc$recall ) & sc$recall >= cfg$sep.recall else
            sc$f1 >= criteria[[ crit ]]
        out[[ crit ]] <- do.call( rbind, lapply( split( sc, paste( sc$config, sc$level, sep = "\r" ) ), function( d ) {
            seeds <- length( unique( d$seed ) )
            per.pop <- tapply( d$sep, d$population, sum )
            ok <- per.pop >= min( cfg$sep.min.seeds, seeds )
            data.frame( d[ 1L, c( "method", "grid", "k" ) ], level = d$level[ 1L ], criterion = crit, seeds = seeds,
                        n.clusters = stats::median( tapply( d$n.clusters, d$seed, `[`, 1L ) ),
                        populations = length( ok ), separated = sum( ok ), fraction = mean( ok ), all = all( ok ),
                        failing = paste( names( ok )[ !ok ], collapse = "; " ), stringsAsFactors = FALSE )
        } ) )
    }
    do.call( rbind, out )
}

first.configs <- function( tab ) {
    tab$family <- family.of( tab$method )
    do.call( rbind, lapply( split( tab, paste( tab$family, tab$level, tab$criterion ) ), function( d ) {
        d <- d[ order( d$n.clusters, -d$fraction ), , drop = FALSE ]
        i <- if ( any( d$all ) ) which( d$all )[ 1L ] else order( -d$fraction, d$n.clusters )[ 1L ]
        cbind( family = d$family[ i ], reached = any( d$all ), d[ i, setdiff( names( d ), "family" ) ] )
    } ) )
}

scores <- utils::read.csv( file.path( cfg$out.dir, "scores_populations.csv" ), stringsAsFactors = FALSE )
sep.full <- separation.table( scores )
first.full <- first.configs( sep.full )
chosen <- first.full[ first.full$family != "AutoGating", ]
chosen$class.level <- ifelse( chosen$level == "L3", "L2", chosen$level )
chosen <- unique( chosen[ c( "method", "grid", "k", "class.level" ) ] )
chosen$key <- config.key( chosen$method, chosen$grid, chosen$k )
message( sprintf( "Separation scored; %d configuration-level pairs for the extraneous clusters (%s)",
                  nrow( chosen ), elapsed() ) )

# ---- Helpers -------------------------------------------------------------------------

oracle.map <- function( cl, r ) {
    tab <- table( cl, r )
    stats::setNames( colnames( tab )[ max.col( tab, ties.method = "first" ) ], rownames( tab ) )
}

f1.row <- function( population, pred, truth ) {
    tp <- sum( pred & truth ); n.pred <- sum( pred ); n.ref <- sum( truth )
    prec <- if ( n.pred ) tp / n.pred else NA_real_
    rec <- if ( n.ref ) tp / n.ref else NA_real_
    data.frame( population = population, n.reference = n.ref, precision = prec, recall = rec,
                f1 = if ( tp ) 2 * prec * rec / ( prec + rec ) else 0, stringsAsFactors = FALSE )
}

# Scores on the test half: clusters annotated on the training half, or a
# gating's own labels and calls.
half.scores <- function( cl = NULL, labels = NULL, act = NULL ) {
    rows <- list()
    for ( lv in c( "L1", "L2" ) ) {
        pred <- if ( is.null( cl ) ) labels[[ lv ]][ test ] else {
            map <- oracle.map( cl[ train ], ref[[ lv ]][ train ] )
            p <- unname( map[ as.character( cl[ test ] ) ] )
            p[ is.na( p ) ] <- "Unassigned"
            p
        }
        rows[[ lv ]] <- cbind( level = lv, label.f1( pred, ref[[ lv ]][ test ] ) )
    }
    act.rows <- list()
    for ( i in seq_len( nrow( activation ) ) ) {
        a <- activation$label[ i ]
        truth <- calls[ , a ]
        par <- ref[[ activation$parent.level[ i ] ]] == activation$parent[ i ]
        te <- test & par
        if ( !any( te ) || anyNA( truth[ te ] ) ) next
        pred <- if ( is.null( cl ) ) act[ te, a ] else {
            tr <- train & par
            s <- rowsum( as.numeric( truth[ tr ] ), cl[ tr ] )
            n <- rowsum( rep( 1, sum( tr ) ), cl[ tr ] )
            as.character( cl[ te ] ) %in% rownames( s )[ s[ , 1L ] / n[ , 1L ] > 0.5 ]
        }
        if ( all( is.na( pred ) ) ) next
        pred[ is.na( pred ) ] <- FALSE
        act.rows[[ a ]] <- f1.row( a, pred, truth[ te ] )
    }
    if ( length( act.rows ) ) rows$L3 <- cbind( level = "L3", do.call( rbind, act.rows ) )
    do.call( rbind, rows )
}

# Dip test of two sets of cells (row indices), projected onto the axis
# between their medians; the same number of cells on each side.
dip.pair <- function( a, b ) {
    set.seed( cfg$seed )
    n <- min( length( a ), length( b ), cfg$island.max.cells )
    a <- a[ sample.int( length( a ), n ) ]; b <- b[ sample.int( length( b ), n ) ]
    axis <- apply( x[ a, , drop = FALSE ], 2L, stats::median ) - apply( x[ b, , drop = FALSE ], 2L, stats::median )
    if ( sum( axis^2 ) == 0 ) return( c( dip = NA_real_, p = NA_real_ ) )
    d <- diptest::dip.test( as.numeric( x[ c( a, b ), , drop = FALSE ] %*% ( axis / sqrt( sum( axis^2 ) ) ) ) )
    c( dip = unname( d$statistic ), p = d$p.value )
}

median.profiles <- function( members ) t( vapply( members, function( j )
    apply( x[ j, , drop = FALSE ], 2L, stats::median ), numeric( ncol( x ) ) ) )

classify.clusters <- function( cl, lev ) {
    i <- which( scored )
    ci <- cl[ i ]; r <- ref[[ lev ]][ i ]
    tab <- table( ci, r )
    ids <- rownames( tab ); size <- rowSums( tab )
    lab <- colnames( tab )[ max.col( tab, ties.method = "first" ) ]
    ord <- order( -size )
    primary <- logical( length( ids ) ); primary[ ord[ !duplicated( lab[ ord ] ) ] ] <- TRUE
    f <- factor( ci, levels = ids )
    members <- split( i, f )
    med <- median.profiles( members )
    donor.tab <- table( f, cell.donor[ i ] )
    donor.share <- apply( donor.tab, 1L, max ) / size
    batch.share <- unclass( table( f, cell.batch[ i ] ) ) / size
    pop.share <- prop.table( table( r, cell.batch[ i ] ), 1L )
    batch.excess <- apply( batch.share - unclass( pop.share )[ lab, colnames( batch.share ), drop = FALSE ], 1L, max )
    out <- data.frame( cluster = ids, label = lab, cells = as.integer( size ), largest = primary,
                       donor.share = as.numeric( donor.share ), batch.excess = as.numeric( batch.excess ),
                       pair = NA_character_, dip = NA_real_, p = NA_real_, class = "", markers = "",
                       stringsAsFactors = FALSE )
    for ( j in which( !primary ) ) {
        if ( out$donor.share[ j ] >= cfg$extra.donor.share || out$batch.excess[ j ] >= cfg$extra.batch.share ) {
            out$class[ j ] <- "batch-driven"; next
        }
        same <- setdiff( which( lab == lab[ j ] ), j )
        near <- same[ which.min( colSums( ( t( med[ same, , drop = FALSE ] ) - med[ j, ] )^2 ) ) ]
        out$pair[ j ] <- ids[ near ]
        top <- order( -abs( med[ j, ] - med[ near, ] ) )[ 1:3 ]
        out$markers[ j ] <- paste( sprintf( "%s %+.2f", colnames( x )[ top ], med[ j, top ] - med[ near, top ] ), collapse = "; " )
        if ( size[ j ] < cfg$island.min.cells || size[ near ] < cfg$island.min.cells ) {
            out$class[ j ] <- "untestable"; next
        }
        d <- dip.pair( members[[ j ]], members[[ near ]] )
        out$dip[ j ] <- d[[ "dip" ]]; out$p[ j ] <- d[[ "p" ]]
    }
    out$p.adj <- stats::p.adjust( out$p, "BH" )
    tested <- !is.na( out$p.adj )
    out$class[ tested ] <- ifelse( out$p.adj[ tested ] >= 0.05, "over-split", "distinct" )
    out
}

# Logit proportions; counts as (n + 0.5) / (N + 1).
logit.counts <- function( n, N ) {
    if ( is.null( dim( N ) ) ) N <- matrix( N, nrow( n ), ncol( n ) )
    y <- stats::qlogis( ( n + 0.5 ) / ( N + 1 ) )
    y[ is.na( N ) | N <= 0 ] <- NA
    y
}
logit.pct <- function( pct ) stats::qlogis( pmin( pmax( pct / 100, 5e-5 ), 1 - 5e-5 ) )

pln <- which( samples$tissue %in% cfg$stats.pools$pLN )
icc1 <- function( y ) {
    y <- y[ pln, , drop = FALSE ]
    g.all <- samples$donor[ pln ]
    t( apply( y, 2L, function( v ) {
        ok <- !is.na( v )
        v <- v[ ok ]; g <- g.all[ ok ]
        keep <- g %in% names( which( table( g ) >= 2L ) )
        v <- v[ keep ]; g <- factor( g[ keep ] )
        a <- nlevels( g ); N <- length( v )
        if ( a < 3L ) return( c( NA_real_, a ) )
        n.i <- tabulate( g ); m.i <- as.numeric( tapply( v, g, mean ) )
        msb <- sum( n.i * ( m.i - mean( v ) )^2 ) / ( a - 1 )
        msw <- sum( ( v - m.i[ as.integer( g ) ] )^2 ) / ( N - a )
        k0 <- ( N - sum( n.i^2 ) / N ) / ( a - 1 )
        den <- msb + ( k0 - 1 ) * msw
        c( if ( den > 0 ) ( msb - msw ) / den else NA_real_, a )
    } ) )
}

reliability.rows <- function( id, y, size ) {
    r <- icc1( y )
    cbind( id, feature = colnames( y ), icc = r[ , 1L ], donors = r[ , 2L ], median.pct = unname( size ),
           stringsAsFactors = FALSE )
}

agreement.rows <- function( id, pct, columns ) {
    a <- authors[ , columns, drop = FALSE ]
    do.call( rbind, lapply( seq_along( columns ), function( j ) {
        ok <- !is.na( a[ , j ] ) & !is.na( pct[ , j ] ) & is.finite( pct[ , j ] )
        r <- if ( sum( ok ) > 2L && stats::sd( a[ ok, j ] ) > 0 && stats::sd( pct[ ok, j ] ) > 0 )
            stats::cor( a[ ok, j ], pct[ ok, j ] ) else NA_real_
        cbind( id, column = columns[ j ], samples = sum( ok ),
               median.abs.diff = if ( any( ok ) ) stats::median( abs( a[ ok, j ] - pct[ ok, j ] ) ) else NA_real_,
               r = r, stringsAsFactors = FALSE )
    } ) )
}

id.frame <- function( method, grid = NA, k = NA, seed = NA )
    data.frame( method = method, grid = grid, k = k, seed = seed, stringsAsFactors = FALSE )

# ---- Authors' table, FlowJo and AutoGating -----------------------------------------------

a.tab <- utils::read.csv( file.path( cfg$data.dir, cfg$authors.csv ), check.names = FALSE, stringsAsFactors = FALSE )
a.tab <- a.tab[ match( samples$sample, paste( a.tab$`HPAP Donor`, a.tab$Tissue, sep = "_" ) ), paths$csv.column ]
authors <- sapply( a.tab, function( v ) suppressWarnings( as.numeric( sub( "%$", "", v ) ) ) )
authors <- matrix( authors, nrow( samples ), dimnames = list( samples$sample, paths$csv.column ) )

keys <- utils::read.csv( file.path( cfg$out.dir, "population_keys.csv" ), stringsAsFactors = FALSE, check.names = FALSE )
gating.counts <- function( m ) {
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
    n <- counts[ , k.num[ found ], drop = FALSE ]; N <- counts[ , k.den[ found ], drop = FALSE ]
    colnames( n ) <- colnames( N ) <- paths$csv.column[ found ]
    list( n = n, N = N, anchor = counts[ , k.anchor ] )
}

reliability <- list(); agreement <- list()
gating.size <- NULL
for ( m in c( "flowjo", "autogating" ) ) {
    name <- c( flowjo = "FlowJo", autogating = "AutoGating" )[[ m ]]
    g <- gating.counts( m )
    size <- apply( 100 * g$n / g$anchor, 2L, stats::median, na.rm = TRUE )
    if ( m == "flowjo" ) gating.size <- size
    reliability[[ name ]] <- reliability.rows( id.frame( name ), logit.counts( g$n, g$N ), size )
    pct <- 100 * g$n / g$N
    pct[ !is.finite( pct ) ] <- NA
    agreement[[ name ]] <- agreement.rows( id.frame( name ), pct, colnames( pct ) )
}
reliability[[ "Authors" ]] <- reliability.rows( id.frame( "Authors" ), logit.pct( authors ),
                                                gating.size[ match( colnames( authors ), names( gating.size ) ) ] )

# Columns a clustering can give: a scoring rule for the column and for its
# denominator (or the anchor as denominator); cells x columns membership.
split.list <- function( s ) if ( nzchar( s ) ) strsplit( s, ";", fixed = TRUE )[[ 1L ]] else character( 0 )
rule.member <- function( i ) {
    m <- ref[[ paths$score.level[ i ] ]] %in% split.list( paths$score.label[ i ] )
    for ( s in split.list( paths$score.pos[ i ] ) ) m <- m & calls[ , s ]
    for ( s in split.list( paths$score.neg[ i ] ) ) m <- m & !calls[ , s ]
    m[ scored ]
}
has.rule <- nzchar( paths$score.level )
member <- matrix( 0L, sum( scored ), nrow( paths ) )
for ( i in which( has.rule ) ) {
    m <- rule.member( i )
    if ( anyNA( m ) ) has.rule[ i ] <- FALSE else member[ , i ] <- as.integer( m )
}
den.col <- match( paths$denominator.path, paths$flowjo.path )
den.anchor <- paths$denominator.path == cfg$anchor.flowjo
den.rule <- !is.na( den.col ) & has.rule[ ifelse( is.na( den.col ), 1L, den.col ) ]
cluster.columns <- which( has.rule & ( den.anchor | den.rule ) )
member.cols <- sort( unique( c( cluster.columns, den.col[ cluster.columns[ !den.anchor[ cluster.columns ] ] ] ) ) )
member <- member[ , member.cols, drop = FALSE ]
message( sprintf( "Gating reliability and agreement done; %d columns can be given by the clusterings (%s)",
                  length( cluster.columns ), elapsed() ) )

# ---- Clusterings ---------------------------------------------------------------------

half.rows <- list()
half.rows[[ "AutoGating" ]] <- cbind( id.frame( "AutoGating" ), n.clusters = NA,
                                      half.scores( labels = ag, act = calls.ag ) )
stability <- list(); extraneous <- list(); run.times <- list()
l2.levels <- sort( unique( ref$L2[ scored ] ) )

process.clustering <- function( method, grid, k, by.seed, counts1 ) {
    key <- config.key( method, grid, k )
    for ( s in names( by.seed ) ) {
        cl <- by.seed[[ s ]]
        half.rows[[ paste( key, s ) ]] <<- cbind( id.frame( method, grid, k, as.integer( s ) ),
                                                  n.clusters = length( unique( cl ) ), half.scores( cl = cl ) )
    }
    codes <- lapply( by.seed, function( cl ) match( oracle.labels( cl[ scored ], ref$L2[ scored ] ), l2.levels ) )
    if ( length( codes ) > 1L ) {
        pairs <- utils::combn( length( codes ), 2L )
        changed <- apply( pairs, 2L, function( p ) mean( codes[[ p[ 1L ] ]] != codes[[ p[ 2L ] ]] ) )
        stability[[ key ]] <<- data.frame( id.frame( method, grid, k ), seeds = length( codes ), pairs = ncol( pairs ),
                                           median.changed = stats::median( changed ), min.changed = min( changed ),
                                           max.changed = max( changed ) )
    }
    if ( !( "1" %in% names( by.seed ) ) ) return( invisible( NULL ) )
    cl <- by.seed[[ "1" ]]
    id <- id.frame( method, grid, k, 1L )

    # Reliability, clusters as % of all counted events.
    total <- rowSums( counts1 )
    size <- apply( 100 * counts1 / total, 2L, stats::median, na.rm = TRUE )
    reliability[[ key ]] <<- reliability.rows( id, logit.counts( counts1, total ), size )

    # External agreement through cluster membership of the columns' populations.
    cs <- cl[ scored ]
    frac <- rowsum( member, cs ) / rowsum( rep( 1L, length( cs ) ), cs )[ , 1L ]
    frac <- frac[ match( colnames( counts1 ), rownames( frac ) ), , drop = FALSE ]
    in.pop <- !is.na( frac ) & frac >= cfg$stats.match.fraction
    pop <- counts1 %*% ( in.pop * 1 )
    colnames( pop ) <- paths$csv.column[ member.cols ]
    num <- pop[ , paths$csv.column[ cluster.columns ], drop = FALSE ]
    den <- vapply( cluster.columns, function( j ) if ( den.anchor[ j ] ) total else pop[ , paths$csv.column[ den.col[ j ] ] ],
                   numeric( nrow( counts1 ) ) )
    pct <- 100 * num / den
    pct[ !is.finite( pct ) ] <- NA
    agreement[[ key ]] <<- agreement.rows( id, pct, paths$csv.column[ cluster.columns ] )

    for ( lev in chosen$class.level[ chosen$key == key ] ) {
        extraneous[[ paste( key, lev ) ]] <<- cbind( id, level = lev, classify.clusters( cl, lev ) )
        message( sprintf( "  extraneous clusters classified: %s, %s", key, lev ) )
    }
    invisible( NULL )
}

fs.files <- list.files( file.path( cfg$out.dir, "flowsom" ), "^grid[0-9]+_seed[0-9]+\\.rds$", full.names = TRUE )
fs.grid <- as.integer( sub( "^grid([0-9]+)_.*", "\\1", basename( fs.files ) ) )
pg.files <- list.files( file.path( cfg$out.dir, "phenograph" ), "^k[0-9]+_seed[0-9]+\\.rds$", full.names = TRUE )
pg.k <- as.integer( sub( "^k([0-9]+)_.*", "\\1", basename( pg.files ) ) )

flowsom.grid <- function( grid ) {
    res <- lapply( fs.files[ fs.grid == grid ], readRDS )
    names( res ) <- vapply( res, function( r ) as.character( r$seed ), "" )
    for ( r in res ) {
        base <- r$seconds$build + r$seconds$map
        mapped <- sum( r$node.counts )
        run.times[[ paste( grid, r$seed, "nodes" ) ]] <<- data.frame( method = "FlowSOM nodes", grid = grid, k = grid^2,
            seed = r$seed, single = base, increment = base, order = 0, events = n.cells + mapped )
        for ( k in names( r$meta ) ) run.times[[ paste( grid, r$seed, k ) ]] <<- data.frame(
            method = "FlowSOM", grid = grid, k = as.integer( k ), seed = r$seed,
            single = base + r$seconds$meta[[ k ]], increment = r$seconds$meta[[ k ]], order = as.integer( k ),
            events = n.cells + mapped )
    }
    node.counts <- res[[ "1" ]]$node.counts
    colnames( node.counts ) <- seq_len( ncol( node.counts ) )
    node.counts <- node.counts[ match( samples$sample, rownames( node.counts ) ), , drop = FALSE ]
    process.clustering( "FlowSOM nodes", grid, grid^2, lapply( res, `[[`, "nodes" ), node.counts )
    for ( k in names( res[[ 1L ]]$meta ) ) {
        meta1 <- res[[ "1" ]]$meta[[ k ]]
        process.clustering( "FlowSOM", grid, as.integer( k ), lapply( res, function( r ) r$meta[[ k ]][ r$nodes ] ),
                            t( rowsum( t( node.counts ), meta1 ) ) )
    }
    rm( res )
    message( sprintf( "FlowSOM grid %d done (%s)", grid, elapsed() ) )
}

phenograph.k <- function( k ) {
    res <- lapply( pg.files[ pg.k == k ], readRDS )
    names( res ) <- vapply( res, function( r ) as.character( r$seed ), "" )
    for ( r in res ) run.times[[ paste( "pg", k, r$seed ) ]] <<- data.frame( method = "PhenoGraph", grid = NA, k = k, seed = r$seed,
        single = r$seconds$knn + r$seconds$jaccard + r$seconds$graph + r$seconds$louvain,
        increment = r$seconds$jaccard + r$seconds$graph + r$seconds$louvain, order = k, events = n.cells,
        knn = r$seconds$knn )
    counts1 <- res[[ "1" ]]$counts
    counts1 <- counts1[ match( samples$sample, rownames( counts1 ) ), , drop = FALSE ]
    process.clustering( "PhenoGraph", NA, k, lapply( res, `[[`, "clusters" ), counts1 )
    rm( res )
    message( sprintf( "PhenoGraph k %d done (%s)", k, elapsed() ) )
}

# One FlowSOM grid or PhenoGraph k per task, cfg$sep.workers in parallel; the rows
# are put together in the order of the tasks.
tasks <- c( lapply( sort( unique( fs.grid ) ), function( g ) c( flowsom = g ) ), lapply( sort( unique( pg.k ) ), function( k ) c( phenograph = k ) ) )
collected <- c( "half.rows", "stability", "extraneous", "run.times", "reliability", "agreement" )
run.task <- function( task ) {
    for ( n in collected ) assign( n, list(), envir = globalenv() )
    if ( names( task ) == "flowsom" ) flowsom.grid( task[[ 1L ]] ) else phenograph.k( task[[ 1L ]] )
    mget( collected, envir = globalenv() )
}
gating.rows <- mget( collected, envir = globalenv() )
workers <- min( cfg$sep.workers, length( tasks ) )
if ( workers > 1L ) {
    cl <- parallel::makeCluster( workers )
    parallel::clusterExport( cl, setdiff( ls( globalenv() ), c( "cl", "score.set", "scores", "gating.rows" ) ) )
    done <- parallel::parLapplyLB( cl, tasks, run.task, chunk.size = 1L )
    parallel::stopCluster( cl )
} else done <- lapply( tasks, run.task )
for ( n in collected ) assign( n, do.call( c, c( list( gating.rows[[ n ]] ), lapply( done, `[[`, n ) ) ) )
rm( done )
message( sprintf( "Clusterings done (%s)", elapsed() ) )

# ---- Separation under half annotation, compute time ----------------------------------

scores.half <- do.call( rbind, half.rows )
sep.half <- separation.table( scores.half )
first.half <- first.configs( sep.half )
sep.all <- rbind( cbind( annotation = "full", sep.full ), cbind( annotation = "half", sep.half ) )
first <- rbind( cbind( annotation = "full", first.full ), cbind( annotation = "half", first.half ) )

times <- do.call( rbind, lapply( run.times, function( d ) { if ( is.null( d$knn ) ) d$knn <- NA_real_; d } ) )
times$key <- config.key( times$method, times$grid, times$k )
s1 <- times[ times$seed == 1L, ]
s1 <- s1[ order( s1$method == "PhenoGraph", s1$grid, s1$order ), ]
s1$cumulative <- stats::ave( s1$increment, s1$method == "PhenoGraph", FUN = cumsum ) +
    ifelse( s1$method == "PhenoGraph", s1$knn, 0 )
ev <- utils::read.csv( file.path( cfg$out.dir, "events_summary.csv" ), stringsAsFactors = FALSE )
ag.seconds <- sum( ev$seconds.autogating ); ag.events <- sum( ev$n.after.qc )
train.file <- file.path( cfg$out.dir, "training_time.csv" )
ag.training <- if ( file.exists( train.file ) ) {
    tt <- utils::read.csv( train.file, stringsAsFactors = FALSE )
    sum( vapply( c( "setup", "training" ), function( s ) stats::median( tt$seconds[ tt$step == s ] ), 0 ) )
} else NA_real_

first$key <- config.key( first$method, first$grid, first$k )
first$single.seconds <- vapply( first$key, function( k ) stats::median( times$single[ times$key == k ] ), 0 )
first$cumulative.seconds <- s1$cumulative[ match( first$key, s1$key ) ]
first$events <- times$events[ match( first$key, times$key ) ]
is.ag <- first$method == "AutoGating"
first$training.seconds <- ifelse( is.ag, ag.training, NA_real_ )
first$single.seconds[ is.ag ] <- ag.seconds + ifelse( is.na( ag.training ), 0, ag.training )
first$cumulative.seconds[ is.ag ] <- first$single.seconds[ is.ag ]
first$events[ is.ag ] <- ag.events
first$seconds.per.million <- first$single.seconds / first$events * 1e6
first$key <- NULL

write.out( sep.all, "separation_configs.csv" )
write.out( first, "separation_first.csv" )
write.out( scores.half, "scores_half.csv" )
message( sprintf( "Separation written (%s)", elapsed() ) )

# ---- Extraneous clusters -------------------------------------------------------------

extra <- do.call( rbind, extraneous )
write.out( extra, "extraneous_clusters.csv" )
n.pops <- function( lev ) length( setdiff( unique( ref[[ lev ]][ scored ] ), cfg$sep.catch.all ) )
classes <- c( "batch-driven", "over-split", "distinct", "untestable" )
extra.summary <- do.call( rbind, lapply( split( extra, paste( extra$method, extra$grid, extra$k, extra$level ) ), function( d ) {
    cnt <- table( factor( d$class[ !d$largest ], levels = classes ) )
    cbind( d[ 1L, c( "method", "grid", "k", "seed", "level" ) ], clusters = nrow( d ), populations = n.pops( d$level[ 1L ] ),
           extraneous = nrow( d ) - n.pops( d$level[ 1L ] ), beyond.largest = sum( !d$largest ),
           as.data.frame( as.list( stats::setNames( as.integer( cnt ), gsub( "-", ".", classes ) ) ) ) )
} ) )
write.out( extra.summary, "extraneous_summary.csv" )

# ---- Dip test on the gatings ---------------------------------------------------------

sibling.tests <- function( name, lab, act, keep ) {
    i <- which( keep )
    l1 <- lab$L1[ i ]; l2 <- lab$L2[ i ]
    l2.size <- table( l2 )
    l2.pops <- names( l2.size )[ l2.size >= cfg$island.min.cells ]
    members <- split( i, factor( l2, levels = l2.pops ) )
    parent <- vapply( members, function( j ) names( which.max( table( lab$L1[ j ] ) ) ), "" )
    med <- median.profiles( members )
    rows <- list(); done <- character( 0 )
    for ( p in setdiff( l2.pops, cfg$sep.catch.all ) ) {
        sib <- setdiff( l2.pops[ parent == parent[ p ] ], p )
        if ( !length( sib ) ) next
        near <- sib[ which.min( colSums( ( t( med[ sib, , drop = FALSE ] ) - med[ p, ] )^2 ) ) ]
        pair <- paste( sort( c( p, near ) ), collapse = "\r" )
        if ( pair %in% done ) next
        done <- c( done, pair )
        d <- dip.pair( members[[ p ]], members[[ near ]] )
        rows[[ pair ]] <- data.frame( gating = name, kind = "L2 sibling", population = p, against = near,
                                      cells = length( members[[ p ]] ), cells.against = length( members[[ near ]] ),
                                      dip = d[[ "dip" ]], p = d[[ "p" ]], stringsAsFactors = FALSE )
    }
    for ( j in seq_len( nrow( activation ) ) ) {
        a <- activation$label[ j ]
        if ( !( a %in% colnames( act ) ) ) next
        par <- keep & lab[[ activation$parent.level[ j ] ]] == activation$parent[ j ]
        pos <- which( par & act[ , a ] %in% TRUE ); neg <- which( par & act[ , a ] %in% FALSE )
        if ( length( pos ) < cfg$island.min.cells || length( neg ) < cfg$island.min.cells ) next
        d <- dip.pair( pos, neg )
        rows[[ a ]] <- data.frame( gating = name, kind = "activation", population = a,
                                   against = paste( activation$parent[ j ], "rest" ),
                                   cells = length( pos ), cells.against = length( neg ),
                                   dip = d[[ "dip" ]], p = d[[ "p" ]], stringsAsFactors = FALSE )
    }
    out <- do.call( rbind, rows )
    out$p.adj <- stats::p.adjust( out$p, "BH" )
    out$continuum <- out$p.adj >= 0.05
    out
}
siblings <- rbind( sibling.tests( "FlowJo", ref, calls, scored ),
                   sibling.tests( "AutoGating", ag, calls.ag, scored & ag$L1 != outside.label ) )
write.out( siblings, "gate_siblings_dip.csv" )
message( sprintf( "Extraneous clusters and gate siblings written (%s)", elapsed() ) )

# ---- Reliability, stability, external agreement --------------------------------------

rel <- do.call( rbind, reliability )
write.out( rel, "reliability_features.csv" )
size.breaks <- c( 0, 0.01, 0.1, 1, 10, Inf )
size.names <- c( "below.0.01", "0.01.to.0.1", "0.1.to.1", "1.to.10", "above.10" )
rel$size <- cut( rel$median.pct, size.breaks, labels = size.names, right = FALSE )
rel.summary <- do.call( rbind, lapply( split( rel, paste( rel$method, rel$grid, rel$k ) ), function( d ) {
    by.size <- vapply( size.names, function( s ) stats::median( d$icc[ d$size %in% s ], na.rm = TRUE ), 0 )
    cbind( d[ 1L, c( "method", "grid", "k", "seed" ) ], features = sum( !is.na( d$icc ) ),
           median.icc = stats::median( d$icc, na.rm = TRUE ),
           as.data.frame( as.list( stats::setNames( by.size, paste0( "median.icc.", size.names ) ) ) ) )
} ) )
write.out( rel.summary, "reliability_summary.csv" )

write.out( do.call( rbind, stability ), "stability.csv" )

agr <- do.call( rbind, agreement )
write.out( agr, "external_agreement.csv" )
agr.summary <- do.call( rbind, lapply( split( agr, paste( agr$method, agr$grid, agr$k ) ), function( d )
    cbind( d[ 1L, c( "method", "grid", "k", "seed" ) ], columns = sum( d$samples > 0 ),
           median.abs.diff = stats::median( d$median.abs.diff, na.rm = TRUE ),
           median.r = stats::median( d$r, na.rm = TRUE ) ) ) )
write.out( agr.summary, "external_summary.csv" )
message( sprintf( "04c_separation.R finished (%s).", elapsed() ) )
