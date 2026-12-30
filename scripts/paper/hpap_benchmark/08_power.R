# 08_power.R
#
# Permutation null and donor-subsampling power of the differential-abundance
# tests, for the authors' table, FlowJo, AutoGating and seed 1 of the
# clusterings tested by 07.
#
# Test.  One donor-level test shared by every method, fast enough to repeat
# thousands of times.  Each sample's feature is a logit proportion (counts
# as (n + 0.5) / (N + 1); the authors' percentages clamped to [0.005%,
# 99.995%]), averaged over the donor's samples in the pool.
#   disease:<pool>  one-way linear model of the donor values on group (ND,
#                   AAb+, T1D) with pooled variance; t tests of AAb+ vs ND,
#                   T1D vs ND and T1D vs AAb+;
#   tissue:<a>-<b>  paired t test of the donor differences between the two
#                   pools, donors with both.
# p-values adjusted (BH) within method, clustering, denominator, design and
# contrast.  Computed in closed form for all features of a draw at once.
# It is not 07's binomial mixed model: the full-cohort results here are the
# reference for the resamplings, so all of them use this test.
#
# Features as in 07: gated populations as % of parent (hpap_column_paths.csv);
# clusters as % of all counted events and as % of the clusters sharing their
# oracle L1 label, with the oracle labels and published matches written by
# 07 in stats/.  In each pool, features with fewer than cfg$stats.min.events
# events are not tested.
#
# Published findings recovered, as in 07: a published population of the
# authors' Fig. 2a set (p < 0.01) is recovered when one of its published
# contrasts has the same direction with p <= cfg$stats.alpha (for a
# clustering, in a cluster matching the population).
#
# Permutation null (disease designs).  Group labels permuted over the donors
# of the pool, cfg$power.permutations times, the same permutations for every
# method: hits (q <= alpha) and nominal hits (p <= alpha) per contrast, and
# published populations recovered per pool, against the observed values.
#
# Donor subsampling.  For each n in cfg$power.n, cfg$power.draws draws
# without replacement, the same draws for every method: n donors per group
# (disease designs; a group with fewer donors gives all of them) or n donors
# with both pools (tissue designs).  Per draw: hits, the fraction of the
# method's own full-cohort hits found again (q <= alpha, same direction),
# and published populations recovered.
#
# Writes in cfg$out.dir/power:
#   full.csv                    per method, design and contrast: tests,
#                               hits, nominal hits;
#   permutation.csv             per method, design and contrast: observed
#                               hits and nominal hits; over permutations,
#                               mean and 95th percentile of each, fraction
#                               with at least one hit, and the fraction with
#                               at least the observed nominal hits;
#   permutation_recovery.csv    per method and pool: published populations
#                               evaluable and recovered; over permutations,
#                               mean and 95th percentile recovered and the
#                               fraction with at least the observed number;
#   subsampling.csv             per method, design, contrast and n: donors
#                               drawn (median), full-cohort hits, mean hits,
#                               mean fraction of the full-cohort hits found;
#   subsampling_recovery.csv    per method, pool and n: full-cohort recovered,
#                               mean, lower and upper quartile recovered.
#
# Run in a fresh R session from the scripts folder, after 07:
#   source( "08_power.R" )

source( "compare_config.R" )

alpha <- cfg$stats.alpha
pw.dir <- file.path( cfg$out.dir, "power" )
dir.create( pw.dir, showWarnings = FALSE )
write.out <- function( d, f ) {
    rownames( d ) <- NULL
    utils::write.csv( d, file.path( pw.dir, f ), row.names = FALSE )
}
t.start <- Sys.time()
elapsed <- function() sprintf( "%.1f min", as.numeric( difftime( Sys.time(), t.start, units = "mins" ) ) )

# ---- Samples, designs and resamplings ------------------------------------------------

samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )
samples$pool <- NA_character_
for ( p in names( cfg$stats.pools ) ) samples$pool[ samples$tissue %in% cfg$stats.pools[[ p ]] ] <- p
groups <- c( "ND", "AAb+", "T1D" )
contrasts <- list( "AAb+ vs ND" = c( 2L, 1L ), "T1D vs ND" = c( 3L, 1L ), "T1D vs AAb+" = c( 3L, 2L ) )

pool.donors <- lapply( stats::setNames( names( cfg$stats.pools ), names( cfg$stats.pools ) ), function( p )
    sort( unique( samples$donor[ samples$pool %in% p ] ) ) )
donor.group <- samples$group[ match( unique( samples$donor ), samples$donor ) ]
names( donor.group ) <- unique( samples$donor )

set.seed( cfg$seed )
disease <- lapply( stats::setNames( cfg$stats.disease.pools, cfg$stats.disease.pools ), function( p ) {
    g <- match( donor.group[ pool.donors[[ p ]] ], groups )
    perms <- replicate( cfg$power.permutations, sample( g ), simplify = FALSE )
    draws <- lapply( stats::setNames( cfg$power.n, cfg$power.n ), function( n )
        replicate( cfg$power.draws, {
            d <- integer( length( g ) )
            for ( j in seq_along( groups ) ) {
                w <- which( g == j )
                d[ w[ sample.int( length( w ), min( n, length( w ) ) ) ] ] <- j
            }
            d
        }, simplify = FALSE ) )
    list( g = g, perms = perms, draws = draws )
} )
tissue <- lapply( cfg$stats.tissue.contrasts, function( tc ) {
    both <- intersect( pool.donors[[ tc[ 1L ] ]], pool.donors[[ tc[ 2L ] ]] )
    draws <- lapply( stats::setNames( cfg$power.n, cfg$power.n ), function( n )
        replicate( cfg$power.draws, sort( sample.int( length( both ), min( n, length( both ) ) ) ), simplify = FALSE ) )
    list( pools = tc, donors = both, draws = draws, id = paste0( "tissue:", paste( tc, collapse = "-" ) ) )
} )

# ---- Tests ---------------------------------------------------------------------------

#' Donor values: mean over the donor's samples in the pool (donors x features).
donor.values <- function( y, pool ) {
    rows <- which( samples$pool %in% pool )
    f <- factor( samples$donor[ rows ], levels = pool.donors[[ pool ]] )
    y0 <- y[ rows, , drop = FALSE ]
    m <- !is.na( y0 )
    y0[ !m ] <- 0
    v <- rowsum( y0, f, reorder = TRUE ) / rowsum( m * 1, f, reorder = TRUE )
    v[ !is.finite( v ) ] <- NA
    v
}

bh <- function( p ) {
    q <- p
    for ( j in seq_len( ncol( p ) ) ) q[ , j ] <- stats::p.adjust( p[ , j ], "BH" )
    q
}

#' Disease contrasts for a group assignment `g` over the donors of Y
#' (0 = not drawn): estimate and p, features x contrasts.
disease.test <- function( Y, g ) {
    M <- !is.na( Y ); Y0 <- Y; Y0[ !M ] <- 0
    G <- outer( g, seq_along( groups ), "==" ) * 1
    n <- crossprod( G, M * 1 ); s <- crossprod( G, Y0 ); ss <- crossprod( G, Y0^2 )
    m <- s / n
    within <- pmax( ss - s * m, 0 )
    within[ n == 0 ] <- 0
    df <- colSums( n ) - colSums( n > 0 )
    s2 <- colSums( within ) / df
    est <- p <- matrix( NA_real_, ncol( Y ), length( contrasts ) )
    for ( j in seq_along( contrasts ) ) {
        a <- contrasts[[ j ]][ 1L ]; b <- contrasts[[ j ]][ 2L ]
        se <- sqrt( s2 * ( 1 / n[ a, ] + 1 / n[ b, ] ) )
        ok <- n[ a, ] > 0 & n[ b, ] > 0 & df > 0 & is.finite( se ) & se > 0
        e <- m[ a, ] - m[ b, ]
        est[ ok, j ] <- e[ ok ]
        p[ ok, j ] <- 2 * stats::pt( -abs( e[ ok ] / se[ ok ] ), df[ ok ] )
    }
    list( est = est, p = p, q = bh( p ) )
}

#' Paired contrast of donor differences D (donors x features) over rows idx.
paired.test <- function( D, idx ) {
    d <- D[ idx, , drop = FALSE ]
    M <- !is.na( d ); n <- colSums( M ); d[ !M ] <- 0
    m <- colSums( d ) / n
    se <- sqrt( pmax( colSums( d^2 ) - n * m^2, 0 ) / ( n - 1 ) / n )
    ok <- n >= 3 & is.finite( se ) & se > 0
    est <- p <- matrix( NA_real_, ncol( D ), 1L )
    est[ ok, 1L ] <- m[ ok ]
    p[ ok, 1L ] <- 2 * stats::pt( -abs( m[ ok ] / se[ ok ] ), n[ ok ] - 1 )
    list( est = est, p = p, q = bh( p ) )
}

hits.of <- function( r ) colSums( !is.na( r$q ) & r$q <= alpha )
nominal.of <- function( r ) colSums( !is.na( r$p ) & r$p <= alpha )
found.of <- function( r, full ) {
    h <- !is.na( full$q ) & full$q <= alpha
    f <- h & !is.na( r$q ) & r$q <= alpha & sign( r$est ) == sign( full$est )
    ifelse( colSums( h ) > 0, colSums( f ) / colSums( h ), NA_real_ )
}

# ---- Published findings --------------------------------------------------------------

published <- utils::read.csv( file.path( cfg$compare.dir, cfg$published.tests ), check.names = FALSE, stringsAsFactors = FALSE )
published.contrasts <- c( "AAb+ vs ND" = "AAb_ND", "T1D vs ND" = "T1D_ND", "T1D vs AAb+" = "T1D_AAb" )
target.file <- file.path( cfg$out.dir, "stats", "cluster_targets.csv" )
cluster.evaluable <- if ( file.exists( target.file ) ) {
    ct <- utils::read.csv( target.file, stringsAsFactors = FALSE ); ct$published.name[ ct$evaluable ] } else character( 0 )

#' (target, feature, contrast, sign) of every way a published population of
#' the pool can be recovered; `matches` lists the published names of each
#' feature.
recovery.setup <- function( pool, matches, clustering ) {
    tg <- published[ published$tissue == pool & published$fig2a.filter %in% TRUE, , drop = FALSE ]
    rows <- list()
    for ( i in seq_len( nrow( tg ) ) ) {
        f <- which( vapply( matches, function( s ) tg$population[ i ] %in% s, NA ) )
        for ( j in seq_along( contrasts ) ) {
            dir <- tg[[ paste0( "dir.", published.contrasts[[ names( contrasts )[ j ] ]] ) ]][ i ]
            if ( is.na( dir ) || dir == "" || !length( f ) ) next
            rows[[ length( rows ) + 1L ]] <- data.frame( target = tg$population[ i ], feature = f, contrast = j,
                                                         sign = c( up = 1, down = -1 )[[ dir ]] )
        }
    }
    evaluable <- if ( clustering ) tg$population[ tg$population %in% cluster.evaluable ] else
        tg$population[ vapply( tg$population, function( t ) any( vapply( matches, function( s ) t %in% s, NA ) ), NA ) ]
    list( ways = do.call( rbind, rows ), evaluable = evaluable )
}

recovered.of <- function( r, setup ) {
    w <- setup$ways
    if ( is.null( w ) ) return( 0L )
    w <- w[ w$target %in% setup$evaluable, , drop = FALSE ]
    if ( !nrow( w ) ) return( 0L )
    ij <- cbind( w$feature, w$contrast )
    ok <- !is.na( r$p[ ij ] ) & r$p[ ij ] <= alpha & sign( r$est[ ij ] ) == w$sign
    sum( tapply( ok, w$target, any ) )
}

# ---- One method ----------------------------------------------------------------------

#' y: samples x features logit values; n: samples x features event counts
#' (NULL for percentages); matches: published names per feature.
run.method <- function( id, y, n, matches, clustering ) {
    out <- list( full = list(), perm = list(), perm.rec = list(), sub = list(), sub.rec = list() )
    pool.y <- function( pool ) {
        Y <- donor.values( y, pool )
        if ( !is.null( n ) ) {
            rows <- samples$pool %in% pool
            Y[ , colSums( n[ rows, , drop = FALSE ], na.rm = TRUE ) < cfg$stats.min.events ] <- NA
        }
        Y
    }
    for ( pool in names( disease ) ) {
        dz <- disease[[ pool ]]
        design <- paste0( "disease:", pool )
        Y <- pool.y( pool )
        full <- disease.test( Y, dz$g )
        setup <- recovery.setup( pool, matches, clustering )
        rec.full <- recovered.of( full, setup )
        out$full[[ design ]] <- data.frame( id, design = design, contrast = names( contrasts ),
                                            tests = colSums( !is.na( full$p ) ), hits = hits.of( full ), hits.p = nominal.of( full ) )

        perm <- lapply( dz$perms, function( g ) {
            r <- disease.test( Y, g )
            list( hits = hits.of( r ), nominal = nominal.of( r ), rec = recovered.of( r, setup ) )
        } )
        h <- do.call( rbind, lapply( perm, `[[`, "hits" ) ); hp <- do.call( rbind, lapply( perm, `[[`, "nominal" ) )
        rec <- vapply( perm, `[[`, 0, "rec" )
        out$perm[[ design ]] <- data.frame( id, design = design, contrast = names( contrasts ), permutations = nrow( h ),
            hits = hits.of( full ), mean.hits = colMeans( h ), q95.hits = apply( h, 2L, stats::quantile, 0.95, names = FALSE ),
            any.hit = colMeans( h > 0 ), hits.p = nominal.of( full ), mean.hits.p = colMeans( hp ),
            q95.hits.p = apply( hp, 2L, stats::quantile, 0.95, names = FALSE ),
            p.hits.p = colMeans( hp >= matrix( nominal.of( full ), nrow( hp ), ncol( hp ), byrow = TRUE ) ) )
        out$perm.rec[[ pool ]] <- data.frame( id, pool = pool, evaluable = length( setup$evaluable ), recovered = rec.full,
            mean.recovered = mean( rec ), q95.recovered = stats::quantile( rec, 0.95, names = FALSE ),
            p.recovered = mean( rec >= rec.full ) )

        for ( nn in names( dz$draws ) ) {
            sub <- lapply( dz$draws[[ nn ]], function( g ) {
                r <- disease.test( Y, g )
                list( hits = hits.of( r ), found = found.of( r, full ), rec = recovered.of( r, setup ), donors = sum( g > 0 ) )
            } )
            h <- do.call( rbind, lapply( sub, `[[`, "hits" ) ); fd <- do.call( rbind, lapply( sub, `[[`, "found" ) )
            rec <- vapply( sub, `[[`, 0, "rec" )
            out$sub[[ paste( design, nn ) ]] <- data.frame( id, design = design, contrast = names( contrasts ), n = as.integer( nn ),
                draws = nrow( h ), donors = stats::median( vapply( sub, `[[`, 0, "donors" ) ), full.hits = hits.of( full ),
                mean.hits = colMeans( h ), mean.found = colMeans( fd ) )
            out$sub.rec[[ paste( pool, nn ) ]] <- data.frame( id, pool = pool, n = as.integer( nn ), draws = length( rec ),
                full.recovered = rec.full, mean.recovered = mean( rec ),
                q25.recovered = stats::quantile( rec, 0.25, names = FALSE ), q75.recovered = stats::quantile( rec, 0.75, names = FALSE ) )
        }
    }
    for ( ts in tissue ) {
        Ya <- pool.y( ts$pools[ 1L ] )[ ts$donors, , drop = FALSE ]
        Yb <- pool.y( ts$pools[ 2L ] )[ ts$donors, , drop = FALSE ]
        D <- Ya - Yb
        full <- paired.test( D, seq_along( ts$donors ) )
        contrast <- paste( ts$pools[ 1L ], "vs", ts$pools[ 2L ] )
        out$full[[ ts$id ]] <- data.frame( id, design = ts$id, contrast = contrast, tests = sum( !is.na( full$p ) ),
                                           hits = hits.of( full ), hits.p = nominal.of( full ) )
        for ( nn in names( ts$draws ) ) {
            sub <- lapply( ts$draws[[ nn ]], function( idx ) {
                r <- paired.test( D, idx )
                c( hits = hits.of( r ), found = found.of( r, full ), donors = length( idx ) )
            } )
            sub <- do.call( rbind, sub )
            out$sub[[ paste( ts$id, nn ) ]] <- data.frame( id, design = ts$id, contrast = contrast, n = as.integer( nn ),
                draws = nrow( sub ), donors = stats::median( sub[ , "donors" ] ), full.hits = hits.of( full ),
                mean.hits = mean( sub[ , "hits" ] ), mean.found = mean( sub[ , "found" ] ) )
        }
    }
    lapply( out, function( l ) do.call( rbind, l ) )
}

# ---- Methods -------------------------------------------------------------------------

logit.counts <- function( n, N ) {
    if ( is.null( dim( N ) ) ) N <- matrix( N, nrow( n ), ncol( n ) )
    y <- stats::qlogis( ( n + 0.5 ) / ( N + 1 ) )
    y[ is.na( N ) | N <= 0 | is.na( n ) ] <- NA
    y
}
id.frame <- function( method, grid = NA, k = NA, seed = NA, n.clusters = NA, denominator )
    data.frame( method = method, grid = grid, k = k, seed = seed, n.clusters = n.clusters,
                denominator = denominator, stringsAsFactors = FALSE )

results <- list()
add.result <- function( r ) results[[ length( results ) + 1L ]] <<- r

paths <- utils::read.csv( file.path( cfg$compare.dir, cfg$column.paths ), check.names = FALSE, stringsAsFactors = FALSE )
paths[ is.na( paths ) ] <- ""

a <- utils::read.csv( file.path( cfg$data.dir, cfg$authors.csv ), check.names = FALSE, stringsAsFactors = FALSE )
a <- a[ match( samples$sample, paste( a$`HPAP Donor`, a$Tissue, sep = "_" ) ), paths$csv.column ]
pct <- sapply( a, function( v ) suppressWarnings( as.numeric( sub( "%$", "", v ) ) ) )
pct <- matrix( pct, nrow( samples ), dimnames = list( NULL, paths$csv.column ) )
add.result( run.method( id.frame( "Authors", denominator = "parent" ),
                        stats::qlogis( pmin( pmax( pct / 100, 5e-5 ), 1 - 5e-5 ) ), NULL,
                        as.list( paths$published.name ), FALSE ) )
message( sprintf( "Authors' table done (%s)", elapsed() ) )

keys <- utils::read.csv( file.path( cfg$out.dir, "population_keys.csv" ), stringsAsFactors = FALSE, check.names = FALSE )
for ( m in c( "flowjo", "autogating" ) ) {
    name <- c( flowjo = "FlowJo", autogating = "AutoGating" )[[ m ]]
    tab <- utils::read.csv( file.path( cfg$out.dir, paste0( "counts_", m, ".csv" ) ), stringsAsFactors = FALSE, check.names = FALSE )
    counts <- tapply( tab$n.events, list( tab$sample, tab$key ), sum )
    counts[ is.na( counts ) ] <- 0
    counts <- counts[ match( samples$sample, rownames( counts ) ), , drop = FALSE ]
    key.of <- function( path ) {
        k <- keys$key[ keys$method == m ][ match( path, keys$flowjo.path[ keys$method == m ] ) ]
        ifelse( k %in% colnames( counts ), k, NA )
    }
    k.num <- key.of( paths$flowjo.path ); k.den <- key.of( paths$denominator.path )
    found <- !is.na( k.num ) & !is.na( k.den )
    n <- counts[ , k.num[ found ], drop = FALSE ]; N <- counts[ , k.den[ found ], drop = FALSE ]
    colnames( n ) <- colnames( N ) <- paths$csv.column[ found ]
    add.result( run.method( id.frame( name, denominator = "parent" ), logit.counts( n, N ), n,
                            as.list( paths$published.name[ found ] ), FALSE ) )
    message( sprintf( "%s done (%s)", name, elapsed() ) )
}

#' One clustering: counts (samples x clusters, columns named by cluster) and
#' the 07 annotation of its clusters (feature, oracle.L1, published.match).
run.clustering <- function( method, grid, k, seed, counts, ann ) {
    counts <- counts[ match( samples$sample, rownames( counts ) ), , drop = FALSE ]
    ids <- colnames( counts )
    i <- match( ids, ann$feature )
    l1 <- ann$oracle.L1[ i ]
    matches <- lapply( ann$published.match[ i ], function( s ) if ( is.na( s ) || !nzchar( s ) ) character( 0 ) else
        strsplit( s, ";", fixed = TRUE )[[ 1L ]] )
    total <- rowSums( counts )
    add.result( run.method( id.frame( method, grid, k, seed, length( ids ), "CD45+" ), logit.counts( counts, total ),
                            counts, matches, TRUE ) )
    alone <- is.na( l1 ) | !nzchar( l1 ) | table( l1 )[ l1 ] < 2L
    alone[ is.na( alone ) ] <- TRUE
    if ( any( !alone ) ) {
        lineage <- vapply( which( !alone ), function( j ) rowSums( counts[ , which( l1 == l1[ j ] ), drop = FALSE ] ),
                           numeric( nrow( counts ) ) )
        add.result( run.method( id.frame( method, grid, k, seed, length( ids ), "lineage" ),
                                logit.counts( counts[ , !alone, drop = FALSE ], lineage ), counts[ , !alone, drop = FALSE ],
                                matches[ !alone ], TRUE ) )
    }
}

tags <- sub( "\\.csv$", "", list.files( file.path( cfg$out.dir, "stats" ), "^(flowsom|phenograph)_.*\\.csv$" ) )
if ( length( cfg$power.clusterings ) ) tags <- intersect( tags, cfg$power.clusterings )
for ( tag in tags ) {
    st <- utils::read.csv( file.path( cfg$out.dir, "stats", paste0( tag, ".csv" ) ), stringsAsFactors = FALSE,
                           colClasses = c( feature = "character", published.match = "character", oracle.L1 = "character" ) )
    st <- st[ !duplicated( st[ c( "method", "k", "feature" ) ] ), c( "method", "k", "feature", "oracle.L1", "published.match" ) ]
    res <- readRDS( file.path( cfg$out.dir, paste0( sub( "_", "/", tag ), ".rds" ) ) )
    if ( !is.null( res$nodes ) ) {
        node.counts <- res$node.counts
        colnames( node.counts ) <- seq_len( ncol( node.counts ) )
        run.clustering( "FlowSOM nodes", res$grid, res$grid^2, res$seed, node.counts,
                        st[ st$method == "FlowSOM nodes", ] )
        for ( k in names( res$meta ) )
            run.clustering( "FlowSOM", res$grid, as.integer( k ), res$seed, t( rowsum( t( node.counts ), res$meta[[ k ]] ) ),
                            st[ st$method == "FlowSOM" & st$k == as.integer( k ), ] )
    } else run.clustering( "PhenoGraph", NA, res$k, res$seed, res$counts, st[ st$method == "PhenoGraph", ] )
    message( sprintf( "%s done (%s)", tag, elapsed() ) )
}

# ---- Output --------------------------------------------------------------------------

collect <- function( part ) do.call( rbind, lapply( results, `[[`, part ) )
write.out( collect( "full" ), "full.csv" )
write.out( collect( "perm" ), "permutation.csv" )
write.out( collect( "perm.rec" ), "permutation_recovery.csv" )
write.out( collect( "sub" ), "subsampling.csv" )
write.out( collect( "sub.rec" ), "subsampling_recovery.csv" )
message( sprintf( "08_power.R finished: %d methods and clusterings (%s).", length( results ), elapsed() ) )
