# 12_batch_shift.R
#
# How far the frequencies of each method differ between acquisition batches,
# on the same donors: the authors' table, FlowJo, AutoGating, and seed 1 of
# the clusterings in cfg$batch.clusterings and of those chosen at L2 by
# 04c_separation.R.  Reads stored counts only.
#
# Batches.  Each donor was acquired on one day on one instrument (FCS
# keyword CYTNUM), so a batch difference also holds donor differences, and
# is read against permutations of the batch over donors.  Contrasts:
#   instrument     cfg$boundary.batch.check minus cfg$boundary.batch.template;
#   PD1 detector   template instrument, donors from cfg$batch.pd1.first.donor
#                  on minus earlier donors.
#
# Features.  Gating methods: the columns of the authors' table
# (hpap_column_paths.csv) as % of parent and as % of CD45+ (for the authors'
# table, the product of the percentages up to CD45+).  Clusters: % of
# all counted events.  Logit proportions, counts as (n + 0.5) / (N + 1), the
# authors' percentages clamped to [0.005%, 99.995%]; averaged over the
# donor's samples in the tissue pool.  Features with fewer than
# cfg$stats.min.events events in the pool are left out.
#
# Shift of a feature: median over the donors of one batch minus the median
# over the other (logit).  Per method, pool and contrast: median shift,
# median and 95th percentile of the absolute shift, and the log ratio of the
# standard deviations within the batches (median over features).  Each is
# compared with cfg$batch.permutations permutations of the batch over the
# donors of the same disease group, the same for every method.  The excess
# is the observed value divided by the permutation median; methods whose
# features differ in number and size are compared on it, and by strata:
# feature size (median % of CD45+), and features with a median of at least
# 10 events per sample.  With no events, a proportion follows the number of
# events acquired, so the shift of features that are mostly empty is not
# evidence of a change in the cells.
#
# Paired comparison.  Per column of the authors' table, the absolute shift
# with AutoGating minus that with FlowJo on the same donors.  Confidence
# interval of the median difference: 2.5th and 97.5th percentiles over
# cfg$batch.bootstrap resamplings of the donors within batch and disease
# group.  AutoGating is no worse than FlowJo when the upper limit is below
# cfg$batch.margin, and worse when the lower limit is above 0.
#
# Signal retained.  The absolute difference between two tissues within
# donor (cfg$batch.tissue.contrast; median over donors, per feature),
# summarised in the same way, and the batch shift divided by it: a method that
# assigned cells at random would have neither.
#
# Reliability adjusted for batch.  The intraclass correlation (ICC) is the
# share of a feature's variance that lies between donors rather than
# between the pancreatic lymph node sites of one donor.  A batch effect
# counts as a difference between donors, so the ICC is also calculated
# within instruments (donors nested in instrument).  Every clustering
# configuration, seed 1.
#
# Writes in cfg$out.dir/batch:
#   shift_features.csv     per method, denominator, pool, contrast and feature:
#                          shift, median % of CD45+, median events per sample,
#                          whether it is in cfg$batch.sensitive;
#   shift_summary.csv      per method, denominator, pool, contrast, stratum and
#                          statistic: observed value, permutation median and
#                          2.5th and 97.5th percentiles, excess, p; for the
#                          instrument contrast also the tissue difference and
#                          the ratio to it;
#   shift_paired.csv       paired comparison, all columns and the
#                          batch-sensitive ones;
#   shift_permutations.rds quantiles of the absolute shift, observed and over
#                          the permutations, for the figures;
#   reliability_batch.csv  per method or configuration and feature: ICC, and ICC
#                          within instruments;
#   reliability_batch_summary.csv  their medians.
#
# Run in a fresh R session from the scripts folder, after 04c and 07:
#   source( "12_batch_shift.R" )

source( "compare_config.R" )

batch.dir <- file.path( cfg$out.dir, "batch" )
dir.create( batch.dir, showWarnings = FALSE )
write.out <- function( d, f ) {
    rownames( d ) <- NULL
    utils::write.csv( d, file.path( batch.dir, f ), row.names = FALSE )
}
t.start <- Sys.time()
elapsed <- function() sprintf( "%.1f min", as.numeric( difftime( Sys.time(), t.start, units = "mins" ) ) )

# ---- Samples and contrasts -----------------------------------------------------------

samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )
batch <- utils::read.csv( file.path( cfg$out.dir, "sample_batch.csv" ), stringsAsFactors = FALSE, colClasses = "character" )
samples$batch <- batch$batch[ match( samples$sample, batch$sample ) ]
samples$pool <- NA_character_
for ( p in names( cfg$stats.pools ) ) samples$pool[ samples$tissue %in% cfg$stats.pools[[ p ]] ] <- p
donors <- unique( samples[ c( "donor", "group", "batch" ) ] )
if ( anyDuplicated( donors$donor ) ) stop( "A donor was acquired on more than one instrument." )

on.template <- donors$batch == cfg$boundary.batch.template
late <- donors$donor >= cfg$batch.pd1.first.donor
contrasts <- list(
    "instrument"   = list( first = donors$donor[ donors$batch == cfg$boundary.batch.check ], second = donors$donor[ on.template ] ),
    "PD1 detector" = list( first = donors$donor[ on.template & late ], second = donors$donor[ on.template & !late ] ) )

# Donors of each pool and contrast, whether they are in the first batch, and
# the permutations and bootstrap draws every method shares.
set.seed( cfg$seed )
designs <- list()
for ( cn in names( contrasts ) ) for ( pool in names( cfg$stats.pools ) ) {
    use <- sort( intersect( samples$donor[ samples$pool %in% pool ], unlist( contrasts[[ cn ]] ) ) )
    first <- use %in% contrasts[[ cn ]]$first
    group <- donors$group[ match( use, donors$donor ) ]
    within <- function( strata, draw ) { i <- seq_along( use ); for ( r in split( i, strata ) ) i[ r ] <- draw( r ); i }
    designs[[ paste( cn, pool ) ]] <- list( contrast = cn, pool = pool, donors = use, first = first,
        perms = replicate( cfg$batch.permutations, first[ within( group, function( r ) r[ sample.int( length( r ) ) ] ) ], simplify = FALSE ),
        boots = replicate( cfg$batch.bootstrap, within( paste( group, first ), function( r ) r[ sample.int( length( r ), replace = TRUE ) ] ), simplify = FALSE ) )
    message( sprintf( "%s, %s: %d against %d donors", cn, pool, sum( first ), sum( !first ) ) )
}

# ---- Shift of one method -------------------------------------------------------------

shift.of <- function( Y, first ) column.medians( Y[ first, , drop = FALSE ] ) - column.medians( Y[ !first, , drop = FALSE ] )

column.sd <- function( Y ) {
    n <- colSums( !is.na( Y ) )
    sqrt( colSums( sweep( Y, 2L, colMeans( Y, na.rm = TRUE ) )^2, na.rm = TRUE ) / ( n - 1 ) )
}

shift.statistics <- function( d, spread ) c(
    median.shift = stats::median( d, na.rm = TRUE ),
    median.abs   = stats::median( abs( d ), na.rm = TRUE ),
    q95.abs      = stats::quantile( abs( d ), 0.95, na.rm = TRUE, names = FALSE ),
    spread.ratio = stats::median( spread[ is.finite( spread ) ] ) )

size.breaks <- c( 0, 0.01, 0.1, 1, 10, Inf )
size.names <- c( "below.0.01", "0.01.to.0.1", "0.1.to.1", "1.to.10", "above.10" )
probs <- seq( 0.01, 0.99, by = 0.01 )

features <- list(); summaries <- list(); quantiles <- list(); values <- list()

#' y: logit values; n: event counts (NULL for the authors' table); size: %
#' of CD45+; samples x features.
run.method <- function( id, y, n, size ) {
    key <- paste( id$method, id$grid, id$k, id$denominator, sep = "|" )
    values[[ key ]] <<- list( id = id, y = y, n = n )
    in.pool <- function( pool ) {
        Y <- donor.means( y, samples, pool )
        if ( !is.null( n ) ) Y[ , colSums( n[ samples$pool %in% pool, , drop = FALSE ], na.rm = TRUE ) < cfg$stats.min.events ] <- NA
        Y
    }
    pools <- lapply( stats::setNames( nm = names( cfg$stats.pools ) ), in.pool )
    a <- pools[[ cfg$batch.tissue.contrast[ 1L ] ]]; b <- pools[[ cfg$batch.tissue.contrast[ 2L ] ]]
    both <- intersect( intersect( rownames( a ), rownames( b ) ), unlist( contrasts$instrument ) )
    tissue <- column.medians( a[ both, , drop = FALSE ] - b[ both, , drop = FALSE ] )

    for ( dg in designs ) {
        rows <- samples$pool %in% dg$pool
        Y <- pools[[ dg$pool ]][ dg$donors, , drop = FALSE ]
        # Columns that do not vary (always 0% or 100%) hold no information.
        vary <- column.sd( Y ); keep <- !is.na( vary ) & vary > 1e-9
        Y <- Y[ , keep, drop = FALSE ]
        pct <- column.medians( size[ rows, keep, drop = FALSE ] )
        events <- if ( is.null( n ) ) rep( NA_real_, sum( keep ) ) else column.medians( n[ rows, keep, drop = FALSE ] )
        d <- shift.of( Y, dg$first )
        features[[ paste( key, dg$contrast, dg$pool ) ]] <<- data.frame( id, pool = dg$pool, contrast = dg$contrast,
            feature = names( d ), shift = unname( d ), median.pct = unname( pct ), median.events = unname( events ),
            sensitive = names( d ) %in% cfg$batch.sensitive, stringsAsFactors = FALSE )

        class <- cut( pct, size.breaks, labels = size.names, right = FALSE )
        strata <- c( list( all = rep( TRUE, length( d ) ) ),
                     if ( !is.null( n ) ) list( "10.events" = events >= 10 ),
                     lapply( stats::setNames( nm = size.names ), function( s ) class %in% s ),
                     if ( any( names( d ) %in% cfg$batch.sensitive ) ) list( sensitive = names( d ) %in% cfg$batch.sensitive ) )
        strata <- strata[ vapply( strata, sum, 0L ) >= 5L ]
        measure <- function( first ) {
            x <- shift.of( Y, first )
            spread <- log( column.sd( Y[ first, , drop = FALSE ] ) / column.sd( Y[ !first, , drop = FALSE ] ) )
            list( stats = vapply( strata, function( s ) shift.statistics( x[ s ], spread[ s ] ), numeric( 4L ) ),
                  q = stats::quantile( abs( x ), probs, na.rm = TRUE, names = FALSE ) )
        }
        obs <- measure( dg$first )
        perm <- lapply( dg$perms, measure )
        null <- vapply( perm, `[[`, obs$stats, "stats" )
        limits <- apply( null, 1:2, stats::quantile, c( 0.5, 0.025, 0.975 ), na.rm = TRUE )
        beyond <- apply( abs( null ) >= as.vector( abs( obs$stats ) ), 1:2, sum )
        for ( s in names( strata ) ) {
            st <- rownames( obs$stats )
            magnitude <- st %in% c( "median.abs", "q95.abs" )
            tis <- if ( dg$contrast == "instrument" ) shift.statistics( tissue[ names( d ) ][ strata[[ s ]] ], NA_real_ ) else
                stats::setNames( rep( NA_real_, 4L ), st )
            summaries[[ length( summaries ) + 1L ]] <<- data.frame( id, pool = dg$pool, contrast = dg$contrast, stratum = s,
                features = sum( strata[[ s ]] ), donors.first = sum( dg$first ), donors.second = sum( !dg$first ), statistic = st,
                observed = obs$stats[ , s ], permutation = limits[ 1L, , s ], lower = limits[ 2L, , s ], upper = limits[ 3L, , s ],
                excess = ifelse( magnitude, obs$stats[ , s ] / limits[ 1L, , s ], NA_real_ ),
                p = ( 1 + beyond[ , s ] ) / ( 1 + length( perm ) ),
                tissue.difference = ifelse( magnitude, tis, NA_real_ ),
                shift.over.tissue = ifelse( magnitude, obs$stats[ , s ] / tis, NA_real_ ), stringsAsFactors = FALSE )
        }
        q <- vapply( perm, `[[`, obs$q, "q" )
        quantiles[[ paste( key, dg$contrast, dg$pool ) ]] <<- data.frame( id, pool = dg$pool, contrast = dg$contrast, prob = probs,
            observed = obs$q, permutation = apply( q, 1L, stats::median ),
            lower = apply( q, 1L, stats::quantile, 0.025 ), upper = apply( q, 1L, stats::quantile, 0.975 ), stringsAsFactors = FALSE )
    }
    message( sprintf( "%s: %d features (%s)", gsub( "|NA", "", key, fixed = TRUE ), ncol( y ), elapsed() ) )
}

id.frame <- function( method, grid = NA_integer_, k = NA_integer_, denominator )
    data.frame( method = method, grid = as.integer( grid ), k = as.integer( k ), denominator = denominator, stringsAsFactors = FALSE )

# ---- FlowJo, AutoGating and the authors' table ---------------------------------------

paths <- utils::read.csv( file.path( cfg$compare.dir, cfg$column.paths ), check.names = FALSE, stringsAsFactors = FALSE )
if ( !all( cfg$batch.sensitive %in% paths$csv.column ) )
    stop( "Not in ", cfg$column.paths, ": ", paste( setdiff( cfg$batch.sensitive, paths$csv.column ), collapse = "; " ) )
keys <- utils::read.csv( file.path( cfg$out.dir, "population_keys.csv" ), stringsAsFactors = FALSE, check.names = FALSE )

for ( m in c( "flowjo", "autogating" ) ) {
    name <- c( flowjo = "FlowJo", autogating = "AutoGating" )[[ m ]]
    tab <- utils::read.csv( file.path( cfg$out.dir, paste0( "counts_", m, ".csv" ) ), stringsAsFactors = FALSE, check.names = FALSE )
    k <- keys[ keys$method == m, ]
    g <- table.counts( tab, stats::setNames( k$key, k$flowjo.path ), paths, samples, cfg$anchor.flowjo )
    size <- 100 * g$n / g$anchor
    if ( m == "flowjo" ) size.flowjo <- size
    run.method( id.frame( name, denominator = "parent" ), logit.proportion( g$n, g$N ), g$n, size )
    # CD45+ itself has no share of CD45+.
    sub <- setdiff( colnames( g$n ), "CD45+" )
    run.method( id.frame( name, denominator = "CD45+" ), logit.proportion( g$n[ , sub ], g$anchor ), g$n[ , sub ], size[ , sub ] )
}

a <- utils::read.csv( file.path( cfg$data.dir, cfg$authors.csv ), check.names = FALSE, stringsAsFactors = FALSE )
a <- a[ match( samples$sample, paste( a$`HPAP Donor`, a$Tissue, sep = "_" ) ), paths$csv.column ]
p <- vapply( a, function( v ) suppressWarnings( as.numeric( sub( "%$", "", v ) ) ), numeric( nrow( samples ) ) ) / 100
p <- matrix( pmin( pmax( p, 5e-5 ), 1 - 5e-5 ), nrow( samples ), dimnames = list( samples$sample, paths$csv.column ) )
of.anchor <- function( j ) {
    if ( paths$denominator.path[ j ] == cfg$anchor.flowjo ) return( p[ , j ] )
    up <- match( paths$denominator.path[ j ], paths$flowjo.path )
    if ( is.na( up ) ) return( rep( NA_real_, nrow( p ) ) )
    p[ , j ] * of.anchor( up )
}
p45 <- vapply( seq_along( paths$csv.column ), of.anchor, numeric( nrow( samples ) ) )
dimnames( p45 ) <- dimnames( p )
run.method( id.frame( "Authors", denominator = "parent" ), stats::qlogis( p ), NULL, 100 * p45 )
found <- colSums( !is.na( p45 ) ) > 0L
run.method( id.frame( "Authors", denominator = "CD45+" ), stats::qlogis( p45[ , found ] ), NULL, 100 * p45[ , found ] )

# ---- Reliability within instruments --------------------------------------------------

#' ICC(1) over the pLN sites of the donors with at least two, over all
#' donors and with donors nested in instrument.
icc.batch <- function( y ) {
    pln <- which( samples$tissue %in% cfg$stats.pools$pLN )
    one <- function( v ) {
        ok <- !is.na( v ) & samples$donor[ pln ] %in% names( which( table( samples$donor[ pln ][ !is.na( v ) ] ) >= 2L ) )
        v <- v[ ok ]; g <- factor( samples$donor[ pln ][ ok ] ); h <- samples$batch[ pln ][ ok ]
        a <- nlevels( g ); N <- length( v ); b <- length( unique( h ) )
        if ( a - b < 2L ) return( c( NA_real_, NA_real_, a ) )
        n.i <- tabulate( g ); m.i <- as.numeric( tapply( v, g, mean ) )
        msw <- sum( ( v - m.i[ as.integer( g ) ] )^2 ) / ( N - a )
        icc <- function( ss, df, k0 ) { ms <- ss / df; den <- ms + ( k0 - 1 ) * msw; if ( den > 0 ) ( ms - msw ) / den else NA_real_ }
        batch.mean <- stats::ave( v, h )
        nested.n <- N - sum( tapply( n.i, h[ match( levels( g ), g ) ], function( x ) sum( x^2 ) / sum( x ) ) )
        c( icc( sum( n.i * ( m.i - mean( v ) )^2 ), a - 1, ( N - sum( n.i^2 ) / N ) / ( a - 1 ) ),
           icc( sum( ( m.i[ as.integer( g ) ] - batch.mean )^2 ), a - b, nested.n / ( a - b ) ), a )
    }
    out <- t( apply( y[ pln, , drop = FALSE ], 2L, one ) )
    data.frame( feature = colnames( y ), icc = out[ , 1L ], icc.within.batch = out[ , 2L ], donors = out[ , 3L ], stringsAsFactors = FALSE )
}
reliability <- list()
for ( v in values ) if ( v$id$denominator == "parent" )
    reliability[[ v$id$method ]] <- data.frame( v$id, icc.batch( v$y ), stringsAsFactors = FALSE )

# ---- Clusterings ---------------------------------------------------------------------

chosen <- utils::read.csv( file.path( cfg$out.dir, "separation", "separation_first.csv" ), stringsAsFactors = FALSE )
chosen <- chosen[ chosen$annotation == "full" & chosen$level == "L2" & chosen$family != "AutoGating", c( "method", "grid", "k" ) ]
wanted <- unique( rbind( cfg$batch.clusterings, chosen ) )
config <- function( method, grid, k ) paste( method, grid, k, sep = "|" )

run.clustering <- function( method, grid, k, counts ) {
    counts <- counts[ match( samples$sample, rownames( counts ) ), , drop = FALSE ]
    colnames( counts ) <- paste0( "c", colnames( counts ) )
    id <- id.frame( method, grid, k, "CD45+" )
    y <- logit.proportion( counts, rowSums( counts ) )
    reliability[[ config( method, grid, k ) ]] <<- data.frame( id, icc.batch( y ), stringsAsFactors = FALSE )
    if ( config( method, grid, k ) %in% config( wanted$method, wanted$grid, wanted$k ) )
        run.method( id, y, counts, 100 * counts / rowSums( counts ) )
}

for ( f in list.files( file.path( cfg$out.dir, "flowsom" ), "^grid[0-9]+_seed1\\.rds$", full.names = TRUE ) ) {
    r <- readRDS( f )
    nodes <- r$node.counts
    colnames( nodes ) <- seq_len( ncol( nodes ) )
    run.clustering( "FlowSOM nodes", r$grid, r$grid^2, nodes )
    for ( k in names( r$meta ) ) run.clustering( "FlowSOM", r$grid, as.integer( k ), t( rowsum( t( nodes ), r$meta[[ k ]] ) ) )
}
for ( f in list.files( file.path( cfg$out.dir, "phenograph" ), "^k[0-9]+_seed1\\.rds$", full.names = TRUE ) ) {
    r <- readRDS( f )
    if ( is.null( colnames( r$counts ) ) ) colnames( r$counts ) <- seq_len( ncol( r$counts ) )
    run.clustering( "PhenoGraph", NA, r$k, r$counts )
}
absent <- !( config( wanted$method, wanted$grid, wanted$k ) %in% names( reliability ) )
if ( any( absent ) ) stop( "No seed 1 result for ", paste( config( wanted$method, wanted$grid, wanted$k )[ absent ], collapse = ", " ) )

# ---- Paired comparison ---------------------------------------------------------------

paired <- list()
for ( dg in designs ) for ( den in c( "parent", "CD45+" ) ) {
    ag <- values[[ paste( "AutoGating", NA, NA, den, sep = "|" ) ]]; fj <- values[[ paste( "FlowJo", NA, NA, den, sep = "|" ) ]]
    rows <- samples$pool %in% dg$pool
    both <- intersect( colnames( ag$y ), colnames( fj$y ) )
    both <- both[ colSums( ag$n[ rows, both ], na.rm = TRUE ) >= cfg$stats.min.events &
                  colSums( fj$n[ rows, both ], na.rm = TRUE ) >= cfg$stats.min.events ]
    Ya <- donor.means( ag$y[ , both ], samples, dg$pool )[ dg$donors, ]
    Yf <- donor.means( fj$y[ , both ], samples, dg$pool )[ dg$donors, ]
    difference <- function( i ) abs( shift.of( Ya[ i, ], dg$first ) ) - abs( shift.of( Yf[ i, ], dg$first ) )
    obs <- difference( seq_along( dg$donors ) )
    boot <- vapply( dg$boots, difference, obs )
    sets <- list( all = rep( TRUE, length( both ) ), sensitive = both %in% cfg$batch.sensitive )
    sets <- sets[ vapply( sets, any, NA ) ]
    for ( s in names( sets ) ) {
        b <- apply( boot[ sets[[ s ]], , drop = FALSE ], 2L, stats::median, na.rm = TRUE )
        ci <- stats::quantile( b, c( 0.025, 0.975 ), names = FALSE )
        x <- obs[ sets[[ s ]] ]
        paired[[ length( paired ) + 1L ]] <- data.frame( pool = dg$pool, contrast = dg$contrast, denominator = den, populations = s,
            n = sum( !is.na( x ) ), median.difference = stats::median( x, na.rm = TRUE ), lower = ci[ 1L ], upper = ci[ 2L ],
            larger.with.autogating = mean( x > 0, na.rm = TRUE ), margin = cfg$batch.margin,
            no.worse = ci[ 2L ] < cfg$batch.margin, worse = ci[ 1L ] > 0, stringsAsFactors = FALSE )
    }
}
paired <- do.call( rbind, paired )

# ---- Output --------------------------------------------------------------------------

write.out( do.call( rbind, features ), "shift_features.csv" )
summary <- do.call( rbind, summaries )
write.out( summary, "shift_summary.csv" )
write.out( paired, "shift_paired.csv" )
saveRDS( do.call( rbind, quantiles ), file.path( batch.dir, "shift_permutations.rds" ) )
reliability <- do.call( rbind, reliability )
write.out( reliability, "reliability_batch.csv" )
write.out( do.call( rbind, lapply( split( reliability, config( reliability$method, reliability$grid, reliability$k ) ), function( d )
    data.frame( d[ 1L, c( "method", "grid", "k", "denominator" ) ], features = sum( !is.na( d$icc ) ),
                median.icc = stats::median( d$icc, na.rm = TRUE ),
                median.icc.within.batch = stats::median( d$icc.within.batch, na.rm = TRUE ),
                lower.by.0.1 = sum( d$icc - d$icc.within.batch > 0.1, na.rm = TRUE ) ) ) ), "reliability_batch_summary.csv" )

show <- summary[ summary$contrast == "instrument" & summary$pool == "Spleen" & summary$stratum == "all" & summary$statistic == "q95.abs",
                 c( "method", "grid", "k", "denominator", "features", "observed", "permutation", "excess", "p", "shift.over.tissue" ) ]
message( "95th percentile of the absolute instrument shift, spleen:" )
print( show, row.names = FALSE, digits = 3 )
message( "AutoGating against FlowJo, difference in absolute instrument shift:" )
print( paired[ paired$contrast == "instrument" & paired$populations == "all",
               c( "pool", "denominator", "n", "median.difference", "lower", "upper", "no.worse", "worse" ) ], row.names = FALSE, digits = 3 )
message( sprintf( "12_batch_shift.R finished (%s).", elapsed() ) )
