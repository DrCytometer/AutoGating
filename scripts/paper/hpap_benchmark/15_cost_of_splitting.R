# 15_cost_of_splitting.R
#
# What dividing the cells into more clusters costs, for seed 1 of every clustering,
# with the clusters named from their markers (naming_functions.R).
#
# Classes.  The largest cluster of each name is the reference.  Every other cluster is
#   batch-driven   at least cfg$extra.donor.share of its cells are one donor's, or the
#                  share of one instrument exceeds that instrument's share of all cells
#                  of the name by at least cfg$extra.batch.share
#   untestable     it, or the nearest cluster of the same name, has under 100 cells
#   over-split     no density gap to that nearest cluster (Hartigan's dip test on the
#                  line between the two medians, adjusted p of at least 0.05)
#   distinct       the others
# Clusters that have a lineage but no subset name are "<lineage> other".
#
# First power simulation (Supplementary Figure 6, Supplementary Table 5).  In a random
# half of the donors of cfg$simulation.tissues the population that a method itself calls
# by a name is multiplied by each of cfg$simulation.folds; t test over donors on the
# logit share, Benjamini-Hochberg adjustment over all tests of the method.  For a
# clustering, the clusters of a name are added up and tested as one population
# ("merged"), or each cluster is tested by itself and one is enough ("single").  The
# same for the AutoGating models and the drawn gates, from the counts of all cells.
#
# Writes in <out.dir>/naming:
#   cost_of_splitting.csv      per clustering: clusters per population, share of each
#                              class among the clusters beyond the largest of a name,
#                              changes detected
#   cluster_classes.csv        every cluster
#   power_own_population.csv   changes detected per method, population and fold
#   tableS5_power.csv          Supplementary Table 5
#
# Runs after 13_name_clusters.R:
#   Rscript 15_cost_of_splitting.R

source( "compare_config.R" )
source( file.path( cfg$compare.dir, "naming_functions.R" ) )
library( data.table )
dir <- file.path( cfg$out.dir, "naming" )
dir.create( dir, showWarnings = FALSE )

# ---- Classes of the clusters beyond the largest ------------------------------------------

#' p of the dip test for a gap between two sets of rows of x, at most 1,000 of each.
gap.test <- function( x, i, j ) {
    n <- min( length( i ), length( j ), 1000L )
    a <- x[ i[ sample.int( length( i ), n ) ], , drop = FALSE ]
    b <- x[ j[ sample.int( length( j ), n ) ], , drop = FALSE ]
    axis <- apply( a, 2L, stats::median ) - apply( b, 2L, stats::median )
    if ( all( axis == 0 ) ) return( 1 )
    suppressMessages( diptest::dip.test( c( a %*% axis, b %*% axis ) )$p.value )
}

#' Class of every cluster.  `x`: cells x markers; `cluster`, `donor`, `batch`: per cell;
#' `label`: name of each cluster.
cluster.classes <- function( x, cluster, donor, batch, label ) {
    set.seed( 1L )
    K <- length( label )
    cluster <- factor( cluster, levels = seq_len( K ) )
    size <- tabulate( cluster, K )
    members <- split( seq_along( cluster ), cluster )
    medians <- t( vapply( members, function( i ) if ( length( i ) ) apply( x[ i, , drop = FALSE ], 2L, stats::median ) else rep( NA_real_, ncol( x ) ), numeric( ncol( x ) ) ) )
    by.size <- order( -size )
    largest <- seq_len( K ) %in% by.size[ !duplicated( label[ by.size ] ) ]
    donor.share <- apply( table( cluster, donor ), 1L, max ) / size
    batch.share <- unclass( table( cluster, batch ) ) / size
    expected <- unclass( prop.table( table( label[ as.integer( cluster ) ], batch ), 1L ) )
    batch.excess <- apply( batch.share - expected[ match( label, rownames( expected ) ), colnames( batch.share ), drop = FALSE ], 1L, max )
    class <- rep( "largest", K ); p <- rep( NA_real_, K )
    for ( j in which( !largest ) ) {
        if ( donor.share[ j ] >= cfg$extra.donor.share || batch.excess[ j ] >= cfg$extra.batch.share ) { class[ j ] <- "batch-driven"; next }
        same <- setdiff( which( label == label[ j ] ), j )
        nearest <- same[ which.min( colSums( ( t( medians[ same, , drop = FALSE ] ) - medians[ j, ] )^2 ) ) ]
        if ( size[ j ] < 100L || size[ nearest ] < 100L ) { class[ j ] <- "untestable"; next }
        p[ j ] <- gap.test( x, members[[ j ]], members[[ nearest ]] )
    }
    q <- stats::p.adjust( p, "BH" )
    class[ !is.na( q ) ] <- ifelse( q[ !is.na( q ) ] >= 0.05, "over-split", "distinct" )
    data.frame( cluster = seq_len( K ), label = label, cells = size, donor.share = as.numeric( donor.share ), batch.excess = batch.excess, class = class )
}

# ---- Simulated change in the method's own population -----------------------------------

#' Changes detected.  `counts`: samples x features, of the simulated tissues; `name`:
#' population of each feature, "" for none; `donor`: factor, per sample.
own.population.power <- function( counts, name, donor, fold, draws ) {
    use <- colSums( counts ) >= 10
    counts <- counts[ , use, drop = FALSE ]; name <- name[ use ]
    total <- rowSums( counts )
    populations <- setdiff( unique( name ), "" )
    merged <- vapply( populations, function( p ) rowSums( counts[ , name == p, drop = FALSE ] ), numeric( nrow( counts ) ) )
    halves <- random.halves( nlevels( donor ), draws )
    out <- list()
    for ( p in populations ) for ( i in seq_len( draws ) ) {
        half <- halves[ , i ]; own <- which( name == p )
        times <- ifelse( half[ as.integer( donor ) ] == 1, fold, 1 )
        changed <- counts; changed[ , own ] <- changed[ , own ] * times
        changed.merged <- merged; changed.merged[ , p ] <- changed.merged[ , p ] * times
        new.total <- rowSums( changed )
        a <- half.tests( donor.logit( changed.merged, new.total, donor ), half )
        b <- half.tests( donor.logit( changed, new.total, donor ), half )
        hit.merged <- ( stats::p.adjust( a$p, "BH" ) <= 0.05 & a$up )[ populations == p ]
        hit.single <- ( stats::p.adjust( b$p, "BH" ) <= 0.05 & b$up )[ own ]
        out[[ length( out ) + 1L ]] <- data.frame( population = p, clusters = length( own ), merged = hit.merged, single = any( hit.single, na.rm = TRUE ) )
    }
    d <- data.table::rbindlist( out )
    d[ , .( merged = mean( merged ), single = mean( single ) ), by = .( population, clusters ) ][ , fold := fold ][]
}

one.file <- function( file ) {
    x <- d$expr[ d$scored, cfg$cluster.markers ]
    batches <- utils::read.csv( file.path( cfg$out.dir, "sample_batch.csv" ), colClasses = "character" )
    batch <- batches$batch[ match( d$sample, batches$sample ) ][ d$scored ]
    tissue <- d$samples$tissue %in% cfg$simulation.tissues
    lapply( clusterings.of( file, d ), function( clustering ) {
        id <- clustering$id; K <- id$n.clusters
        medians <- cluster.medians( d, clustering$cluster, K )
        size <- tabulate( clustering$cluster[ d$scored ], K )
        shown <- cfg$naming.shown
        versions <- union( "A", shown$version[ shown$method == id$method & shown$grid == id$grid & shown$k == id$k ] )
        parts <- lapply( versions, function( v ) {
            names <- name.clusters( medians, v, size, cell.cuts, d$states.table )
            label <- ifelse( names$L2 != "", names$L2, ifelse( names$L1 != "", paste( names$L1, "other" ), "unnamed" ) )
            classes <- cluster.classes( x, clustering$cluster[ d$scored ], d$donor[ d$scored ], batch, label )
            power <- data.table::rbindlist( lapply( cfg$simulation.folds, function( fold )
                own.population.power( clustering$counts[ tissue, , drop = FALSE ], names$L2, factor( d$samples$donor[ tissue ] ), fold, cfg$simulation.draws ) ) )
            extra <- classes$class[ classes$class != "largest" ]
            share <- function( class ) if ( length( extra ) ) mean( extra == class ) else NA_real_
            found <- function( f, way ) mean( power[[ way ]][ power$fold == f ] )
            cost <- data.frame( id, version = v, named.clusters = sum( names$L2 != "" ), populations = length( setdiff( unique( names$L2 ), "" ) ),
                                beyond.largest = length( extra ), batch.driven = share( "batch-driven" ), over.split = share( "over-split" ),
                                distinct = share( "distinct" ), untestable = share( "untestable" ) )
            cost$clusters.per.population <- cost$named.clusters / cost$populations
            for ( f in cfg$simulation.folds ) for ( way in c( "merged", "single" ) ) cost[[ paste( "detected", way, f, sep = "." ) ]] <- found( f, way )
            list( cost = cost, classes = cbind( id, version = v, classes ), power = cbind( id, version = v, power ) )
        } )
        lapply( c( cost = "cost", classes = "classes", power = "power" ), function( k ) data.table::rbindlist( lapply( parts, `[[`, k ) ) )
    } )
}

files <- clustering.files( cfg, seeds = 1L )
done <- unlist( over.clusterings( files, one.file, cfg, c( "gap.test", "cluster.classes", "own.population.power" ) ), recursive = FALSE )
stack <- function( k ) rbindlist( lapply( done, `[[`, k ) )
fwrite( stack( "cost" ), file.path( dir, "cost_of_splitting.csv" ) )
fwrite( stack( "classes" ), file.path( dir, "cluster_classes.csv" ) )

# ---- The same for the gating models and the drawn gates ----------------------------------

samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )
levels <- utils::read.csv( file.path( cfg$compare.dir, "names_only_levels.csv" ), stringsAsFactors = FALSE )
levels <- levels[ levels$level == "L2", ]
drawn <- utils::read.csv( file.path( cfg$compare.dir, "hpap_levels.csv" ), stringsAsFactors = FALSE )
drawn <- drawn[ drawn$level == "L2", ]

#' Counts of the L2 populations and of all other CD45+ cells, samples x populations, from
#' a table of population counts in `folder`.
population.counts <- function( folder, method, names.only = FALSE ) {
    counts <- fread( file.path( folder, paste0( "counts_", method, ".csv" ) ), encoding = "UTF-8" )
    keys <- utils::read.csv( file.path( folder, "population_keys.csv" ), stringsAsFactors = FALSE, encoding = "UTF-8" )
    keys <- keys[ keys$method == method, ]
    paths <- if ( names.only ) lapply( strsplit( levels$populations, ";", fixed = TRUE ), function( p ) paste0( "names/", p ) ) else
        lapply( strsplit( levels$reference, ";", fixed = TRUE ), function( l ) {
            path <- drawn$flowjo[ match( l, drawn$label ) ]
            # The two parts of the naive T cells are counted with the gate around them.
            unique( sub( "/Tnaive1-?$", "", path ) )
        } )
    total.key <- keys$key[ keys$flowjo.path == "Single Cells/CD45+" ]
    wide <- as.matrix( dcast( counts, sample ~ key, value.var = "n.events", fun.aggregate = sum ), rownames = "sample" )[ samples$sample, ]
    of <- function( path ) {
        k <- keys$key[ match( path, keys$flowjo.path ) ]
        if ( anyNA( k ) ) stop( "Not counted by ", method, ": ", paste( path[ is.na( k ) ], collapse = ", " ) )
        rowSums( wide[ , k, drop = FALSE ] )
    }
    n <- vapply( paths, of, numeric( nrow( wide ) ) )
    colnames( n ) <- levels$label
    cbind( n, rest = pmax( wide[ , total.key ] - rowSums( n ), 0 ) )
}
automated <- function( arm ) file.path( cfg$out.dir, "automated", arm )
gated <- list( "AutoGating, marker names" = population.counts( automated( "names_only" ), "autogating", names.only = TRUE ),
               "AutoGating, converted" = population.counts( automated( "converted" ), "autogating" ),
               "AutoGating, converted and edited" = population.counts( cfg$out.dir, "autogating" ),
               "Drawn gates" = population.counts( cfg$out.dir, "flowjo" ) )
tissue <- samples$tissue %in% cfg$simulation.tissues
gated.power <- rbindlist( lapply( names( gated ), function( m ) rbindlist( lapply( cfg$simulation.folds, function( fold )
    cbind( method = m, own.population.power( gated[[ m ]][ tissue, ], c( levels$label, "" ), factor( samples$donor[ tissue ] ), fold, cfg$simulation.draws ) ) ) ) ) )
power <- rbind( gated.power, stack( "power" ), fill = TRUE )
setcolorder( power, c( "method", "grid", "k", "seed", "n.clusters", "version" ) )
fwrite( power, file.path( dir, "power_own_population.csv" ) )
print( gated.power[ , .( populations = .N, detected = mean( merged ) ), by = .( method, fold ) ] )

# ---- Supplementary Table 5: the same populations --------------------------------------------

clustered <- power[ version == "A" & fold == 2 ]
at <- function( m ) gated.power[ method == m & fold == 2 ][ match( clustered$population, population ) ]$merged
clustered[ , `:=`( autogating = at( "AutoGating, converted and edited" ), drawn = at( "Drawn gates" ) ) ]
per.configuration <- clustered[ , .( populations = .N, merged = mean( merged ), single = mean( single ), autogating = mean( autogating ), drawn = mean( drawn ) ),
                                by = .( method, grid, k, n.clusters ) ]
per.configuration[ , clusters := cut( n.clusters, c( 0, 5, 10, 20, 40, 80, 100, Inf ),
                                      c( "5", "10", "15 to 20", "25 to 40", "49 to 80", "100", "225 to 2,500" ) ) ]
table.5 <- per.configuration[ , .( configurations = .N, populations.named = mean( populations ), clusters.together = mean( merged ), every.cluster = mean( single ),
                                   autogating.edited = mean( autogating ), drawn.gates = mean( drawn ) ), keyby = clusters ]
fwrite( table.5, file.path( dir, "tableS5_power.csv" ) )
print( table.5 )
