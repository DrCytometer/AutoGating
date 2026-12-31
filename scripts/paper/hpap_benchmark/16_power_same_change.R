# 16_power_same_change.R
#
# Power simulation in which the same cells change for every method (Supplementary
# Figure 5).  In a random half of the donors of cfg$simulation.tissues the scoring cells
# of one drawn L2 population are multiplied by each of cfg$simulation.folds, and every
# method is asked whether its own population of that name has risen: t test over donors
# on the logit share, Benjamini-Hochberg adjustment over all tests of the method, 0.05.
# A population that a method does not name counts as not detected.  The true change is
# defined by the drawn gates, so the result measures agreement with them too.
#
# Methods: the drawn gates themselves, the three AutoGating models and seed 1 of every
# clustering, with the clusters named from their markers (naming_functions.R,
# version A).  For the clusterings the clusters of a name are added up and tested as one
# population ("population"), or each cluster is tested by itself and one detected
# cluster of the name is enough ("each cluster").  A changed population also lowers the
# share of the others; such calls are counted as false detections, rises apart.
#
# Writes in <out.dir>/naming:
#   power_same_change.csv              per method, way of testing and fold
#   power_same_change_populations.csv  per population
#
# Runs after 13_name_clusters.R:
#   Rscript 16_power_same_change.R

source( "compare_config.R" )
source( file.path( cfg$compare.dir, "naming_functions.R" ) )
library( data.table )
dir <- file.path( cfg$out.dir, "naming" )
dir.create( dir, showWarnings = FALSE )

#' Simulations for one set of features.  `feature`: feature of each cell in `sim$cells`,
#' 0 for none; `name`: population of each feature.
simulate.change <- function( feature, name, fold ) {
    K <- length( name )
    count <- function( use ) unclass( table( sim$sample[ use ], factor( feature[ use ], levels = seq_len( K ) ) ) )
    n <- count( rep( TRUE, length( feature ) ) )
    tested <- colSums( n ) >= 10
    n <- n[ , tested, drop = FALSE ]; name <- name[ tested ]
    total <- as.numeric( table( sim$sample ) )
    data.table::rbindlist( lapply( sim$populations, function( p ) {
        changing <- sim$truth == p
        added <- count( changing )[ , tested, drop = FALSE ]
        added.total <- as.numeric( table( sim$sample[ changing ] ) )
        own <- name == p
        data.table::rbindlist( lapply( seq_len( ncol( sim$halves ) ), function( i ) {
            half <- sim$halves[ , i ]
            more <- ( fold - 1 ) * ( half[ as.integer( sim$donor ) ] == 1 )
            r <- half.tests( donor.logit( n + added * more, total + added.total * more, sim$donor ), half )
            q <- stats::p.adjust( r$p, "BH" )
            hit <- !is.na( q ) & q <= 0.05
            others <- !own & name != ""
            data.frame( population = p, draw = i, named = any( own ), detected = any( hit & r$up & own ),
                        false.any = any( hit & others ), false.rise = any( hit & r$up & others ) )
        } ) )
    } ) )[ , fold := fold ][]
}

#' Both ways of testing.  `singly`: also test every feature by itself.
simulate.method <- function( id, feature, name, singly ) {
    merged <- setdiff( unique( name ), "" )
    together <- match( ifelse( feature > 0, name[ pmax( feature, 1L ) ], "" ), merged, nomatch = 0L )
    run <- function( way, feature, name ) cbind( id, way = way, data.table::rbindlist( lapply( cfg$simulation.folds, function( f ) simulate.change( feature, name, f ) ) ) )
    rbind( run( "population", together, merged ), if ( singly ) run( "each cluster", feature, name ) )
}

one.file <- function( file ) data.table::rbindlist( lapply( clusterings.of( file, d ), function( clustering ) {
    K <- clustering$id$n.clusters
    names <- name.clusters( cluster.medians( d, clustering$cluster, K ), "A", tabulate( clustering$cluster[ d$scored ], K ), cell.cuts, d$states.table )
    simulate.method( clustering$id, clustering$cluster[ sim$cells ], names$L2, singly = TRUE )
} ) )

d <- naming.data( cfg )
cells <- which( d$scored & d$samples$tissue[ match( d$sample, d$samples$sample ) ] %in% cfg$simulation.tissues )
tissue.samples <- d$samples[ d$samples$tissue %in% cfg$simulation.tissues, ]
donor <- factor( tissue.samples$donor )
#   cells        rows of the scoring set used; sample and truth are theirs
#   donor        of each sample
sim <- list( cells = cells, sample = factor( d$sample[ cells ], levels = tissue.samples$sample ), truth = d$reference$L2[ cells ],
             donor = donor, populations = d$populations$L2, halves = random.halves( nlevels( donor ), cfg$simulation.draws ) )

gated <- list( "Drawn gates" = d$reference$L2, "AutoGating, marker names" = automated.labels( cfg, d, "names_only" )$labels$L2,
               "AutoGating, converted" = automated.labels( cfg, d, "converted" )$labels$L2, "AutoGating, converted and edited" = d$own$L2 )
rm( d ); invisible( gc() )
gated <- lapply( names( gated ), function( m )
    simulate.method( data.frame( method = m, grid = 0L, k = 0L, seed = 0L, n.clusters = 0L ),
                     match( gated[[ m ]][ sim$cells ], sim$populations, nomatch = 0L ), sim$populations, singly = FALSE ) )
clustered <- over.clusterings( clustering.files( cfg, seeds = 1L ), one.file, cfg, c( "sim", "simulate.change", "simulate.method" ) )
result <- rbindlist( c( gated, clustered ) )

id <- c( "method", "grid", "k", "n.clusters", "way", "fold" )
summary <- result[ , .( named = uniqueN( population[ named ] ), detected = mean( detected ), detected.if.named = mean( detected[ named ] ),
                        false.any = mean( false.any ), false.rise = mean( false.rise ) ), by = id ]
# 95% interval from resampling the random halves.
set.seed( 1L )
draws <- cfg$simulation.draws
resampled <- replicate( 2000L, sample( draws, draws, replace = TRUE ) )
interval <- result[ , .( detected = mean( detected ) ), by = c( id, "draw" ) ][ order( draw ),
    as.list( stats::quantile( colMeans( matrix( detected[ resampled ], draws ) ), c( 0.025, 0.975 ) ) ), by = id ]
setnames( interval, c( "2.5%", "97.5%" ), c( "lower", "upper" ) )
summary <- merge( summary, interval, by = id, sort = FALSE )
fwrite( summary, file.path( dir, "power_same_change.csv" ) )
fwrite( result[ , .( named = any( named ), detected = mean( detected ) ), by = c( id, "population" ) ], file.path( dir, "power_same_change_populations.csv" ) )
print( summary[ n.clusters == 0 | ( method == "FlowSOM" & grid == 10 & k == 20 ) | ( method == "PhenoGraph" & k == 30 ) ] )
