# 19_top_feature_ari.R
#
# Does the strongest result of a method point to the cells that changed?  The simulation
# is that of 16_power_same_change.R: in a random half of the donors the cells of one
# drawn L2 population are multiplied by each of cfg$simulation.folds, the same cells for
# every method.  As in Greene et al. (FAUST, Patterns 2021, 2:100372) the feature with
# the smallest p value is taken, significant or not, and the split of the simulated cells
# into inside and outside this feature is compared with the split into changed population
# and other cells by the adjusted Rand index (ARI): 1 for the same split, 0 for what
# chance gives.  Only the test differs; here it is the t test over donors on the logit
# share of 16_power_same_change.R.
#
# Features: every cluster by itself, without a name, for seed 1 of every clustering; each
# of the L2 populations for the drawn gates and the three AutoGating models.  Features
# with fewer than 10 cells are not tested.  The changed cells are defined by the drawn
# gates, which are therefore the upper limit.
#
# Three values per simulation:
#   ari          the feature with the smallest p value, whatever its direction
#   ari.rising   the one with the smallest p value among those that are higher in the
#                changed half, 0 if there is none
#   ari.closest  the highest ARI of all features, which needs the answer and shows
#                whether the method has a matching feature at all
#
# Writes in <out.dir>/naming:
#   top_feature_ari.csv              per method and fold, with 95% intervals of the means
#                                    from resampling the random halves
#   top_feature_ari_populations.csv  means per population
#
#   Rscript 19_top_feature_ari.R

source( "compare_config.R" )
source( file.path( cfg$compare.dir, "naming_functions.R" ) )
library( data.table )
dir <- file.path( cfg$out.dir, "naming" )
dir.create( dir, showWarnings = FALSE )

#' ARI of two yes/no splits of `total` cells: `both` cells are inside both, `inside`
#' inside the first and `changed` inside the second.  Vectorised over both and inside.
binary.ari <- function( both, inside, changed, total ) {
    pairs <- function( n ) n * ( n - 1 ) / 2
    together <- pairs( both ) + pairs( inside - both ) + pairs( changed - both ) + pairs( total - inside - changed + both )
    first  <- pairs( inside ) + pairs( total - inside )
    second <- pairs( changed ) + pairs( total - changed )
    expected <- first * second / pairs( total )
    ( together - expected ) / ( ( first + second ) / 2 - expected )
}

#' Simulations for one set of features.  `feature`: feature of each cell in `sim$cells`,
#' 0 for none; `K`: number of features.
simulate.top <- function( feature, K, fold ) {
    count <- function( use ) unclass( table( sim$sample[ use ], factor( feature[ use ], levels = seq_len( K ) ) ) )
    n <- count( rep( TRUE, length( feature ) ) )
    tested <- colSums( n ) >= 10
    n <- n[ , tested, drop = FALSE ]
    total <- as.numeric( table( sim$sample ) )
    data.table::rbindlist( lapply( sim$populations, function( p ) {
        changing <- sim$truth == p
        added <- count( changing )[ , tested, drop = FALSE ]
        added.total <- as.numeric( table( sim$sample[ changing ] ) )
        data.table::rbindlist( lapply( seq_len( ncol( sim$halves ) ), function( i ) {
            half <- sim$halves[ , i ]
            more <- ( fold - 1 ) * ( half[ as.integer( sim$donor ) ] == 1 )
            cells <- n + added * more
            cells.total <- total + added.total * more
            r <- half.tests( donor.logit( cells, cells.total, sim$donor ), half )
            ari <- binary.ari( colSums( added * ( 1 + more ) ), colSums( cells ), sum( added.total * ( 1 + more ) ), sum( cells.total ) )
            rising <- which( r$up )
            data.frame( population = p, draw = i, n.features = length( ari ), ari = ari[ which.min( r$p ) ],
                        ari.rising = if ( length( rising ) ) ari[ rising[ which.min( r$p[ rising ] ) ] ] else 0,
                        ari.closest = max( ari ) )
        } ) )
    } ) )[ , fold := fold ][]
}

simulate.folds <- function( id, feature, K )
    cbind( id, data.table::rbindlist( lapply( cfg$simulation.folds, function( f ) simulate.top( feature, K, f ) ) ) )

one.file <- function( file ) data.table::rbindlist( lapply( clusterings.of( file, d ), function( clustering )
    simulate.folds( clustering$id, clustering$cluster[ sim$cells ], clustering$id$n.clusters ) ) )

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
    simulate.folds( data.frame( method = m, grid = 0L, k = 0L, seed = 0L, n.clusters = 0L ),
                    match( gated[[ m ]][ sim$cells ], sim$populations, nomatch = 0L ), length( sim$populations ) ) )
clustered <- over.clusterings( clustering.files( cfg, seeds = 1L ), one.file, cfg, c( "sim", "binary.ari", "simulate.top", "simulate.folds" ) )
result <- rbindlist( c( gated, clustered ) )

id <- c( "method", "grid", "k", "n.clusters", "fold" )
values <- c( "ari", "ari.rising", "ari.closest" )
summary <- result[ , c( list( n.features = n.features[ 1L ], median.ari = median( ari ), at.least.half = mean( ari >= 0.5 ) ), lapply( .SD, mean ) ), by = id, .SDcols = values ]
set.seed( 1L )
draws <- cfg$simulation.draws
resampled <- replicate( 2000L, sample( draws, draws, replace = TRUE ) )
interval <- result[ , .( ari = mean( ari ) ), by = c( id, "draw" ) ][ order( draw ),
    as.list( stats::quantile( colMeans( matrix( ari[ resampled ], draws ) ), c( 0.025, 0.975 ) ) ), by = id ]
setnames( interval, c( "2.5%", "97.5%" ), c( "lower", "upper" ) )
summary <- merge( summary, interval, by = id, sort = FALSE )
fwrite( summary, file.path( dir, "top_feature_ari.csv" ) )
fwrite( result[ , lapply( .SD, mean ), by = c( id, "population" ), .SDcols = values ], file.path( dir, "top_feature_ari_populations.csv" ) )
print( summary[ n.clusters == 0 | ( method == "FlowSOM" & grid == 10 & k == 20 ) | ( method == "PhenoGraph" & k == 30 ) ] )
