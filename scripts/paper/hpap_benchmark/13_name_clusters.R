# 13_name_clusters.R
#
# Scores every clustering with its clusters named from their markers, without the drawn
# gates (naming_functions.R), beside the three AutoGating models.  Clusters with the
# same name are merged.  Scored against the drawn gates on the cells of the donors that
# trained no AutoGating model, at the populations of names_only_levels.csv (L1: 8
# lineages, L2: 20 subsets) and activation_names_only.csv (L3: activation states).
#
# Activation states are scored in two ways: with the parent population as the method
# itself finds it ("own"), and among the cells of the drawn parent ("drawn parent").
#
# Writes in <out.dir>/naming:
#   scores.csv               per clustering (method, grid, k, seed), version of the
#                            naming rule and level: mean F1, populations with F1 of at
#                            least 0.8 and with recall of at least 0.5
#   scores_populations.csv   per population
#   scores_configurations.csv  per configuration and level, the version of the rule with
#                            the highest mean F1: means over the seeds (Figure 4A)
#
# Runs after 02, 03 and run_automated_models.R:
#   Rscript 13_name_clusters.R

source( "compare_config.R" )
source( file.path( cfg$compare.dir, "naming_functions.R" ) )
library( data.table )
dir <- file.path( cfg$out.dir, "naming" )
dir.create( dir, showWarnings = FALSE )

#' Precision, recall and F1 from the cells in a population that were called so (tp),
#' all cells called so and all cells in the population.
population.scores <- function( id, level, parent, population, tp, called, n ) data.frame( id, level = level, parent = parent,
    population = population, n.reference = n, precision = ifelse( called > 0, tp / called, NA ), recall = ifelse( n > 0, tp / n, NA ),
    f1 = ifelse( tp > 0, 2 * tp / ( called + n ), 0 ), row.names = NULL )

#' Scores of the clusterings in one result file.
score.clusterings <- function( file ) {
    use <- which( d$scored & d$other )
    totals <- list( L1 = colSums( outer( d$reference$L1[ use ], d$populations$L1, "==" ) ),
                    L2 = colSums( outer( d$reference$L2[ use ], d$populations$L2, "==" ) ), L3 = colSums( d$states[ use, ] ) )
    rbindlist( lapply( clusterings.of( file, d ), function( clustering ) {
        K <- clustering$id$n.clusters
        cluster <- clustering$cluster[ use ]
        cells <- tabulate( cluster, K )
        # Cells of each cluster in every population (clusters x populations).
        in.label <- function( l ) unclass( table( factor( cluster, seq_len( K ) ), factor( d$reference[[ l ]][ use ], d$populations[[ l ]] ) ) )
        in.column <- function( x ) vapply( seq_len( ncol( x ) ), function( j ) tabulate( cluster[ x[ use, j ] ], K ) + 0, numeric( K ) )
        inside <- list( L1 = in.label( "L1" ), L2 = in.label( "L2" ), L3 = in.column( d$states ) )
        in.parent <- in.column( d$parent )
        medians <- cluster.medians( d, clustering$cluster, K )
        size <- tabulate( clustering$cluster[ d$scored ], K )
        rbindlist( lapply( naming.versions, function( v ) {
            names <- name.clusters( medians, v, size, cell.cuts, d$states.table )
            id <- cbind( clustering$id, version = v )
            by.name <- lapply( c( L1 = "L1", L2 = "L2" ), function( l ) {
                called <- matrix( outer( names[[ l ]], d$populations[[ l ]], "==" ), K )
                population.scores( id, l, "own", d$populations[[ l ]], colSums( inside[[ l ]] * called ), colSums( cells * called ), totals[[ l ]] )
            } )
            rbind( by.name$L1, by.name$L2,
                   population.scores( id, "L3", "own", d$states.table$label, colSums( inside$L3 * names$states ), colSums( cells * names$states ), totals$L3 ),
                   population.scores( id, "L3", "drawn parent", d$states.table$label, colSums( inside$L3 * names$states.marker ),
                                      colSums( in.parent * names$states.marker ), totals$L3 ) )
        } ) )
    } ) )
}

#' Scores of an AutoGating model from its labels and states of the same cells.
score.model <- function( model, labels, states ) {
    use <- d$scored & d$other
    id <- data.frame( method = model, grid = 0L, k = 0L, seed = 0L, n.clusters = 0L, version = "" )
    by.level <- lapply( c( "L1", "L2" ), function( l ) {
        truth <- outer( d$reference[[ l ]][ use ], d$populations[[ l ]], "==" )
        called <- outer( labels[[ l ]][ use ], d$populations[[ l ]], "==" )
        population.scores( id, l, "own", d$populations[[ l ]], colSums( truth & called ), colSums( called ), colSums( truth ) )
    } )
    truth <- d$states[ use, ]; called <- states[ use, ]; within <- called & d$parent[ use, ]
    rbind( rbindlist( by.level ),
           population.scores( id, "L3", "own", d$states.table$label, colSums( truth & called ), colSums( called ), colSums( truth ) ),
           population.scores( id, "L3", "drawn parent", d$states.table$label, colSums( truth & within ), colSums( within ), colSums( truth ) ) )
}

d <- naming.data( cfg )
models <- list( score.model( "AutoGating, converted and edited", d$own, d$own.states ) )
for ( arm in c( "names_only", "converted" ) ) {
    a <- automated.labels( cfg, d, arm )
    models[[ arm ]] <- score.model( c( names_only = "AutoGating, marker names", converted = "AutoGating, converted" )[[ arm ]], a$labels, a$states )
}
rm( d, a ); invisible( gc() )

clusterings <- over.clusterings( clustering.files( cfg ), score.clusterings, cfg, "population.scores" )
scores <- rbindlist( c( models, clusterings ) )
fwrite( scores, file.path( dir, "scores_populations.csv" ) )

# Populations without a drawn cell are left out of the summaries.
id <- c( "method", "grid", "k", "seed", "n.clusters", "version", "level", "parent" )
summary <- scores[ n.reference > 0, .( populations = .N, mean.f1 = mean( f1 ), f1.above.0.8 = sum( f1 >= 0.8 ), found = sum( recall >= 0.5 ) ), by = id ]
fwrite( summary, file.path( dir, "scores.csv" ) )

best <- summary[ parent == "own", .( n.clusters = median( n.clusters ), mean.f1 = mean( mean.f1 ), f1.above.0.8 = median( f1.above.0.8 ), found = median( found ) ),
                 by = .( level, method, grid, k, version ) ][ order( level, method, grid, k, -mean.f1 ) ]
best <- best[ !duplicated( best[ , .( level, method, grid, k ) ] ) ]
fwrite( best, file.path( dir, "scores_configurations.csv" ) )
print( best[ grepl( "AutoGating", method ) | ( method == "FlowSOM" & grid == 10 & k == 20 ) | ( method == "PhenoGraph" & k == 30 ) ] )
print( best[ !grepl( "AutoGating", method ), .SD[ which.max( mean.f1 ) ], by = level ] )
