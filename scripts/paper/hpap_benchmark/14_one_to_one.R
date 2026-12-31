# 14_one_to_one.R
#
# Scores the clusterings without merging clusters: each population gets at most one
# cluster and each cluster at most one population, matched so that the sum of F1 is as
# high as possible (Hungarian method, clue::solve_LSAP).  A population without a cluster
# has F1 0.  The drawn labels are used for the match only.  04_score.R gives the other
# extreme, where every cluster takes the drawn label of most of its cells and clusters
# with the same label are merged.
#
# Levels as in 04_score.R: L1 and L2 of hpap_levels.csv without the catch-all labels,
# and L3, the activation states of hpap_activation.csv.  States overlap (a CD4 Tcm can
# be CD127+ and CD27+), so they are also scored with one cluster allowed to serve
# several states.  Both are done with the parent population taken from the drawn gates
# and without, where a cluster has to match the state among all scored cells.
# The AutoGating model of `cfg` is scored in the same two ways for the parent.
#
# Writes in <out.dir>/one_to_one:
#   scores.csv               per clustering, level and way of scoring: mean F1,
#                            populations with F1 of at least 0.8 and with recall of at
#                            least 0.5
#   scores_populations.csv   per population
#
# Runs after 02 and 03:
#   Rscript 14_one_to_one.R

source( "compare_config.R" )
dir <- file.path( cfg$out.dir, "one_to_one" )
dir.create( dir, showWarnings = FALSE )

samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )$sample
set <- read.score.set( cfg, samples )
set$expr <- NULL
states <- utils::read.csv( file.path( cfg$compare.dir, cfg$activation.file ), stringsAsFactors = FALSE, check.names = FALSE )
states <- states[ colSums( is.na( set$act.flowjo[ , states$label ] ) ) == 0, ]

scored <- set$labels$flowjo.L1 != outside.label
drawn <- lapply( c( L1 = "L1", L2 = "L2" ), function( l ) set$labels[[ paste0( "flowjo.", l ) ]][ scored ] )
own <- lapply( c( L1 = "L1", L2 = "L2" ), function( l ) set$labels[[ paste0( "autogating.", l ) ]][ scored ] )
populations <- lapply( drawn, function( x ) setdiff( unique( x ), cfg$sep.catch.all ) )
parent <- vapply( seq_len( nrow( states ) ), function( i ) drawn[[ states$parent.level[ i ] ]] == states$parent[ i ], logical( sum( scored ) ) )
truth <- set$act.flowjo[ scored, states$label ] & parent
calls <- set$act.autogating[ scored, states$label ]
calls[ is.na( calls ) ] <- FALSE
rm( set ); invisible( gc() )

#' F1 and recall of each population with its matched cluster.  `tp`: clusters x
#' populations; `size`: cells per cluster, or clusters x populations when only the cells
#' of the drawn parent count; `n`: cells per population.
matched.scores <- function( tp, size, n, one.to.one ) {
    f1 <- 2 * tp / ( if ( is.matrix( size ) ) sweep( size, 2L, n, "+" ) else outer( size, n, "+" ) )
    f1[ !is.finite( f1 ) ] <- 0
    if ( one.to.one ) {
        m <- t( f1 )
        if ( ncol( m ) < nrow( m ) ) m <- cbind( m, matrix( 0, nrow( m ), nrow( m ) - ncol( m ) ) )
        cluster <- as.integer( clue::solve_LSAP( m, maximum = TRUE ) )
    } else cluster <- max.col( t( f1 ), ties.method = "first" )
    at <- cbind( cluster, seq_along( n ) )[ cluster <= nrow( f1 ), , drop = FALSE ]
    f <- r <- numeric( length( n ) )
    f[ at[ , 2L ] ] <- f1[ at ]
    r[ at[ , 2L ] ] <- tp[ at ] / n[ at[ , 2L ] ]
    r[ f == 0 ] <- 0
    data.frame( population = names( n ), f1 = f, recall = r )
}

score.clusters <- function( id, cluster ) {
    found <- sort( unique( cluster ) )
    cluster <- match( cluster, found ); K <- length( found )
    in.column <- function( x ) vapply( seq_len( ncol( x ) ), function( j ) tabulate( cluster[ x[ , j ] ], K ) + 0, numeric( K ) )
    size <- tabulate( cluster, K )
    n.states <- colSums( truth )
    labels <- lapply( c( L1 = "L1", L2 = "L2" ), function( l ) {
        n <- vapply( populations[[ l ]], function( p ) sum( drawn[[ l ]] == p ), 0L )
        tp <- unclass( table( factor( cluster, seq_len( K ) ), factor( drawn[[ l ]], populations[[ l ]] ) ) )
        cbind( level = l, scoring = "one to one", matched.scores( tp, size, n, TRUE ) )
    } )
    tp <- in.column( truth ); in.parent <- in.column( parent )
    state <- function( scoring, size, one.to.one ) cbind( level = "L3", scoring = scoring, matched.scores( tp, size, n.states, one.to.one ) )
    cbind( id, n.clusters = K, rbind( labels$L1, labels$L2,
        state( "one to one", size, TRUE ), state( "one cluster, several states", size, FALSE ),
        state( "one to one, drawn parent", in.parent, TRUE ), state( "one cluster, several states, drawn parent", in.parent, FALSE ) ), row.names = NULL )
}

score.file <- function( file ) {
    r <- readRDS( file )
    if ( is.null( r$nodes ) ) return( score.clusters( data.frame( method = "PhenoGraph", grid = 0L, k = r$k, seed = r$seed ), r$clusters[ scored ] ) )
    nodes <- r$nodes[ scored ]
    do.call( rbind, c( list( score.clusters( data.frame( method = "FlowSOM nodes", grid = r$grid, k = 0L, seed = r$seed ), nodes ) ),
        lapply( names( r$meta ), function( k )
            score.clusters( data.frame( method = "FlowSOM", grid = r$grid, k = as.integer( k ), seed = r$seed ), r$meta[[ k ]][ nodes ] ) ) ) )
}

score.model <- function() {
    one <- function( level, scoring, truth, called ) {
        tp <- colSums( truth & called ); n <- colSums( truth )
        cbind( level = level, scoring = scoring, data.frame( population = colnames( truth ), f1 = ifelse( tp > 0, 2 * tp / ( colSums( called ) + n ), 0 ),
                                                             recall = ifelse( n > 0, tp / n, 0 ) ) )
    }
    labels <- lapply( c( "L1", "L2" ), function( l ) {
        is <- function( x ) { m <- outer( x, populations[[ l ]], "==" ); colnames( m ) <- populations[[ l ]]; m }
        one( l, "own labels", is( drawn[[ l ]] ), is( own[[ l ]] ) )
    } )
    cbind( data.frame( method = "AutoGating", grid = 0L, k = 0L, seed = 0L ), n.clusters = 0L,
           rbind( labels[[ 1L ]], labels[[ 2L ]], one( "L3", "own parent", truth, calls ), one( "L3", "drawn parent", truth, calls & parent ) ), row.names = NULL )
}

files <- unlist( lapply( c( "flowsom", "phenograph" ), function( folder )
    list.files( file.path( cfg$out.dir, folder ), "\\.rds$", full.names = TRUE ) ) )
cl <- parallel::makeCluster( min( cfg$naming.workers, length( files ) ) )
parallel::clusterExport( cl, c( "scored", "drawn", "populations", "parent", "truth", "matched.scores", "score.clusters" ) )
scores <- do.call( rbind, c( list( score.model() ), parallel::parLapplyLB( cl, files, score.file, chunk.size = 1L ) ) )
parallel::stopCluster( cl )
utils::write.csv( scores, file.path( dir, "scores_populations.csv" ), row.names = FALSE )

library( data.table )
summary <- as.data.table( scores )[ , .( populations = .N, mean.f1 = mean( f1 ), f1.above.0.8 = sum( f1 >= 0.8 ), found = sum( recall >= 0.5 ) ),
                                    by = .( method, grid, k, seed, n.clusters, level, scoring ) ]
fwrite( summary, file.path( dir, "scores.csv" ) )
print( summary[ method == "AutoGating" ] )
print( summary[ method != "AutoGating", .( mean.f1 = mean( mean.f1 ), f1.above.0.8 = median( f1.above.0.8 ) ), by = .( method, grid, k, level, scoring ) ][
    , .( best.mean.f1 = max( mean.f1 ), most.above.0.8 = max( f1.above.0.8 ) ), by = .( level, scoring ) ] )
