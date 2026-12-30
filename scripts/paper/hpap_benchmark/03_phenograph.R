# 03_phenograph.R
#
# PhenoGraph sweep on the pooled scoring events of all samples, for every k
# in cfg$phenograph.k and seed in cfg$phenograph.seeds.  PhenoGraph cannot
# map new events, so its per-sample counts come from the scoring events only.
#
# The steps are those of Rphenograph(): exact kNN search (RANN::nn2),
# Jaccard weights between neighbour sets (Rphenograph's jaccard_coeff),
# undirected weighted graph, Louvain (igraph::cluster_louvain).  Only the
# Louvain step is random, so the kNN search is run once, at the largest k,
# and saved; each k takes its first k neighbours (nn2 sorts them by
# distance), and its graph is built once and clustered with every seed.  For
# the same seed the clusters match Rphenograph( x, k ), apart from ties in
# neighbour distance at the k-th neighbour.
#
# Graph vertices are named by event row, which maps the communities back to
# events.  Events without a neighbour link get cluster 0.
#
# Writes cfg$out.dir/phenograph_knn.rds (neighbour matrix, search time) and
# cfg$out.dir/phenograph/k<k>_seed<s>.rds with:
#   clusters  cluster of every scoring event (in read.score.set() order);
#   counts    samples x clusters matrix of scoring events per cluster;
#   seconds   times of the kNN search (shared by all runs, at the largest
#             k), Jaccard weights and graph (shared by the seeds of one k),
#             and Louvain.
#
# Runs after 01_gate_events.R.  Existing result files are skipped.
# Run in R from the compare folder:
#   source( "03_phenograph.R" )

source( "compare_config.R" )
# jaccard_coeff is Rcpp-compiled code that does not import Rcpp, so load it here.
loadNamespace( "Rcpp" )

samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )$sample
score.set <- read.score.set( cfg, samples )
x <- score.set$expr[ , cfg$cluster.markers, drop = FALSE ]
dir.create( file.path( cfg$out.dir, "phenograph" ), showWarnings = FALSE )
message( sprintf( "PhenoGraph on %d events x %d markers", nrow( x ), ncol( x ) ) )

out.file <- function( k, seed ) file.path( cfg$out.dir, "phenograph", sprintf( "k%d_seed%d.rds", k, seed ) )
todo <- expand.grid( seed = cfg$phenograph.seeds, k = cfg$phenograph.k )
todo <- todo[ !file.exists( out.file( todo$k, todo$seed ) ), ]

if ( nrow( todo ) > 0L ) {
    # Neighbours of every event, nearest first, self excluded.
    knn.file <- file.path( cfg$out.dir, "phenograph_knn.rds" )
    k.max <- max( cfg$phenograph.k )
    knn <- if ( file.exists( knn.file ) ) readRDS( knn.file ) else NULL
    if ( is.null( knn ) || knn$k < k.max || knn$n != nrow( x ) ) {
        t.knn <- system.time(
            idx <- RANN::nn2( x, x, k = k.max + 1L, searchtype = "standard" )$nn.idx[ , -1L ] )[[ "elapsed" ]]
        knn <- list( k = k.max, n = nrow( x ), idx = idx, seconds = t.knn )
        saveRDS( knn, knn.file )
        rm( idx )
        message( sprintf( "kNN search, k = %d: %.0f s", k.max, t.knn ) )
    }
}

for ( k in unique( todo$k ) ) {
    t.jaccard <- system.time(
        links <- Rphenograph:::jaccard_coeff( knn$idx[ , seq_len( k ), drop = FALSE ] ) )[[ "elapsed" ]]
    t.graph <- system.time( {
        links <- links[ links[ , 1L ] > 0, , drop = FALSE ]
        relations <- as.data.frame( links )
        colnames( relations ) <- c( "from", "to", "weight" )
        g <- igraph::graph_from_data_frame( relations, directed = FALSE )
    } )[[ "elapsed" ]]
    rm( links, relations )

    for ( seed in todo$seed[ todo$k == k ] ) {
        set.seed( seed )
        t.louvain <- system.time( community <- igraph::cluster_louvain( g ) )[[ "elapsed" ]]
        membership <- igraph::membership( community )
        clusters <- integer( nrow( x ) )
        clusters[ as.integer( names( membership ) ) ] <- as.integer( membership )

        counts <- unclass( table( factor( score.set$sample, levels = samples ),
                                  factor( clusters, levels = sort( unique( clusters ) ) ) ) )

        saveRDS( list( k = k, seed = seed, clusters = clusters, counts = counts,
                       seconds = list( knn = knn$seconds, knn.k = knn$k, jaccard = t.jaccard,
                                       graph = t.graph, louvain = t.louvain ) ),
                 out.file( k, seed ) )
        message( sprintf( "k %d seed %d: %d clusters; Jaccard %.0f s, graph %.0f s, Louvain %.0f s",
                          k, seed, length( unique( clusters ) ), t.jaccard, t.graph, t.louvain ) )
    }
    rm( g )
}
