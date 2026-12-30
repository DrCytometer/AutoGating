# 02_flowsom.R
#
# FlowSOM sweep (Bioconductor FlowSOM, standard calls).  For every grid size
# and seed, the SOM is built on the pooled scoring events of all samples
# (cfg$score.per.sample per sample), metaclustered at every k in
# cfg$flowsom.k smaller than the number of nodes, and the kept events of
# each sample (cfg$events.per.sample) are mapped onto it with NewData() for
# per-sample counts.
#
# Writes cfg$out.dir/flowsom/grid<g>_seed<s>.rds with:
#   nodes        node of every scoring event (in read.score.set() order);
#   meta         list k -> metacluster of every node;
#   node.counts  samples x nodes matrix of kept events per node;
#   seconds      build, metaclustering (each k) and mapping times.
#
# Runs after 01_gate_events.R.  Existing result files are skipped.
# Run in R from the compare folder:
#   source( "02_flowsom.R" )

source( "compare_config.R" )
library( FlowSOM )

samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )$sample
score.set <- read.score.set( cfg, samples )
x <- score.set$expr[ , cfg$cluster.markers, drop = FALSE ]
dir.create( file.path( cfg$out.dir, "flowsom" ), showWarnings = FALSE )
message( sprintf( "FlowSOM on %d events x %d markers", nrow( x ), ncol( x ) ) )

for ( grid in cfg$flowsom.grid ) for ( seed in cfg$flowsom.seeds ) {
    out.file <- file.path( cfg$out.dir, "flowsom", sprintf( "grid%d_seed%d.rds", grid, seed ) )
    if ( file.exists( out.file ) ) next
    ks <- cfg$flowsom.k[ cfg$flowsom.k < grid * grid ]

    t.build <- system.time(
        fsom <- FlowSOM( x, colsToUse = cfg$cluster.markers, xdim = grid, ydim = grid,
                         rlen = cfg$flowsom.rlen, nClus = min( ks ), seed = seed, silent = TRUE ) )[[ "elapsed" ]]
    nodes <- GetClusters( fsom )

    meta <- list(); t.meta <- numeric( 0 )
    for ( k in ks ) {
        t.meta[ as.character( k ) ] <- system.time(
            meta[[ as.character( k ) ]] <- as.integer(
                metaClustering_consensus( fsom$map$codes, k = k, seed = seed ) ) )[[ "elapsed" ]]
    }

    node.counts <- matrix( 0L, length( samples ), grid * grid, dimnames = list( samples, NULL ) )
    t.map <- 0
    for ( s in samples ) {
        e <- readRDS( sample.file( cfg, s ) )
        t.map <- t.map + system.time(
            mapped <- GetClusters( NewData( fsom, e$expr[ , cfg$cluster.markers, drop = FALSE ] ) )
        )[[ "elapsed" ]]
        node.counts[ s, ] <- tabulate( mapped, grid * grid )
    }

    saveRDS( list( grid = grid, seed = seed, nodes = nodes, meta = meta, node.counts = node.counts,
                   seconds = list( build = t.build, meta = t.meta, map = t.map ) ), out.file )
    message( sprintf( "grid %d seed %d: build %.0f s, map %.0f s", grid, seed, t.build, t.map ) )
}
