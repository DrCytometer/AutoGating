# som_maps.R
#
# The self-organising maps and metaclusters of FlowSOM, without the parts of
# FlowSOM() that the spike-in scripts do not use (spanning tree, medians and
# spreads per node, plots of every consensus matrix).  Codes, nodes and
# metaclusters are those of FlowSOM(), GetClusters() and
# metaClustering_consensus() for the same seed.  setup.som.maps() compares them on
# simulated events with the installed FlowSOM, and leaves to FlowSOM what is not
# identical.
#
# The map is trained by som_maps.c, compiled once into the folder given to
# setup.som.maps().  Without a compiler (Rtools), FlowSOM's own SOM() is used:
# the results are the same, the training takes about twice as long.

#' Compile and check som_maps.c.  Returns what the workers give to use.som.maps():
#' the path of the library ("" to use FlowSOM's SOM()), and whether the
#' metaclusters are calculated here.
setup.som.maps <- function( dir, source.file = "som_maps.c" ) {
    source.file <- normalizePath( source.file, "/" )
    dir <- file.path( dir, paste0( "som_maps_", substr( unname( tools::md5sum( source.file ) ), 1L, 8L ), "_R", getRversion() ) )
    lib <- file.path( dir, paste0( "som_maps", .Platform$dynlib.ext ) )
    if ( !file.exists( lib ) ) {
        dir.create( dir, recursive = TRUE, showWarnings = FALSE )
        file.copy( source.file, file.path( dir, "som_maps.c" ), overwrite = TRUE )
        old <- setwd( dir )
        try( suppressWarnings( system2( file.path( R.home( "bin" ), "R" ), c( "CMD", "SHLIB", "som_maps.c" ),
                                        stdout = "compile.log", stderr = "compile.log" ) ), silent = TRUE )
        setwd( old )
    }
    use <- list( library = if ( file.exists( lib ) ) normalizePath( lib, "/" ) else "", metaclusters = TRUE )
    if ( !use.som.maps( use ) ) message( "som_maps.c could not be compiled; FlowSOM's own function trains the maps, in about twice the time." )

    # 5,000 events around 40 centres, 10 x 10 nodes, 20 and 40 metaclusters.
    set.seed( 1L )
    x <- matrix( stats::rnorm( 40L * 20L ), 40L )[ sample.int( 40L, 5000L, replace = TRUE ), ] + stats::rnorm( 5000L * 20L, sd = 0.3 )
    colnames( x ) <- paste0( "M", seq_len( ncol( x ) ) )
    own <- train.som( x, 10L, 10L, 1L )
    fsom <- FlowSOM::FlowSOM( x, colsToUse = colnames( x ), xdim = 10, ydim = 10, rlen = 10, nClus = 5, seed = 1L, silent = TRUE )
    same <- identical( unname( own$codes ), unname( fsom$map$codes ) ) && identical( own$nodes, as.integer( FlowSOM::GetClusters( fsom ) ) )
    if ( !same ) {
        if ( use$library == "" ) stop( "FlowSOM::SOM() does not give the map of FlowSOM()." )
        message( "som_maps.c does not give the map of FlowSOM(); FlowSOM's own function trains the maps, in about twice the time." )
        use$library <- ""
    }
    meta <- lapply( c( 20L, 40L ), function( k ) as.integer( FlowSOM::metaClustering_consensus( fsom$map$codes, k = k, seed = 1L ) ) )
    use$metaclusters <- identical( unname( consensus.metaclusters( fsom$map$codes, c( 20L, 40L ), 1L ) ), meta )
    if ( !use$metaclusters ) message( "The metaclusters differ from FlowSOM's; its own function is used." )
    if ( same && use$metaclusters ) message( "som_maps.R gives the codes, nodes and metaclusters of FlowSOM()." )
    use.som.maps( use )
    use
}

#' Settings of setup.som.maps() for this session; TRUE when the library is loaded.
use.som.maps <- function( use ) {
    ok <- nzchar( use$library ) &&
        !inherits( try( if ( !is.loaded( "train_map" ) ) dyn.load( use$library ), silent = TRUE ), "try-error" )
    options( som.maps.compiled = ok, som.maps.metaclusters = use$metaclusters )
    ok
}

#' Map of `grid` x `grid` nodes on the columns of `x` (a matrix of doubles):
#' the codes (nodes x columns) and the node of every row.
train.som <- function( x, grid, rlen, seed ) {
    force( x )      # evaluated before the seed is set
    set.seed( seed )
    if ( !isTRUE( getOption( "som.maps.compiled" ) ) ) {
        som <- FlowSOM::SOM( x, xdim = grid, ydim = grid, rlen = rlen, silent = TRUE )
        return( list( codes = som$codes, nodes = as.integer( som$mapping[ , 1L ] ) ) )
    }
    start <- x[ sample( seq_len( nrow( x ) ), grid * grid, replace = FALSE ), , drop = FALSE ]
    distance <- as.matrix( stats::dist( expand.grid( seq_len( grid ), seq_len( grid ) ), method = "maximum" ) )
    codes <- .Call( "train_map", x, start, distance, c( 0.05, 0.01 ), stats::quantile( distance, 0.67 ) * c( 1, 0 ), as.integer( rlen ) )
    dimnames( codes ) <- list( NULL, colnames( x ) )
    list( codes = codes, nodes = .Call( "map_events", x, codes ) )
}

#' Nearest node of every row of `x`.
nearest.node <- function( codes, x ) {
    x <- x[ , colnames( codes ), drop = FALSE ]
    if ( isTRUE( getOption( "som.maps.compiled" ) ) && is.double( x ) ) return( .Call( "map_events", x, codes ) )
    as.integer( FlowSOM:::MapDataToCodes( codes, x )[ , 1L ] )
}

#' Consensus metaclusters of the nodes for each number of clusters in `ks`:
#' 100 hierarchical clusterings (average linkage, Euclidean distance) of 90% of
#' the nodes, then one of the share of them in which two nodes were together.
consensus.metaclusters <- function( codes, ks, seed ) {
    if ( isFALSE( getOption( "som.maps.metaclusters" ) ) )
        return( lapply( stats::setNames( ks, ks ), function( k ) as.integer( FlowSOM::metaClustering_consensus( codes, k = k, seed = seed ) ) ) )
    n <- nrow( codes )
    distance <- as.matrix( stats::dist( codes ) )
    drawn <- matrix( 0, n, n )
    together <- lapply( ks, function( k ) drawn )
    set.seed( seed )
    for ( i in seq_len( 100L ) ) {
        s <- sort( sample( n, floor( n * 0.9 ), replace = FALSE ) )
        tree <- stats::hclust( stats::as.dist( distance[ s, s ] ), method = "average" )
        drawn[ s, s ] <- drawn[ s, s ] + 1
        for ( j in seq_along( ks ) ) {
            cl <- stats::cutree( tree, ks[ j ] )
            together[[ j ]][ s, s ] <- together[[ j ]][ s, s ] + outer( cl, cl, "==" )
        }
    }
    lapply( stats::setNames( seq_along( ks ), ks ), function( j ) {
        share <- together[[ j ]] / drawn
        share[ drawn == 0 ] <- 0
        as.integer( stats::cutree( stats::hclust( stats::as.dist( 1 - share ), method = "average" ), ks[ j ] ) )
    } )
}
