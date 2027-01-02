# 5_score.R
#
# How much the result of the constant sample depends on its companions, and whether the
# mice without Tregs are recognised (Figure 4C).
#
# Cells that change group: the groups of two runs are matched one to one so that as many
# cells of the constant sample as possible stay in the same group; the others have
# changed.  Names are not used.  The groups are the metaclusters for FlowSOM, and the
# cells with the same set of populations for AutoGating.  The adjusted Rand index (ARI)
# of the same two groupings is given beside it: 1 for the same groups, 0 for what chance
# gives.
#
# Tregs as % of CD4 T cells, for every sample of every run.  The metaclusters are named
# from their median markers: for each marker the medians of the 20 metaclusters are
# divided into a low and a high group (k-means), and a cluster is positive above the
# midpoint of the two group means.  CD4 T cells are CD3+CD4+, Tregs also FOXP3+.  A mouse
# counts as having no Tregs below 1%.
#
# Writes in <out.dir>:
#   reproducibility_pairs.csv   method, constant sample, what varied (companions or seed),
#                               % of cells changing group and ARI, per pair of runs
#   reproducibility_tregs.csv   method, run, sample, genotype and Treg share
#
#   Rscript 5_score.R

source( "settings.R" )
suppressMessages( { library( data.table ); library( igraph ) } )

#' Share of cells outside the best one-to-one matching of two groupings.
changed <- function( a, b ) {
    n <- table( a, b )
    n <- matrix( as.numeric( n ), nrow( n ) )
    g <- make_full_bipartite_graph( nrow( n ), ncol( n ) )
    e <- as_edgelist( g, names = FALSE )
    m <- max_bipartite_match( g, weights = n[ cbind( e[ , 1L ], e[ , 2L ] - nrow( n ) ) ] + 1e-9 )
    1 - m$matching_weight / sum( n )
}

#' Adjusted Rand index of two groupings of the same cells.
adjusted.rand <- function( a, b ) {
    pairs <- function( n ) sum( n * ( n - 1 ) / 2 )
    n <- table( a, b )
    n <- matrix( as.numeric( n ), nrow( n ) )
    first <- pairs( rowSums( n ) ); second <- pairs( colSums( n ) )
    expected <- first * second / pairs( sum( n ) )
    ( pairs( n ) - expected ) / ( ( first + second ) / 2 - expected )
}

two.group.cut <- function( v ) {
    v <- v[ is.finite( v ) ]
    if ( length( unique( v ) ) < 3L ) return( mean( range( v ) ) )
    mean( kmeans( v, centers = range( v ), iter.max = 100L )$centers )
}

groups <- list(); tregs <- list()
add <- function( method, run, constant, seed, sample, group, cd4, treg ) {
    groups[[ length( groups ) + 1L ]] <<- list( method = method, run = run, constant = constant, seed = seed, group = group[ sample == constant ] )
    if ( seed == 1L ) tregs[[ length( tregs ) + 1L ]] <<- data.table( sample, cd4, treg )[
        , .( method = method, run = run, scurfy = sample[ 1L ] %in% scurfy, tregs_pct_of_cd4 = if ( any( cd4 ) ) 100 * sum( treg ) / sum( cd4 ) else 0 ), by = sample ]
}

for ( file in list.files( out( "autogating" ), "\\.rds$", full.names = TRUE ) ) {
    r <- readRDS( file )
    member <- do.call( rbind, r$populations )
    sample <- rep( names( r$populations ), vapply( r$populations, nrow, 0L ) )
    group <- as.integer( factor( member %*% 2^( seq_len( ncol( member ) ) - 1L ) ) )
    add( "AutoGating", r$run, r$constant, 1L, sample, group, member[ , "CD4" ], member[ , "CD4 Treg" ] )
}

for ( file in list.files( out( "flowsom" ), "\\.rds$", full.names = TRUE ) ) {
    r <- readRDS( file )
    x <- as.data.table( do.call( rbind, lapply( unique( r$sample ), function( m )
        readRDS( out( "flowsom_input", paste0( m, ".rds" ) ) )[ , c( "CD3", "CD4", "FoxP3" ) ] ) ) )
    medians <- x[ , lapply( .SD, median ), keyby = .( cluster = r$metacluster ) ]
    # Clusters with less than a tenth of the mean cell number do not set the cuts.
    cells <- as.integer( table( r$metacluster ) )
    large <- cells >= mean( cells ) / 10
    positive <- vapply( c( "CD3", "CD4", "FoxP3" ), function( m ) medians[[ m ]] > two.group.cut( medians[[ m ]][ large ] ), logical( nrow( medians ) ) )
    cd4 <- medians$cluster[ positive[ , "CD3" ] & positive[ , "CD4" ] ]
    treg <- medians$cluster[ positive[ , "CD3" ] & positive[ , "CD4" ] & positive[ , "FoxP3" ] ]
    add( "FlowSOM", r$run, r$constant, r$seed, r$sample, r$metacluster, r$metacluster %in% cd4, r$metacluster %in% treg )
}

info <- rbindlist( lapply( groups, function( g ) as.data.table( g[ c( "method", "run", "constant", "seed" ) ] ) ) )
pairs.of <- function( use, varied ) {
    if ( length( use ) < 2L ) return( NULL )
    p <- utils::combn( use, 2L )
    between <- function( FUN ) apply( p, 2L, function( i ) FUN( groups[[ i[ 1L ] ]]$group, groups[[ i[ 2L ] ]]$group ) )
    data.table( method = info$method[ use[ 1L ] ], constant_sample = names( constant.samples )[ match( info$constant[ use[ 1L ] ], constant.samples ) ], varied = varied,
                cells_changing_group_pct = 100 * between( changed ), adjusted_rand_index = between( adjusted.rand ) )
}
pairs <- rbindlist( unlist( lapply( unique( info$method ), function( m ) lapply( constant.samples, function( k ) rbind(
    pairs.of( info[ , which( method == m & constant == k & seed == 1L ) ], "companions" ),
    pairs.of( info[ , which( method == m & constant == k & run == paste0( k, "_01" ) ) ], "seed" ) ) ) ), recursive = FALSE ) )
tregs <- rbindlist( tregs )
fwrite( pairs, out( "reproducibility_pairs.csv" ) )
fwrite( tregs[ , .( method, run, sample, scurfy, tregs_pct_of_cd4 ) ], out( "reproducibility_tregs.csv" ) )
print( pairs[ , .( pairs = .N, median = median( cells_changing_group_pct ),
                 median_ari = median( adjusted_rand_index ), lowest_ari = min( adjusted_rand_index ) ), by = .( method, constant_sample, varied ) ] )
print( tregs[ , .( values = .N, right = sum( ( tregs_pct_of_cd4 < 1 ) == scurfy ) ), by = .( method, scurfy ) ] )
