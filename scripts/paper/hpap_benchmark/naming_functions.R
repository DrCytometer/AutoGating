# naming_functions.R
#
# Clusters named from their markers, without the drawn gates.  Shared by
# 13_name_clusters.R, 15_cost_of_splitting.R, 16_power_same_change.R and
# 19_top_feature_ari.R.
#
# What the names use: the median of each marker over the scoring cells of a cluster,
# and the definitions of the cell types.  Neither the drawn gates nor the thresholds
# of AutoGating are used.  Clusters with the same name are then merged, as an analyst
# does.  The definitions are those of the cell type library that the names-only model
# is built from, so both know the same about the cell types.  The first match counts:
#
#   B cell CD19+CD3-, T cell CD3+CD19-
#   CD3-CD19- and CD15+, CD14+ or CD56+: granulocyte, monocyte or NK cell, whichever
#     marker is furthest above its cut, as a share of the distance from the cut to the
#     99th percentile of the clusters
#   other CD3-CD19-: HSC CD34+CD11c-, DC HLA-DR+CD16-, ILC CD127+HLA-DR-
#   granulocyte: neutrophil CD16+, eosinophil CD16-
#   NK cell: CD56dim CD16+, CD56bright CD16-
#   DC: cDC CD11c+CD123-, pDC CD123+CD11c-
#   T cell: CD4+CD8- or CD8+CD4-; CD4 Treg CD25+CD127-; the others by CD45RA and CCR7:
#     naive +/+, Tcm -/+, Tem -/-, Temra +/-
#   B cell: plasmablast CD27+CD38+ in the upper of the two groups into which CD38
#     divides the B cell clusters; the other CD27+
#   activation state: a cluster with the name of the parent population whose median of
#     the marker is positive
#
# When a median counts as positive, in three versions:
#   A  the cluster medians of a marker are divided into two groups (k-means); the cut
#      is halfway between the two group means
#   B  the same with single cells, so the cut is the same for every clustering
#   C  medians scaled from the 1st to the 99th percentile of the clusters, as in a
#      heatmap; the cut is 0.5
# Cuts and scaling use the clusters with at least a tenth of the average number of
# cells, so that a tiny cluster does not set them.

naming.versions <- c( "A", "B", "C" )


# ---- Cells, drawn populations and models --------------------------------------------

#' TRUE for the cells in the states of `states$reference` (one column per state), from
#' the calls of hpap_activation.csv.
join.states <- function( calls, states ) {
    calls[ is.na( calls ) ] <- FALSE
    out <- vapply( strsplit( states$reference, ";", fixed = TRUE ),
                   function( s ) rowSums( calls[ , s, drop = FALSE ] ) > 0, logical( nrow( calls ) ) )
    colnames( out ) <- states$label
    out
}

#' Labels of names_only_levels.csv from those of hpap_levels.csv.
join.labels <- function( labels, levels, level ) {
    d <- levels[ levels$level == level, ]
    parts <- strsplit( d$reference, ";", fixed = TRUE )
    out <- rep( d$label, lengths( parts ) )[ match( labels, unlist( parts ) ) ]
    ifelse( is.na( out ), "Other", out )
}

#' The scoring cells of all samples, at the levels of the names-only model:
#'   samples, sample, donor   the samples, and sample and donor of each cell
#'   expr                     expression on the display scale
#'   scored                   cells inside the drawn CD45+ gate
#'   other                    cells of donors that trained no AutoGating model
#'   reference, own           drawn labels and those of the reviewed model (L1, L2)
#'   states.table, states     activation_names_only.csv; the drawn states
#'   own.states               the states of the reviewed model
#'   parent                   cells inside the drawn parent of each state
naming.data <- function( cfg ) {
    samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )
    set <- read.score.set( cfg, samples$sample )
    levels <- utils::read.csv( file.path( cfg$compare.dir, "names_only_levels.csv" ), stringsAsFactors = FALSE )
    states <- utils::read.csv( file.path( cfg$compare.dir, "activation_names_only.csv" ), stringsAsFactors = FALSE )
    donor <- samples$donor[ match( set$sample, samples$sample ) ]
    scored <- set$labels$flowjo.L1 != outside.label
    at.levels <- function( method ) lapply( c( L1 = "L1", L2 = "L2" ), function( l )
        join.labels( set$labels[[ paste0( method, ".", l ) ]], levels, l ) )
    reference <- at.levels( "flowjo" )
    parent <- vapply( seq_len( nrow( states ) ), function( i )
        reference[[ states$parent.level[ i ] ]] == states$parent[ i ] & scored, logical( length( scored ) ) )
    list( samples = samples, sample = set$sample, donor = donor, expr = set$expr, scored = scored,
          other = !( donor %in% samples$donor[ samples$gate.calculation %in% TRUE ] ),
          populations = split( levels$label, levels$level ),
          reference = reference, own = at.levels( "autogating" ),
          states.table = states, states = join.states( set$act.flowjo, states ) & parent,
          own.states = join.states( set$act.autogating, states ), parent = parent )
}

#' L1 and L2 labels and activation states of an automated model ("converted" or
#' "names_only", run_automated_models.R) for the same cells.
automated.labels <- function( cfg, d, arm ) {
    set <- read.score.set( utils::modifyList( cfg, list( out.dir = file.path( cfg$out.dir, "automated", arm ) ) ), d$samples$sample )
    if ( nrow( set$expr ) != nrow( d$expr ) || max( abs( set$expr[ , c( "CD3", "CD19" ) ] - d$expr[ , c( "CD3", "CD19" ) ] ) ) > 0.02 )
        stop( arm, ": the model was applied to other cells than those that were clustered." )
    labels <- list( L1 = set$labels$autogating.L1, L2 = set$labels$autogating.L2 )
    if ( arm == "converted" ) {
        levels <- utils::read.csv( file.path( cfg$compare.dir, "names_only_levels.csv" ), stringsAsFactors = FALSE )
        labels <- lapply( c( L1 = "L1", L2 = "L2" ), function( l ) join.labels( labels[[ l ]], levels, l ) )
        states <- join.states( set$act.autogating, d$states.table )
    } else {
        states <- set$act.autogating[ , d$states.table$label ]
        states[ is.na( states ) ] <- FALSE
    }
    list( labels = labels, states = states )
}


# ---- Clusterings --------------------------------------------------------------------

clustering.files <- function( cfg, seeds = NULL ) {
    f <- unlist( lapply( c( "flowsom", "phenograph" ), function( folder )
        list.files( file.path( cfg$out.dir, folder ), "\\.rds$", full.names = TRUE ) ) )
    if ( is.null( seeds ) ) f else f[ sub( "^.*seed([0-9]+)[.]rds$", "\\1", f ) %in% seeds ]
}

#' The clusterings in a result file of 02_flowsom.R or 03_phenograph.R: `id`, the
#' cluster of every scoring cell, and the counts per sample (samples x clusters).
#' Clusters without scored cells are left out, the others numbered from 1.
clusterings.of <- function( file, d ) {
    r <- readRDS( file )
    one <- function( method, grid, k, clusters, counts ) {
        found <- sort( unique( clusters[ d$scored ] ) )
        if ( is.null( colnames( counts ) ) ) colnames( counts ) <- seq_len( ncol( counts ) )
        list( id = data.frame( method = method, grid = grid, k = k, seed = r$seed, n.clusters = length( found ) ),
              cluster = match( clusters, found ),
              counts = counts[ match( d$samples$sample, rownames( counts ) ), match( as.character( found ), colnames( counts ) ), drop = FALSE ] )
    }
    if ( is.null( r$nodes ) ) return( list( one( "PhenoGraph", 0L, r$k, r$clusters, r$counts ) ) )
    c( list( one( "FlowSOM nodes", r$grid, 0L, r$nodes, r$node.counts ) ),
       lapply( names( r$meta ), function( k )
           one( "FlowSOM", r$grid, as.integer( k ), r$meta[[ k ]][ r$nodes ], t( rowsum( t( r$node.counts ), r$meta[[ k ]] ) ) ) ) )
}

#' Median of every marker over the scored cells of each cluster (clusters x markers).
cluster.medians <- function( d, cluster, n = max( cluster, na.rm = TRUE ) ) {
    x <- data.table::as.data.table( d$expr[ d$scored, , drop = FALSE ] )
    x[ , cluster := cluster[ d$scored ] ]
    m <- x[ , lapply( .SD, stats::median ), by = cluster ]
    out <- matrix( NA_real_, n, ncol( d$expr ), dimnames = list( NULL, colnames( d$expr ) ) )
    out[ m$cluster, ] <- as.matrix( m[ , -1 ] )
    out
}


# ---- Names --------------------------------------------------------------------------

#' Halfway between the means of the two groups that k-means finds in `v`.
two.group.cut <- function( v ) {
    v <- v[ is.finite( v ) ]
    if ( length( unique( v ) ) < 2L || length( v ) < 3L ) return( mean( range( v ) ) )
    mean( stats::kmeans( v, centers = range( v ), iter.max = 100L )$centers )
}

#' The cuts of version B, from 200,000 random scored cells.
single.cell.cuts <- function( d ) {
    set.seed( 1L )
    apply( d$expr[ sample( which( d$scored ), min( 2e5, sum( d$scored ) ) ), ], 2L, two.group.cut )
}

#' Names of clusters from their medians (clusters x markers).  `size`: scored cells per
#' cluster; `cell.cuts`: from single.cell.cuts(), for version B.  Returns
#'   L1, L2           lineage and subset, "" without a name
#'   states           clusters x activation states: name of the parent and marker positive
#'   states.marker    the same from the marker alone, to be used within a given parent
name.clusters <- function( medians, version, size, cell.cuts, states ) {
    z <- medians
    large <- size >= mean( size ) / 10
    if ( version == "C" ) {
        low  <- apply( medians[ large, , drop = FALSE ], 2L, stats::quantile, 0.01, na.rm = TRUE )
        high <- apply( medians[ large, , drop = FALSE ], 2L, stats::quantile, 0.99, na.rm = TRUE )
        z <- sweep( sweep( medians, 2L, low ), 2L, pmax( high - low, 1e-9 ), "/" )
        z <- pmin( pmax( z, 0 ), 1 )
        cut <- rep( 0.5, ncol( medians ) )
    } else cut <- if ( version == "A" ) apply( medians[ large, , drop = FALSE ], 2L, two.group.cut ) else cell.cuts
    names( cut ) <- colnames( medians )
    is.positive <- sweep( z, 2L, cut, ">" )
    pos <- function( marker ) is.positive[ , marker ]
    neg <- function( marker ) !is.positive[ , marker ]
    n <- nrow( medians )

    # Lineages.
    L1 <- rep( "", n )
    L1[ pos( "CD19" ) & neg( "CD3" ) ] <- "B cells"
    L1[ pos( "CD3" ) & neg( "CD19" ) ] <- "T cells"
    rest <- neg( "CD3" ) & neg( "CD19" )
    top <- apply( z[ large, , drop = FALSE ], 2L, stats::quantile, 0.99, na.rm = TRUE )
    above <- function( marker ) ( z[ , marker ] - cut[[ marker ]] ) / max( top[[ marker ]] - cut[[ marker ]], 1e-6 )
    strength <- cbind( Granulocytes = above( "CD15" ), Monocytes = above( "CD14" ), "NK cells" = above( "CD56" ) )
    k <- rest & ( pos( "CD15" ) | pos( "CD14" ) | pos( "CD56" ) )
    L1[ k ] <- colnames( strength )[ max.col( strength, ties.method = "first" )[ k ] ]
    rest <- rest & !k
    L1[ rest & pos( "CD34" ) & neg( "CD11c" ) ] <- "HSCs"
    rest <- rest & L1 == ""
    L1[ rest & pos( "HLA-DR" ) & neg( "CD16" ) ] <- "DCs"
    L1[ rest & neg( "HLA-DR" ) & pos( "CD127" ) ] <- "ILCs"

    # Subsets.
    L2 <- rep( "", n )
    memory <- ifelse( pos( "CD45RA" ), ifelse( pos( "CCR7" ), "naive", "Temra" ), ifelse( pos( "CCR7" ), "Tcm", "Tem" ) )
    cd4 <- L1 == "T cells" & pos( "CD4" ) & neg( "CD8" )
    cd8 <- L1 == "T cells" & pos( "CD8" ) & neg( "CD4" )
    L2[ cd4 ] <- paste( "CD4", memory[ cd4 ] )
    L2[ cd8 ] <- paste( "CD8", memory[ cd8 ] )
    L2[ cd4 & pos( "CD25" ) & neg( "CD127" ) ] <- "CD4 Treg"
    b <- L1 == "B cells"
    cd38.high <- rep( FALSE, n )
    if ( sum( b ) > 1L ) cd38.high[ b ] <- z[ b, "CD38" ] > two.group.cut( z[ b, "CD38" ] )
    L2[ b & pos( "CD27" ) ] <- "B CD27+"
    L2[ b & pos( "CD27" ) & pos( "CD38" ) & cd38.high ] <- "B plasmablasts"
    L2[ L1 == "Granulocytes" ] <- ifelse( pos( "CD16" ), "Neutrophils", "Eosinophils" )[ L1 == "Granulocytes" ]
    L2[ L1 == "NK cells" ] <- ifelse( pos( "CD16" ), "NK CD56dim", "NK CD56bright" )[ L1 == "NK cells" ]
    L2[ L1 == "DCs" & pos( "CD11c" ) & neg( "CD123" ) ] <- "cDC"
    L2[ L1 == "DCs" & pos( "CD123" ) & neg( "CD11c" ) ] <- "pDC"
    same <- L1 %in% c( "Monocytes", "ILCs", "HSCs" )
    L2[ same ] <- L1[ same ]

    # Activation states: the label is the parent, or "B", followed by the marker.
    marker.only <- vapply( states$label, function( label ) {
        if ( label == "B CD27+ CD21hi" ) return( pos( "CD27" ) & pos( "CD21" ) )
        pos( sub( "[+]$", "", sub( "^(B|CD[48] [A-Za-z]+) ", "", label ) ) )
    }, logical( n ) )
    marker.only <- matrix( marker.only, n )
    in.parent <- matrix( vapply( seq_len( nrow( states ) ), function( i )
        ( if ( states$parent.level[ i ] == "L1" ) L1 else L2 ) == states$parent[ i ], logical( n ) ), n )
    list( L1 = L1, L2 = L2, states = marker.only & in.parent, states.marker = marker.only )
}


# ---- Simulated changes --------------------------------------------------------------

#' Mean logit share per donor: `n` samples x features, `N` events per sample.
donor.logit <- function( n, N, donor ) {
    y <- stats::qlogis( ( n + 0.5 ) / ( N + 1 ) )
    rowsum( y, donor ) / as.numeric( table( donor ) )
}

#' t tests with pooled variance of each column of Y (donors x features) between the
#' donors with half == 1 and the others: p, and whether the first are higher.
half.tests <- function( Y, half ) {
    a <- Y[ half == 1, , drop = FALSE ]; b <- Y[ half != 1, , drop = FALSE ]
    df <- nrow( a ) + nrow( b ) - 2
    ma <- colMeans( a ); mb <- colMeans( b )
    s2 <- ( colSums( sweep( a, 2L, ma )^2 ) + colSums( sweep( b, 2L, mb )^2 ) ) / df
    t <- ( ma - mb ) / sqrt( s2 * ( 1 / nrow( a ) + 1 / nrow( b ) ) )
    list( p = 2 * stats::pt( -abs( t ), df ), up = ma > mb )
}

#' Random halves of `n` donors (donors x draws, 1 for the changed half); the same for
#' every method.
random.halves <- function( n, draws ) {
    set.seed( 1L )
    replicate( draws, sample( rep( 1:0, length.out = n ) ) )
}

#' lapply over result files in parallel R sessions, each with the scoring cells in `d`
#' (without the states of the reviewed model) and the cuts of version B in `cell.cuts`.  `FUN` may use these, `cfg` and the
#' objects named in `export`.
over.clusterings <- function( files, FUN, cfg, export = character( 0 ), env = parent.frame() ) {
    workers <- min( cfg$naming.workers, length( files ) )
    cl <- parallel::makeCluster( workers )
    on.exit( parallel::stopCluster( cl ) )
    parallel::clusterExport( cl, "cfg", envir = environment() )
    parallel::clusterEvalQ( cl, {
        source( file.path( cfg$compare.dir, "compare_functions.R" ) )
        source( file.path( cfg$compare.dir, "naming_functions.R" ) )
        library( data.table ); setDTthreads( 1L )
        d <- naming.data( cfg ); d$own.states <- NULL; gc(); cell.cuts <- single.cell.cuts( d )
        NULL
    } )
    if ( length( export ) ) parallel::clusterExport( cl, export, envir = env )
    environment( FUN ) <- globalenv()
    parallel::parLapplyLB( cl, files, FUN, chunk.size = 1L )
}
