# 04b_knn_consistency.R
#
# Where AutoGating and FlowJo label the same scoring events differently,
# which gating's populations do the events belong to?  Measured in the
# marker space the clusterings use (cfg$cluster.markers), at levels L1 and
# L2.  Cells outside the FlowJo anchor are not scored.
#
# 1. Neighbourhood consistency of each labelling (FlowJo, AutoGating, and the
#    clusterings shown in the figures, oracle-annotated against FlowJo as in
#    04_score.R).  The neighbours are those found by 03_phenograph.R
#    (phenograph_knn.rds); each cell takes its cfg$knn.k nearest, and cells
#    outside the anchor count as "Outside anchor".
#      same        share of the cell's neighbours carrying its own label;
#      discordant  at least cfg$knn.discordant of them carry one other label.
#    This measures how ragged a labelling's boundaries are; a gate that
#    cleanly cuts an island in two scores as consistent.
#
# 2. Islands.  Each disagreement group (FlowJo label f, AutoGating label a,
#    at least cfg$island.min.cells cells) is compared with two populations:
#    FlowJo's population a ("FlowJo side": the cells FlowJo leaves out of a)
#    and AutoGating's population f ("AutoGating side").
#      dip test    the group and the population (at most cfg$island.max.cells
#                  of each, equal numbers) projected on the line between their
#                  medians; Hartigan's dip test (diptest), BH across groups
#                  per level and side.  No density gap (adjusted p at or above
#                  0.05): the group lies in the population's island.
#      distance    each group cell's distance to the nearest cell of the
#                  population (at most cfg$island.ref.max cells of it, RANN),
#                  divided by the group's median distance to a nearest
#                  neighbour of any label (stored neighbours).  Small (a few
#                  neighbour spacings): no gap between the group and the
#                  population; large: a gap.  Descriptive; the dip test gives
#                  the verdict.
#    A group in FlowJo's island a and not in AutoGating's island f is left
#    behind by FlowJo; the reverse, by AutoGating.  In both: a continuum the
#    two gatings cut in different places.  In neither: a population of its
#    own.  Populations with fewer than cfg$island.min.cells cells are
#    untestable.
#
# Bias: the full marker space favours clustering, whose clusters are drawn in
# it.
#
# Writes in cfg$out.dir:
#   knn_consistency.csv   labelling, level, population, cells, mean same,
#                         discordant share (population "All": every scored
#                         cell);
#   knn_islands.csv       level, FlowJo label, AutoGating label, cells; for
#                         each side (fj.*: FlowJo's population of the
#                         AutoGating label; ag.*: AutoGating's population of
#                         the FlowJo label): population cells, dip statistic,
#                         p, adjusted p, same island, median and quartiles of
#                         the distance ratio; verdict.
#
# Run in R from the scripts folder after 01b, 02, 03 and 04:
#   source( "04b_knn_consistency.R" )

source( "compare_config.R" )
for ( pkg in c( "diptest", "RANN" ) )
    if ( !requireNamespace( pkg, quietly = TRUE ) ) stop( sprintf( "04b_knn_consistency.R needs the package %s.", pkg ) )

samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )$sample
score.set <- read.score.set( cfg, samples )
if ( !( "flowjo.L1" %in% names( score.set$labels ) ) )
    stop( "04b_knn_consistency.R needs the FlowJo labels of 01b_relabel_events.R." )

knn <- readRDS( file.path( cfg$out.dir, "phenograph_knn.rds" ) )
if ( knn$n != nrow( score.set$expr ) || knn$k < cfg$knn.k )
    stop( sprintf( "phenograph_knn.rds holds %d events and k = %d; needed %d events and k >= %d.",
                   knn$n, knn$k, nrow( score.set$expr ), cfg$knn.k ) )
nb <- knn$idx[ , seq_len( cfg$knn.k ), drop = FALSE ]
rm( knn )

scored <- score.set$labels$flowjo.L1 != outside.label

# Neighbours of every cell carrying each label: cells x labels.
neighbour.counts <- function( lab ) {
    f <- factor( lab )
    code <- matrix( as.integer( f )[ nb ], nrow( nb ) )
    cnt <- vapply( seq_along( levels( f ) ), function( j ) rowSums( code == j ), numeric( nrow( nb ) ) )
    colnames( cnt ) <- levels( f )
    cnt
}

# Share of each cell's neighbours carrying the given labels (0 for a label no
# neighbour carries).
share.of <- function( cnt, labels ) {
    j <- match( labels, colnames( cnt ) )
    out <- numeric( length( labels ) )
    ok <- !is.na( j )
    out[ ok ] <- cnt[ cbind( which( ok ), j[ ok ] ) ] / cfg$knn.k
    out
}

consistency <- function( name, lv, lab ) {
    cnt <- neighbour.counts( lab )
    same <- share.of( cnt, lab )
    cnt[ cbind( seq_along( lab ), match( lab, colnames( cnt ) ) ) ] <- 0
    discordant <- cnt[ cbind( seq_along( lab ), max.col( cnt, ties.method = "first" ) ) ] / cfg$knn.k >=
        cfg$knn.discordant
    d <- data.frame( population = lab, same = same, discordant = discordant )[ scored, ]
    pops <- c( "All", sort( unique( d$population ) ) )
    do.call( rbind, lapply( pops, function( p ) {
        s <- if ( p == "All" ) d else d[ d$population == p, ]
        data.frame( labelling = name, level = lv, population = p, cells = nrow( s ),
                    same = mean( s$same ), discordant = mean( s$discordant ), stringsAsFactors = FALSE )
    } ) )
}

fs <- readRDS( file.path( cfg$out.dir, "flowsom", sprintf( "grid%d_seed%d.rds",
                          cfg$figure.flowsom$grid, cfg$figure.flowsom$seed ) ) )
pg <- readRDS( file.path( cfg$out.dir, "phenograph", sprintf( "k%d_seed%d.rds",
                          cfg$figure.phenograph$k, cfg$figure.phenograph$seed ) ) )
fs.clusters <- fs$meta[[ as.character( cfg$figure.flowsom$k ) ]][ fs$nodes ]
fs.name <- sprintf( "FlowSOM grid %d k %d", cfg$figure.flowsom$grid, cfg$figure.flowsom$k )
pg.name <- sprintf( "PhenoGraph k %d", cfg$figure.phenograph$k )
rm( fs )

with.anchor <- function( lab ) { lab[ !scored ] <- outside.label; lab }
oracle.all <- function( clusters, ref ) {
    lab <- rep( outside.label, length( ref ) )
    lab[ scored ] <- oracle.labels( clusters[ scored ], ref[ scored ] )
    lab
}

# Dip test and distance ratio of a disagreement group (row indices g)
# against a population (row indices pop); columns prefixed by side.
x <- score.set$expr[ , cfg$cluster.markers, drop = FALSE ]
island.test <- function( g, pop, side ) {
    out <- data.frame( pop.cells = length( pop ), dip = NA_real_, p = NA_real_,
                       ratio.q1 = NA_real_, ratio.median = NA_real_, ratio.q3 = NA_real_ )
    if ( length( pop ) >= cfg$island.min.cells ) {
        set.seed( cfg$seed )
        n <- min( length( g ), length( pop ), cfg$island.max.cells )
        gs <- g[ sample.int( length( g ), n ) ]
        ps <- pop[ sample.int( length( pop ), n ) ]
        mg <- apply( x[ gs, , drop = FALSE ], 2L, stats::median )
        mp <- apply( x[ ps, , drop = FALSE ], 2L, stats::median )
        axis <- mg - mp
        if ( sum( axis^2 ) > 0 ) {
            proj <- x[ c( gs, ps ), , drop = FALSE ] %*% ( axis / sqrt( sum( axis^2 ) ) )
            d <- diptest::dip.test( as.numeric( proj ) )
            out$dip <- unname( d$statistic )
            out$p <- d$p.value
        }
        ref <- if ( length( pop ) > cfg$island.ref.max ) pop[ sample.int( length( pop ), cfg$island.ref.max ) ] else pop
        to.pop <- RANN::nn2( x[ ref, , drop = FALSE ], x[ g, , drop = FALSE ], k = 1L )$nn.dists[ , 1L ]
        own <- sqrt( rowSums( ( x[ g, , drop = FALSE ] - x[ nb[ g, 1L ], , drop = FALSE ] )^2 ) )
        q <- stats::quantile( to.pop / stats::median( own ), c( 0.25, 0.5, 0.75 ), names = FALSE )
        out$ratio.q1 <- q[ 1L ]; out$ratio.median <- q[ 2L ]; out$ratio.q3 <- q[ 3L ]
    }
    names( out ) <- paste( side, names( out ), sep = "." )
    out
}

results <- list()
islands <- list()
for ( lv in c( "L1", "L2" ) ) {
    fj <- score.set$labels[[ paste0( "flowjo.", lv ) ]]
    ag <- with.anchor( score.set$labels[[ paste0( "autogating.", lv ) ]] )
    results[[ paste( lv, "FlowJo" ) ]]     <- consistency( "FlowJo", lv, fj )
    results[[ paste( lv, "AutoGating" ) ]] <- consistency( "AutoGating", lv, ag )
    results[[ paste( lv, "FlowSOM" ) ]]    <- consistency( fs.name, lv, oracle.all( fs.clusters, fj ) )
    results[[ paste( lv, "PhenoGraph" ) ]] <- consistency( pg.name, lv, oracle.all( pg$clusters, fj ) )

    dis <- scored & fj != ag
    groups <- split( which( dis ), paste( fj[ dis ], ag[ dis ], sep = "\r" ) )
    groups <- groups[ lengths( groups ) >= cfg$island.min.cells ]
    rows <- lapply( groups, function( g ) {
        f <- fj[ g[ 1L ] ]; a <- ag[ g[ 1L ] ]
        cbind( data.frame( level = lv, flowjo = f, autogating = a, cells = length( g ), stringsAsFactors = FALSE ),
               island.test( g, which( scored & fj == a ), "fj" ),
               island.test( g, which( scored & ag == f ), "ag" ) )
    } )
    tab <- do.call( rbind, rows )
    for ( side in c( "fj", "ag" ) ) {
        p <- tab[[ paste0( side, ".p" ) ]]
        tab[[ paste0( side, ".p.adj" ) ]] <- stats::p.adjust( p, "BH" )
        tab[[ paste0( side, ".same.island" ) ]] <- tab[[ paste0( side, ".p.adj" ) ]] >= 0.05
    }
    tab$verdict <- with( tab, ifelse( is.na( fj.same.island ) | is.na( ag.same.island ), "untestable",
        ifelse( fj.same.island & !ag.same.island, "left behind by FlowJo",
        ifelse( !fj.same.island & ag.same.island, "left behind by AutoGating",
        ifelse( fj.same.island & ag.same.island, "continuum", "distinct" ) ) ) ) )
    islands[[ lv ]] <- tab[ order( -tab$cells ), ]
    message( sprintf( "%s: %d of %d scored cells labelled differently, %d in %d groups of at least %d; cells by verdict: %s",
                      lv, sum( dis ), sum( scored ), sum( tab$cells ), nrow( tab ), cfg$island.min.cells,
                      paste( names( v <- tapply( tab$cells, tab$verdict, sum ) ), v, sep = " ", collapse = ", " ) ) )
}

consistency.tab <- do.call( rbind, results )
rownames( consistency.tab ) <- NULL
utils::write.csv( consistency.tab, file.path( cfg$out.dir, "knn_consistency.csv" ), row.names = FALSE )
islands.tab <- do.call( rbind, islands )
rownames( islands.tab ) <- NULL
utils::write.csv( islands.tab, file.path( cfg$out.dir, "knn_islands.csv" ), row.names = FALSE )
message( "Wrote knn_consistency.csv and knn_islands.csv." )
