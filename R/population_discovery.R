# population_discovery.R
#
# Explores cells that the gates leave without a name.
#
# A basic lineage with no gated subset (the starting populations marked in
# cell_type_database.csv) and the cells that are neither T nor B cells and in
# no named population are divided by every marker that was not used to reach
# them.  The marker with the clearest two groups of cells comes first, each half
# is tested again, and a group is named by its markers: CX3CR1+ CD39-.
#
# It is exploratory.  A group is a statement about markers, not a cell type: a
# cell type without a marker of two separate peaks is not found, and a real one
# can be divided.
#
# How a population is divided
#
#   1. A marker divides a sample when its density has a valley at most
#      ag.discovery$valley times as high as the smaller peak, the two sides are at least
#      ag.discovery$apart apart (Ashman's D of two normal components), and
#      either Hartigan's dip test or a binomial test of the cells in the valley
#      against those on the smaller peak is significant.  The second test finds
#      small groups, which hardly change the dip statistic.
#   2. It is accepted when it divides more than half of the samples, in at
#      least ag.discovery$steady of ag.discovery$repeats random halves of the
#      cells, so that close calls do not depend on chance.
#   3. Of the accepted markers the one with the highest mean dip statistic
#      divides the cells, at the median of the samples' valleys.  Both halves
#      are tested again, to ag.discovery$max.depth markers.
#
# One cut per marker and the vote of the samples are taken from FAUST (Greene et al. 2021,
# Patterns 2, 100372).
#
# Groups of samples, such as genotypes or treatments, are explored one by one,
# because a split can exist in one and not in the other.  The groups of cells
# found in any of them are then counted in every sample with the same cuts.
# When each batch has its own gates, each batch also has its own cuts.
#
# run.autogating() writes the cells of the starting populations of each sample
# to <statistics.dir>/discovery_events, at most ag.discovery$max.kept of each,
# so that they can be explored again with other groups without reading the FCS
# files.


discovery.folder <- "discovery_events"

# level         significance level of the dip test
# level.small   the same of the binomial test
# valley        highest valley, as a share of the smaller peak
# apart         smallest distance of the two sides (Ashman's D)
# min.share     smallest share of cells on one side
# min.side      fewest cells of a sample on one side
# min.sample    fewest cells of a sample that is tested
# min.cells     fewest cells of a population that is divided
# max.depth     most markers in a name
# max.events    most cells of a sample that are tested at once
# repeats       random halves of the cells
# steady        smallest share of them that have to accept a split
# smooth        bandwidth, as a share of the normal reference rule
# max.kept      most cells kept of a population and sample
ag.discovery <- list(
    level       = 0.01,
    level.small = 0.001,
    valley      = 0.8,
    apart       = 2.5,
    min.share   = 0.02,
    min.side    = 20L,
    min.sample  = 200L,
    min.cells   = 500L,
    max.depth   = 3L,
    max.events  = 10000L,
    repeats     = 10L,
    steady      = 0.8,
    smooth      = 0.5,
    max.kept    = 50000L
)


# ---- Dividing a population ----

#' Fewer cells in the valley than on the smaller peak
#'
#' @title Valley Test
#'
#' @param x Values.
#' @param valley,peak Positions compared.
#' @param width Half width of the windows around them.
#'
#' @return One-sided p-value of a binomial test.
#'
#' @keywords internal
valley.test <- function( x, valley, peak, width ) {
    n <- c( sum( abs( x - valley ) < width ), sum( abs( x - peak ) < width ) )
    if ( sum( n ) == 0L ) 1 else stats::pbinom( n[ 1L ], sum( n ), 0.5 )
}


#' Distance of the two components on the sides of a cut
#'
#' @title Component Distance
#'
#' @param x Values.
#' @param cut Cut that the two normal components start from.
#' @param steps Steps of the expectation maximisation, on a histogram.
#'
#' @return Ashman's D; 0 when one component vanishes.
#'
#' @keywords internal
component.distance <- function( x, cut, steps = 60L ) {
    b <- graphics::hist( x, breaks = 200L, plot = FALSE )
    v <- b$mids
    n <- b$counts
    component <- function( w ) {
        s <- sum( w )
        m <- sum( w * v ) / s
        c( s, m, sqrt( max( sum( w * ( v - m )^2 ) / s, 1e-8 ) ) )
    }
    low <- component( n * ( v <= cut ) )
    high <- component( n * ( v > cut ) )
    for ( i in seq_len( steps ) ) {
        a <- low[ 1L ] * stats::dnorm( v, low[ 2L ], low[ 3L ] )
        h <- high[ 1L ] * stats::dnorm( v, high[ 2L ], high[ 3L ] )
        r <- h / pmax( a + h, 1e-300 )
        if ( sum( n * r ) < 1 || sum( n * ( 1 - r ) ) < 1 ) return( 0 )
        low <- component( n * ( 1 - r ) )
        high <- component( n * r )
    }
    abs( high[ 2L ] - low[ 2L ] ) / sqrt( ( low[ 3L ]^2 + high[ 3L ]^2 ) / 2 )
}


#' Whether a marker divides the cells of one sample
#'
#' @title Divide Sample
#'
#' @param x Values of the marker on the display scale.
#'
#' @return Named numeric vector: ok (1 or 0), cut, dip (statistic) and apart
#'   (Ashman's D, of an accepted cut); all \code{NA} for a sample with too few cells.
#'
#' @keywords internal
divide.sample <- function( x ) {
    x <- x[ is.finite( x ) ]
    none <- c( ok = 0, cut = NA, dip = 0, apart = NA )
    if ( length( x ) < ag.discovery$min.sample ) return( none * NA )
    if ( length( x ) > ag.discovery$max.events )
        x <- x[ unique( round( seq( 1, length( x ), length.out = ag.discovery$max.events ) ) ) ]
    test <- suppressMessages( diptest::dip.test( x ) )
    none[ "dip" ] <- unname( test$statistic )
    d <- stats::density( x, bw = stats::bw.nrd0( x ) * ag.discovery$smooth, n = 512L )
    y <- d$y
    low <- which( diff( sign( diff( y ) ) ) > 0 ) + 1L
    share <- vapply( low, function( i ) mean( x > d$x[ i ] ), numeric( 1 ) )
    small <- pmin( share, 1 - share )
    low <- low[ small >= ag.discovery$min.share & small * length( x ) >= ag.discovery$min.side ]
    if ( length( low ) == 0L ) return( none )
    peak <- vapply( low, function( i ) min( max( y[ seq_len( i ) ] ), max( y[ i:length( y ) ] ) ), numeric( 1 ) )
    clear <- y[ low ] <= ag.discovery$valley * peak
    if ( !any( clear ) ) return( none )
    i <- low[ which.max( ifelse( clear, peak - y[ low ], -Inf ) ) ]
    cut <- d$x[ i ]
    left <- which.max( y[ seq_len( i ) ] )
    right <- i - 1L + which.max( y[ i:length( y ) ] )
    if ( test$p.value >= ag.discovery$level &&
         valley.test( x, cut, d$x[ if ( y[ left ] < y[ right ] ) left else right ], d$bw ) >= ag.discovery$level.small ) return( none )
    apart <- component.distance( x, cut )
    if ( apart < ag.discovery$apart ) return( none )
    c( ok = 1, cut = cut, dip = none[[ "dip" ]], apart = apart )
}


#' Compare the markers that could divide a population
#'
#' @title Compare Split Markers
#'
#' @param X Matrix of cells by markers.
#' @param i Rows of the population.
#' @param sample Sample of each row of \code{X}.
#' @param markers Markers compared.
#' @param batch Batch of each sample, named by sample.
#'
#' @return List with table (one row per marker: splits, samples, tested, dip,
#'   apart) and cuts (markers by batches: median of the samples' valleys, that of
#'   all batches where a batch has none).
#'
#' @keywords internal
compare.split.markers <- function( X, i, sample, markers, batch ) {
    by.sample <- split( i, sample[ i ], drop = TRUE )
    batches <- unique( unname( batch ) )
    own <- batch[ names( by.sample ) ]
    rows <- lapply( markers, function( m ) {
        r <- vapply( by.sample, function( k ) divide.sample( X[ k, m ] ), numeric( 4 ) )
        tested <- !is.na( r[ "ok", ] )
        yes <- which( r[ "ok", ] == 1 )
        middle <- function( key, k = yes ) if ( length( k ) ) stats::median( r[ key, k ] ) else NA_real_
        cuts <- vapply( batches, function( b ) middle( "cut", yes[ own[ yes ] == b ] ), numeric( 1 ) )
        cuts[ is.na( cuts ) ] <- middle( "cut" )
        list( table = data.frame( marker = m, samples = length( yes ), tested = sum( tested ), dip = mean( r[ "dip", tested ] ), apart = middle( "apart" ),
                                  splits = any( tested ) && length( yes ) > sum( tested ) / 2 && length( yes ) >= min( 2L, sum( tested ) ) ),
              cuts = cuts )
    } )
    list( table = do.call( rbind, lapply( rows, `[[`, "table" ) ),
          cuts = matrix( unlist( lapply( rows, `[[`, "cuts" ) ), length( markers ), byrow = TRUE, dimnames = list( markers, batches ) ) )
}


#' Compare the markers on random halves of the cells
#'
#' @title Steady Split Markers
#'
#' @inheritParams compare.split.markers
#'
#' @return As \code{\link{compare.split.markers}}, best marker first, with
#'   support, the share of the halves that accept the split.
#'
#' @keywords internal
steady.split.markers <- function( X, i, sample, markers, batch ) {
    half <- function( j ) if ( length( j ) > 2L * ag.discovery$min.sample ) j[ sample.int( length( j ), length( j ) %/% 2L ) ] else j
    runs <- lapply( seq_len( ag.discovery$repeats ), function( k )
        compare.split.markers( X, unlist( lapply( split( i, sample[ i ], drop = TRUE ), half ), use.names = FALSE ), sample, markers, batch ) )
    values <- function( key ) matrix( vapply( runs, function( r ) as.numeric( r$table[[ key ]] ), numeric( length( markers ) ) ), length( markers ) )
    middle <- function( v ) apply( v, 1L, stats::median, na.rm = TRUE )
    support <- rowMeans( values( "splits" ) )
    table <- data.frame( marker = markers, splits = support >= ag.discovery$steady, support = support, samples = middle( values( "samples" ) ),
                         tested = middle( values( "tested" ) ), dip = rowMeans( values( "dip" ) ), apart = middle( values( "apart" ) ) )
    one <- runs[[ 1L ]]$cuts
    cuts <- apply( array( unlist( lapply( runs, `[[`, "cuts" ) ), c( dim( one ), length( runs ) ), c( dimnames( one ), list( NULL ) ) ), 1:2, stats::median, na.rm = TRUE )
    best <- order( -table$splits, -table$dip )
    list( table = table[ best, ], cuts = cuts[ best, , drop = FALSE ] )
}


#' Tree of the splits of a population
#'
#' @title Split Tree
#'
#' @inheritParams compare.split.markers
#' @param depth,signs Number of splits above and the markers with their signs.
#'
#' @return Node: signs, depth, n, and for a divided one marker, cut (by batch), test (row of
#'   the table) and children ("+" and "-"); the first node also has table.
#'
#' @keywords internal
population.tree <- function( X, i, sample, markers, batch, depth = 0L, signs = character( 0 ) ) {
    node <- list( signs = signs, depth = depth, n = length( i ) )
    if ( depth >= ag.discovery$max.depth || length( i ) < ag.discovery$min.cells || length( markers ) == 0L ) return( node )
    found <- steady.split.markers( X, i, sample, markers, batch )
    if ( depth == 0L ) node$table <- found$table
    if ( !found$table$splits[ 1L ] ) return( node )
    m <- found$table$marker[ 1L ]
    cut <- stats::setNames( found$cuts[ 1L, ], colnames( found$cuts ) )
    above <- X[ i, m ] > cut[ batch[ sample[ i ] ] ]
    node[ c( "marker", "cut", "test" ) ] <- list( m, cut, found$table[ 1L, ] )
    node$children <- lapply( c( `+` = "+", `-` = "-" ), function( s )
        population.tree( X, i[ above == ( s == "+" ) ], sample, setdiff( markers, m ), batch, depth + 1L, c( signs, paste0( m, s ) ) ) )
    node
}


#' Every node of a split tree
#' @title Tree Nodes
#' @param node Result of \code{\link{population.tree}}.
#' @return List of nodes, each one before those below it.
#' @keywords internal
tree.nodes <- function( node ) c( list( node ), unlist( lapply( unname( node$children ), tree.nodes ), recursive = FALSE ) )


# ---- Where it starts ----

#' Starting populations of a model
#'
#' @title Discovery Starts
#'
#' @param model Gating model.
#' @param channels Marker channels of the data.
#' @param panel Optional panel, to recognise a viability dye.
#' @param wanted Population keys, names or cell types to start from instead;
#'   none takes the basic lineages without gated subsets and the left-over cells.
#'
#' @return Named list with one entry per start: key, markers (to test), and
#'   for the left-over cells without (keys of the named populations taken
#'   out) and cd11b (channel that divides them first) where CD11b is stained.
#'   Attribute \code{t.cells}: key of the T cells, for the CD11b cut.
#'
#' @keywords internal
discovery.starts <- function( model, channels, panel = NULL, wanted = character( 0 ) ) {
    species <- model$metadata$species %||% "human"
    db <- gating.database( species )
    by.name <- gates.by.name( model$gate.definitions )
    keys <- population.keys( model$gate.definitions )
    types <- population.cell.types( model$gate.definitions, table = db[ "cell_type" ], species = species )
    role <- stats::setNames( db[ types, "discovery" ], names( types ) )
    line <- lapply( stats::setNames( nm = keys ), function( k ) unique( vapply( population.conditions( k, by.name ), function( cond )
        population.key( cond$gate, cond$population ), character( 1 ) ) ) )
    antigen <- vapply( channels, function( ch ) as.character( model$channel.map[[ ch ]] %||% ch ), character( 1 ) )
    testable <- channels[ !( plain.marker( antigen ) %in% plain.marker( c( "CD45", "Dump" ) ) | channels %in% viability.channels( channels, panel ) ) ]
    markers <- function( key ) setdiff( testable, unlist( lapply( line[[ key ]], function( k )
        gate.channels( effective.gate.def( by.name[[ parse.population.key( k, by.name )[ 1L ] ]], by.name ) ) ) ) )
    label <- function( key ) population.names( key )
    start <- function( key ) list( key = key, markers = markers( key ) )
    t.cells <- names( types )[ types == "T cell" ]

    if ( length( wanted ) ) {
        hit <- lapply( wanted, function( w ) c( keys[ keys == w ], keys[ label( keys ) == w ], names( types )[ types == w ] )[ 1L ] )
        missing <- wanted[ is.na( hit ) ]
        if ( length( missing ) ) stop( sprintf( "No population to explore: %s.", paste( missing, collapse = ", " ) ), call. = FALSE )
        out <- lapply( unique( unlist( hit ) ), start )
    } else {
        divided <- unique( unlist( lapply( names( types ), function( k ) line[[ k ]][ -1L ] ) ) )
        out <- lapply( setdiff( names( role )[ role == "lineage" ], divided ), start )
    }
    names( out ) <- make.unique( vapply( out, function( s ) label( s$key ), character( 1 ) ) )
    root <- if ( length( wanted ) == 0L ) names( role )[ role == "left over" ]
    if ( length( root ) ) {
        rest <- start( root[ 1L ] )
        rest$without <- names( types )[ role == "lineage" | !( types %in% c( gating.only( species ), ag.clean.up ) ) ]
        rest$without <- Filter( function( k ) root[ 1L ] %in% line[[ k ]], rest$without )
        cd11b <- rest$markers[ plain.marker( antigen[ match( rest$markers, channels ) ] ) == "CD11B" ]
        if ( length( cd11b ) && length( t.cells ) ) {
            rest$cd11b <- cd11b[ 1L ]
            rest$markers <- setdiff( rest$markers, cd11b )
        }
        out[[ paste( "Left-over", label( root[ 1L ] ) ) ]] <- rest
    }
    out <- Filter( function( s ) length( s$markers ) > 0L, out )
    attr( out, "t.cells" ) <- if ( length( t.cells ) ) t.cells[ 1L ]
    out
}


#' Cells of the starting populations of one sample
#'
#' @title Discovery Record
#'
#' @param starts Result of \code{\link{discovery.starts}}.
#' @param gate.defs List of gate definitions.
#' @param result Gating result of the sample.
#' @param data Event matrix of the sample.
#' @param viability Viability channels.
#' @param seed Seed of the subsample.
#'
#' @return List with starts (name to n, the number of cells, and events, a
#'   matrix in millionths of the display scale) and cd11b (99th percentile of
#'   CD11b on the T cells).
#'
#' @keywords internal
discovery.record <- function( starts, gate.defs, result, data, viability = character( 0 ), seed = 0L ) {
    by.name <- gates.by.name( gate.defs )
    events <- function( keys ) unique( unlist( lapply( keys, key.events, result = result, by.name = by.name ), use.names = FALSE ) )
    kept <- lapply( starts, function( s ) {
        rows <- setdiff( events( s$key ), events( s$without ) )
        n <- length( rows )
        if ( n > ag.discovery$max.kept )
            rows <- rows[ sort( seeded.call( seed, function() sample.int( n, ag.discovery$max.kept ) ) ) ]
        channels <- intersect( c( s$markers, s$cd11b, "FSC-A", "FSC-H", viability ), colnames( data ) )
        x <- round( pmin( pmax( data[ rows, channels, drop = FALSE ], -2000 ), 2000 ) * 1e6 )
        storage.mode( x ) <- "integer"
        rownames( x ) <- NULL
        list( n = n, events = x )
    } )
    cd11b <- unlist( lapply( starts, `[[`, "cd11b" ) )
    t.cells <- if ( length( cd11b ) ) key.events( result, attr( starts, "t.cells" ), by.name )
    list( starts = kept, cd11b = if ( length( t.cells ) >= 100L ) stats::quantile( data[ t.cells, cd11b[[ 1L ]] ], 0.99, names = FALSE ) )
}


# ---- The exploration ----

#' Explore the cells that the gates leave without a name
#'
#' @title Discover Populations
#'
#' @description
#' Divides basic lineages without gated subsets, and the cells in no named
#' population, by the markers that show two separate groups of cells.  Each
#' group is named by its markers, for example \code{"CX3CR1+ CD39-"}.  It is
#' exploratory and off by default: switch it on with
#' \code{get.autogating.param( ..., discovery = TRUE )}, and
#' \code{\link{run.autogating}} does it after gating.  Call this function to explore
#' the same run again with other groups of samples.
#'
#' @details
#' A marker divides a population when its density has a clear valley between two
#' peaks in more than half of the samples.  The clearest one comes first, and
#' each half is tested again on the remaining markers, up to three.  The
#' markers that led to the population are not used again.
#'
#' Give \code{groups} when your samples differ in genotype, treatment or
#' disease.  Each group is then explored by itself, because a population can be
#' separate in one and absent in the other.  Pooling them can hide it.  Every
#' group of cells found in any of them is counted in every sample with the same
#' cuts, so the shares can be compared.
#'
#' A group is not a cell type.
#' \itemize{
#'   \item A cell type is found only when one of your markers shows it as a
#'     separate peak.  A marker that rises gradually is not used.
#'   \item The upper levels are the most dependable ones.  Deeper splits can
#'     divide a cell type, for example by activation.
#'   \item A few percent of other cells in the starting population can change
#'     which marker comes first.
#'   \item Several samples of one tissue are needed.  With one or two, a split cannot be confirmed.
#'   \item Look at the cells of an interesting group in a plot, then gate it.
#' }
#' The column \code{flags} warns when a group holds many doublets or dying cells,
#' or is brighter than the other cells in most markers (autofluorescence).  Large autofluorescent
#' cells such as macrophages can also get these flags.
#'
#' At most 50,000 cells of each population and sample are kept for this.  In larger
#' populations the numbers of cells are estimated from them.
#'
#' @param gating Result of \code{\link{run.autogating}} with \code{ap$discovery}.
#' @param groups Group of each sample, named by sample.  Samples without one
#'   are counted but not explored.  \code{NULL} explores all samples together.
#' @param start Names of the starting populations (\code{gating$discovery$starts}),
#'   by default all.
#' @param dir Statistics directory of the run, when it was moved.
#' @param seed Seed of the random halves.
#' @param worker.n Number of processes.
#'
#' @return List with
#'   \describe{
#'     \item{\code{table}}{Cells of each group in each sample, with the columns of
#'       \code{\link{population.table}}; shares are of the starting population.}
#'     \item{\code{populations}}{One row per group: start, population, level (number of
#'       markers), above (the group it is a part of), found.in (groups of samples in which it was found), final (not
#'       divided further in one of them) and flags.}
#'     \item{\code{splits}}{One row per accepted split and group of samples: marker, samples
#'       (number with a clear valley), tested, support (share of ten random halves of
#'       the cells that accept it), dip, apart, and follows, a marker
#'       that it correlates with so strongly that spillover is possible.}
#'     \item{\code{tested}}{The same for every marker on the whole starting
#'       population, accepted or not.}
#'     \item{\code{cuts}}{Cut of each marker on the display scale, by start and batch.}
#'     \item{\code{starts}}{Starting populations explored.}
#'     \item{\code{groups}, \code{files}, \code{dir}, \code{batch}}{What was explored.}
#'   }
#'
#' @examples
#' \dontrun{
#' ap     <- get.autogating.param( "aurora", ..., discovery = TRUE, discovery.condition = "Group" )
#' gating <- run.autogating( fcs.setup, model, ap )
#' gating$discovery$splits
#' gating$discovery$populations
#' discovery.split.figure( gating, "CD4 Tconv" )
#' discovery.figure( gating, groups, "CD4 Tconv" )
#' }
#'
#' @seealso \code{\link{discovery.figure}}, \code{\link{discovery.split.figure}},
#'   \code{\link{discovery.statistics}}
#'
#' @export
discover.populations <- function( gating, groups = NULL, start = NULL, dir = NULL, seed = 0L, worker.n = 1L ) {
    d <- gating$discovery
    if ( is.null( d$files ) )
        stop( "The run kept no cells to explore: run it with discovery = TRUE in get.autogating.param().", call. = FALSE )
    samples <- names( d$files )
    groups <- if ( is.null( groups ) ) stats::setNames( rep( "all samples", length( samples ) ), samples ) else {
        g <- stats::setNames( as.character( groups ), names( groups ) )[ samples ]
        stats::setNames( ifelse( is.na( g ) | !nzchar( trimws( g ) ), NA_character_, trimws( g ) ), samples )
    }
    if ( all( is.na( groups ) ) ) stop( "No sample of this run has a group.", call. = FALSE )
    batch <- if ( is.null( d$batch ) ) stats::setNames( rep( "all", length( samples ) ), samples ) else d$batch[ samples ]
    folder <- file.path( dir %||% d$dir, discovery.folder )
    records <- lapply( d$files, function( f ) readRDS( file.path( folder, f ) ) )
    cells <- discovery.cells( records, d$recorded, batch )
    unknown <- setdiff( start, names( cells ) )
    if ( length( unknown ) ) stop( sprintf( "Not explored in this run: %s.", paste( unknown, collapse = ", " ) ), call. = FALSE )
    if ( !is.null( start ) ) cells <- cells[ start ]

    jobs <- expand.grid( group = unique( groups[ !is.na( groups ) ] ), start = names( cells ), stringsAsFactors = FALSE )
    explore <- function( j ) {
        x <- cells[[ jobs$start[ j ] ]]
        i <- which( groups[ x$sample ] %in% jobs$group[ j ] )
        if ( length( i ) < ag.discovery$min.cells ) return( NULL )
        seeded.call( seed, function() population.tree( x$X, i, x$sample, x$markers, batch ) )
    }
    each <- lapply
    if ( worker.n > 1L && nrow( jobs ) > 1L ) {
        par <- create.parallel.lapply( list( worker.process.n = worker.n, bird.seed = seed ), exports = character( 0 ), parallel = TRUE,
                                       threads = worker.n, export.env = environment(), allow.mclapply.mac = TRUE )
        if ( !is.null( par$cleanup ) ) on.exit( par$cleanup(), add = TRUE )
        each <- par$lapply
    }
    trees <- each( seq_len( nrow( jobs ) ), explore )
    failed <- vapply( trees, inherits, logical( 1 ), "try-error" )
    if ( any( failed ) ) stop( sprintf( "Exploring %s failed: %s", jobs$start[ failed ][ 1L ], trees[ failed ][[ 1L ]] ), call. = FALSE )

    parts <- lapply( names( cells ), function( s ) {
        own <- jobs$start == s & lengths( trees ) > 0L
        groups.of.cells( s, cells[[ s ]], stats::setNames( trees[ own ], jobs$group[ own ] ), batch )
    } )
    stack <- function( key ) {
        out <- do.call( rbind, lapply( parts, `[[`, key ) )
        if ( !is.null( out ) ) rownames( out ) <- NULL
        out %||% data.frame()
    }
    c( lapply( stats::setNames( nm = c( "table", "populations", "splits", "tested", "cuts" ) ), stack ),
       list( starts = names( cells ), groups = groups ), d[ c( "files", "dir", "recorded" ) ], list( batch = d$batch ) )
}


#' Cells of each starting population, pooled over samples
#'
#' @title Discovery Cells
#'
#' @description
#' The left-over cells are divided at the 99th percentile of CD11b on the T cells (median
#' of the samples of a batch), and each part is explored by itself.
#'
#' @param records Results of \code{\link{discovery.record}}, named by sample.
#' @param recorded Starting populations of the run (\code{\link{discovery.starts}}).
#' @param batch Batch of each sample.
#'
#' @return Named list with X (cells by channels, display scale), sample,
#'   markers, key (the population in the model) and n (cells of each sample).
#'
#' @keywords internal
discovery.cells <- function( records, recorded, batch ) {
    out <- list()
    for ( s in names( recorded ) ) {
        own <- lapply( records, function( r ) r$starts[[ s ]] )
        kept <- vapply( own, function( o ) nrow( o$events ), numeric( 1 ) )
        X <- do.call( rbind, unname( lapply( own, `[[`, "events" ) ) ) / 1e6
        all <- list( X = X, sample = rep( names( own ), kept ), markers = intersect( recorded[[ s ]]$markers, colnames( X ) ),
                     key = recorded[[ s ]]$key, n = vapply( own, `[[`, numeric( 1 ), "n" ) )
        limit <- lapply( split( names( records ), batch[ names( records ) ] ), function( b ) stats::median( unlist( lapply( records[ b ], `[[`, "cd11b" ) ) ) )
        channel <- recorded[[ s ]]$cd11b
        if ( is.null( channel ) || length( unlist( limit ) ) < length( limit ) || anyNA( unlist( limit ) ) ) {
            out[[ s ]] <- all
            next
        }
        above <- X[ , channel ] > unlist( limit )[ batch[ all$sample ] ]
        for ( sign in c( "+", "-" ) ) {
            rows <- which( above == ( sign == "+" ) )
            n <- tabulate( factor( all$sample[ rows ], names( own ) ), length( own ) )
            out[[ paste0( s, " CD11b", sign ) ]] <- utils::modifyList( all, list( X = X[ rows, , drop = FALSE ], sample = all$sample[ rows ],
                n = stats::setNames( round( all$n * n / pmax( kept, 1 ) ), names( own ) ) ) )
        }
    }
    out
}


#' Groups of cells found in one starting population
#'
#' @title Groups of Cells
#'
#' @description
#' Joins the trees of the groups of samples.  The cut of a marker is the mean of
#' its cuts in all of them, weighted by the number of cells over the depth.
#'
#' @param start Name of the starting population.
#' @param x Its entry of \code{\link{discovery.cells}}.
#' @param trees Trees (\code{\link{population.tree}}) named by group of samples.
#' @param batch Batch of each sample.
#'
#' @return List with table, populations, splits, tested and cuts (see
#'   \code{\link{discover.populations}}).
#'
#' @keywords internal
groups.of.cells <- function( start, x, trees, batch ) {
    tested <- do.call( rbind, lapply( names( trees ), function( g ) if ( !is.null( trees[[ g ]]$table ) ) cbind( start = start, group = g, trees[[ g ]]$table ) ) )
    nodes <- unlist( lapply( names( trees ), function( g ) lapply( tree.nodes( trees[[ g ]] ), function( n ) c( n, group = g ) ) ), recursive = FALSE )
    divided <- Filter( function( n ) !is.null( n$marker ), nodes )
    if ( length( divided ) == 0L ) return( list( tested = tested ) )
    used <- vapply( divided, `[[`, character( 1 ), "marker" )
    weight <- vapply( divided, function( n ) n$n / ( n$depth + 1 ), numeric( 1 ) )
    cuts <- do.call( rbind, lapply( unique( used ), function( m )
        colSums( do.call( rbind, lapply( divided[ used == m ], `[[`, "cut" ) ) * weight[ used == m ] ) / sum( weight[ used == m ] ) ) )
    rownames( cuts ) <- unique( used )
    above <- vapply( unique( used ), function( m ) x$X[ , m ] > cuts[ m, match( batch[ x$sample ], colnames( cuts ) ) ], logical( nrow( x$X ) ) )

    name <- function( signs ) paste( signs, collapse = " " )
    found <- Filter( function( n ) length( n$signs ) > 0L, nodes )
    same <- vapply( found, function( n ) name( sort( n$signs ) ), character( 1 ) )
    first <- found[ !duplicated( same ) ]
    first <- first[ order( vapply( first, `[[`, integer( 1 ), "depth" ) ) ]
    present <- intersect( names( x$n ), unique( x$sample ) )
    per.sample <- function( rows ) tabulate( factor( x$sample[ rows ], present ), length( present ) )
    kept <- per.sample( seq_along( x$sample ) )
    groups <- lapply( first, function( n ) {
        own <- found[ same == name( sort( n$signs ) ) ]
        inside <- rep( TRUE, nrow( x$X ) )
        for ( s in n$signs ) inside <- inside & above[ , sub( ".$", "", s ) ] == endsWith( s, "+" )
        rows <- which( inside )
        list( populations = data.frame( start = start, population = name( n$signs ), level = n$depth, above = name( utils::head( n$signs, -1L ) ),
                                        found.in = paste( unique( vapply( own, `[[`, character( 1 ), "group" ) ), collapse = ", " ),
                                        final = any( vapply( own, function( o ) is.null( o$marker ), logical( 1 ) ) ),
                                        flags = discovery.flags( x, rows, sub( ".$", "", n$signs ) ) ),
              table = data.frame( sample = present, key = population.key( start, name( n$signs ) ), gate = start, population = name( n$signs ),
                                  label = paste0( start, ": ", name( n$signs ) ), n.events = round( x$n[ present ] * per.sample( rows ) / kept ),
                                  parent.key = x$key, n.parent = unname( x$n[ present ] ), fraction.of.parent = per.sample( rows ) / kept,
                                  stats.parent = NA_character_, n.stats.parent = NA_integer_, fraction.of.stats.parent = NA_real_, stats.parent.missing = FALSE,
                                  level = n$depth, row.names = NULL ) )
    } )
    splits <- do.call( rbind, lapply( divided, function( n ) cbind( start = start, group = n$group, above = name( n$signs ), level = n$depth + 1L,
        n$test[ c( "marker", "support", "samples", "tested", "dip", "apart" ) ], follows = followed.marker( x, n$marker, above[ , n$marker ] ) ) ) )
    list( table = do.call( rbind, lapply( groups, `[[`, "table" ) ), populations = do.call( rbind, lapply( groups, `[[`, "populations" ) ),
          splits = splits[ order( splits$level ), ], tested = tested,
          cuts = data.frame( start = start, marker = rep( rownames( cuts ), ncol( cuts ) ), batch = rep( colnames( cuts ), each = nrow( cuts ) ), cut = as.vector( cuts ) ) )
}


#' Warnings about a group of cells
#'
#' @title Discovery Flags
#'
#' @param x Entry of \code{\link{discovery.cells}}.
#' @param rows Cells of the group.
#' @param used Markers of its name.
#'
#' @return Text, empty without a warning.  Doublets and dying cells: over a fifth of the
#'   group lies above the 95th percentile of the starting population.
#'
#' @keywords internal
discovery.flags <- function( x, rows, used ) {
    if ( length( rows ) == 0L ) return( "" )
    high <- function( v ) mean( v[ rows ] > stats::quantile( v, 0.95 ) ) > 0.2
    other <- setdiff( colnames( x$X ), c( x$markers, "FSC-A", "FSC-H" ) )
    dye <- other[ viability.channels( other ) %in% other ]
    free <- setdiff( x$markers, used )
    brighter <- vapply( free, function( m ) {
        rest <- x$X[ -rows, m ]
        length( rest ) > 0L && stats::median( x$X[ rows, m ] ) - stats::median( rest ) > stats::mad( rest )
    }, logical( 1 ) )
    paste( c( if ( all( c( "FSC-A", "FSC-H" ) %in% colnames( x$X ) ) && high( x$X[ , "FSC-A" ] / pmax( x$X[ , "FSC-H" ], 0.01 ) ) ) "doublets",
              if ( length( dye ) && high( x$X[ , dye[ 1L ] ] ) ) "dying cells",
              if ( length( free ) && mean( brighter ) > 0.5 ) "autofluorescence" ), collapse = "; " )
}


#' Marker that a split follows
#'
#' @title Followed Marker
#'
#' @param x Entry of \code{\link{discovery.cells}}.
#' @param marker Marker of the split.
#' @param above Whether each cell is above its cut.
#'
#' @return The marker with a rank correlation over 0.6 on both sides of the
#'   cut, or "".
#'
#' @keywords internal
followed.marker <- function( x, marker, above ) {
    others <- setdiff( x$markers, marker )
    if ( length( others ) == 0L || min( sum( above ), sum( !above ) ) < 50L ) return( "" )
    thin <- function( rows ) rows[ unique( round( seq( 1, length( rows ), length.out = 50000L ) ) ) ]
    on.side <- function( rows ) abs( stats::cor( x$X[ thin( rows ), marker ], x$X[ thin( rows ), others ], method = "spearman" ) )[ 1L, ]
    r <- pmin( on.side( which( above ) ), on.side( which( !above ) ), na.rm = TRUE )
    if ( max( r ) > 0.6 ) others[ which.max( r ) ] else ""
}


#' Exploration at the end of a run
#'
#' @title Record Discovery
#'
#' @param kept Files, dir, recorded and batch of the run.
#' @param ap Autogating parameter object.
#' @param groups Groups of the samples or \code{NULL}.
#'
#' @return Result of \code{\link{discover.populations}}, whose tables are
#'   written to \code{ap$statistics.dir}.
#'
#' @keywords internal
record.discovery <- function( kept, ap, groups = NULL ) {
    if ( length( kept$recorded ) == 0L ) {
        message( "Nothing to explore: every basic lineage has gated subsets, or no marker is left." )
        return( NULL )
    }
    message( sprintf( "Exploring cells without named subsets: %s.", paste( names( kept$recorded ), collapse = ", " ) ) )
    found <- discover.populations( list( discovery = kept ), groups, seed = ap$seed %||% 0L, worker.n = as.integer( ap$worker.n %||% 1L ) )
    file <- file.path( ap$statistics.dir, ap$discovery.filename %||% "discovered_populations.csv" )
    add <- function( what ) paste0( sub( "\\.csv$", "", file ), "_", what, ".csv" )
    utils::write.csv( found$table, file, row.names = FALSE )
    utils::write.csv( found$populations, add( "list" ), row.names = FALSE )
    utils::write.csv( found$splits, add( "splits" ), row.names = FALSE )
    message( sprintf( "%d group(s) of cells found in %d of %d populations explored; see %s. They are defined by markers, not cell types.",
                      NROW( found$populations ), length( unique( found$populations$start ) ), length( found$starts ), basename( file ) ) )
    found
}


#' Groups of the samples in the experiment file
#'
#' @title Experiment Groups
#'
#' @param ap Autogating parameter object.
#'
#' @return Group of each sample from the column \code{ap$discovery.condition}, by default
#'   the one called "Group" where there is one; otherwise \code{NULL}.
#'
#' @keywords internal
experiment.groups <- function( ap ) {
    tbl <- utils::read.csv( ap$experiment.filename, stringsAsFactors = FALSE, check.names = FALSE )
    column <- ap$discovery.condition %||% names( tbl )[ tolower( names( tbl ) ) == "group" ][ 1L ]
    if ( is.na( column ) || !nzchar( column ) ) return( NULL )
    if ( !( column %in% names( tbl ) ) )
        stop( sprintf( "The experiment file has no column '%s' (discovery.condition).", column ), call. = FALSE )
    groups <- stats::setNames( as.character( tbl[[ column ]] ), tbl$sample )
    if ( all( is.na( groups ) | !nzchar( trimws( groups ) ) ) ) NULL else groups
}


# ---- Statistics and figures ----

#' Compare discovered groups of cells between groups of samples
#'
#' @title Discovery Statistics
#'
#' @description
#' Tests the share of each group of cells in its starting population with the
#' test that \code{\link{differential.statistics}} uses for the population
#' frequencies.  A difference in share is not the only possible one: a split that exists
#' in one group of samples only is listed in \code{gating$discovery$splits}.
#' The groups of cells were found in the same samples, so confirm an interesting one in
#' new samples.
#'
#' @param gating Result of \code{\link{run.autogating}} with \code{ap$discovery}.
#' @param sample.table,... See \code{\link{differential.statistics}}.
#' @param output.dir Optional folder for the tables and figures, another one
#'   than for the populations.
#'
#' @return The result of \code{\link{differential.statistics}}.
#'
#' @seealso \code{\link{discover.populations}}
#'
#' @export
discovery.statistics <- function( gating, sample.table, ..., output.dir = NULL ) {
    if ( NROW( gating$discovery$table ) == 0L ) stop( "The run has no discovered groups of cells.", call. = FALSE )
    gating$population.table <- gating$discovery$table
    differential.statistics( gating, sample.table, ..., run.markers = FALSE, run.counts = FALSE, output.dir = output.dir )
}


#' Draw the shares of discovered groups of cells
#'
#' @title Discovery Figure
#'
#' @description
#' The share of the starting population in each group of cells, one dot per sample and a bar at the
#' median.  The upper panel has the groups divided by one marker, the next
#' ones those divided by two and three.  The same cuts are used in every sample.
#'
#' @param gating Result of \code{\link{run.autogating}} with \code{ap$discovery}.
#' @param groups Group of each sample, named by sample.
#' @param start Starting population, by default the first with a split.
#' @param group.levels Groups shown, in order.
#' @param stats Result of \code{\link{discovery.statistics}}: a star marks the
#'   significant groups of cells.
#'
#' @return A \pkg{ggplot2} object.
#'
#' @export
discovery.figure <- function( gating, groups, start = NULL, group.levels = unique( groups ), stats = NULL ) {
    d <- gating$discovery$table
    if ( NROW( d ) == 0L ) stop( "The run has no discovered groups of cells.", call. = FALSE )
    start <- start %||% d$gate[ 1L ]
    if ( !( start %in% d$gate ) ) stop( sprintf( "No split was found in '%s'.", start ), call. = FALSE )
    d <- d[ d$gate == start, , drop = FALSE ]
    d$panel <- factor( d$level, labels = sprintf( "level %d", sort( unique( d$level ) ) ) )
    share.figure( d, groups, group.levels, start, stats, "Each level divides the groups of cells above it again" )
}


#' Draw the first splits of a starting population
#'
#' @title Discovery Split Figure
#'
#' @description
#' Density of the markers that divide the whole starting population first, in
#' every sample (one line each), with the cut.  One row per group of samples and one column per
#' marker.  The text says whether the marker divides the whole starting population in that group.
#'
#' @param gating Result of \code{\link{run.autogating}} with \code{ap$discovery}.
#' @param start Starting population, by default the first with a split.
#' @param markers Markers to draw instead, such as those of deeper splits, on the whole starting population.
#' @param dir Statistics directory of the run, when it was moved.
#'
#' @return A \pkg{ggplot2} object.
#'
#' @export
discovery.split.figure <- function( gating, start = NULL, markers = NULL, dir = NULL ) {
    d <- gating$discovery
    start <- start %||% d$splits$start[ 1L ]
    if ( is.null( start ) || !( start %in% d$starts ) ) stop( "The run explored no such population.", call. = FALSE )
    first <- d$splits$marker[ d$splits$start == start & d$splits$level == 1L ]
    markers <- unique( markers %||% first )
    if ( length( markers ) == 0L ) stop( sprintf( "No split was found in '%s'.", start ), call. = FALSE )
    batch <- if ( is.null( d$batch ) ) stats::setNames( rep( "all", length( d$files ) ), names( d$files ) ) else d$batch
    records <- lapply( d$files, function( f ) readRDS( file.path( dir %||% d$dir, discovery.folder, f ) ) )
    x <- discovery.cells( records, d$recorded, batch )[[ start ]]
    unknown <- setdiff( markers, x$markers )
    if ( length( unknown ) ) stop( sprintf( "Not tested in '%s': %s.", start, paste( unknown, collapse = ", " ) ), call. = FALSE )
    shown <- names( d$groups )[ !is.na( d$groups ) ]
    lines <- do.call( rbind, lapply( markers, function( m ) {
        range <- stats::quantile( x$X[ , m ], c( 0.0005, 0.9995 ), names = FALSE )
        do.call( rbind, lapply( shown, function( s ) {
            v <- x$X[ x$sample == s, m ]
            if ( length( v ) < 50L ) return( NULL )
            k <- stats::density( v, bw = stats::bw.nrd0( v ) * 0.7, n = 256L, from = range[ 1L ], to = range[ 2L ] )
            data.frame( sample = s, group = d$groups[[ s ]], marker = m, value = k$x, density = k$y / max( k$y ) )
        } ) )
    } ) )
    if ( is.null( lines ) ) stop( sprintf( "Too few cells of '%s' to draw.", start ), call. = FALSE )
    levels <- sort( unique( unname( d$groups[ shown ] ) ) )
    notes <- expand.grid( group = levels, marker = markers, stringsAsFactors = FALSE )
    t <- d$tested[ d$tested$start == start, , drop = FALSE ]
    at <- match( paste( notes$group, notes$marker, sep = "\r" ), paste( t$group, t$marker, sep = "\r" ) )
    notes$text <- ifelse( is.na( at ), "not explored", sprintf( "%s (%.0f of %.0f samples)", ifelse( t$splits[ at ], "two groups", "no clear split" ), t$samples[ at ], t$tested[ at ] ) )
    cuts <- d$cuts[ d$cuts$start == start & d$cuts$marker %in% markers, , drop = FALSE ]
    order.of <- function( v, by ) factor( v, levels = by )
    for ( name in c( "lines", "notes" ) ) {
        v <- get( name )
        v$group <- order.of( v$group, levels )
        v$marker <- order.of( v$marker, markers )
        assign( name, v )
    }
    cuts$marker <- order.of( cuts$marker, markers )
    ggplot( lines, aes( x = value, y = density ) ) +
        geom_line( aes( group = sample, colour = group ), linewidth = 0.4, alpha = 0.8 ) +
        geom_vline( data = cuts, aes( xintercept = cut ), linetype = "dashed", colour = "grey30", linewidth = 0.4 ) +
        geom_text( data = notes, aes( label = text ), x = Inf, y = 1.1, hjust = 1.03, vjust = 0.5, size = 3 ) +
        facet_grid( vars( group ), vars( marker ), scales = "free_x" ) +
        scale_colour_manual( values = group.colours( levels ), guide = "none" ) +
        scale_x_continuous( n.breaks = 4L ) +
        scale_y_continuous( limits = c( 0, 1.18 ), breaks = c( 0, 0.5, 1 ) ) +
        labs( x = "Expression (display scale)", y = "Cells, share of the highest peak", title = start ) +
        theme_bw() + theme( panel.grid = element_blank(), plot.title = element_text( size = 11 ) )
}
