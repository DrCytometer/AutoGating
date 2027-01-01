# Diagonal gate of human transitional B cells on CD24 and CD38.  They are not a
# population apart: both markers fall together as the cells mature, so a cut on
# each marker alone goes through the slope.  The shape is that of openCyto
# (gate_flowclust_2d() with transitional = TRUE): a cut across the slope, then
# straight up from its one end and straight out from its other.
#
# Here the cut is the upper edge of the naive B cells (IgD+ CD27-) along their
# own slope, which needs cells that are mostly mature.  Nearly all naive B cells
# of foetal and cord blood are transitional, so only samples with switched memory B
# cells (IgD- CD27+) are used; the gate then holds for every sample.  Without such a
# sample the thresholds of the gate hold.
#
# Settings (display scale):
#   populations  population -> its two markers
#   naive, naive.markers   cells the cut is calculated on, and their markers: negative
#                for the first one, positive for the second one
#   memory       smallest share of switched memory among the B cells of a sample
#   min.events   fewest naive B cells to calculate from
#   tail         share of the naive B cells beyond the cut (threshold.upper.edge())
#   core         share of the cells, the most densely packed ones, that give the slope
#   max.core     most cells used for the slope
#   grid         points of the density on each axis
#   width        share of the cells between the ends of the cut, across the slope
#   top          where the gate ends, beyond any value of a cell
ag.transitional <- list(
    populations   = list( "Transitional B cell" = c( "CD24", "CD38" ) ),
    naive         = "Na\u00efve B cell",
    naive.markers = c( "CD27", "IgD" ),
    memory        = 0.02,
    min.events    = 200L,
    tail          = 0.01,
    core          = 0.5,
    max.core      = 4000L,
    grid          = 100L,
    width         = 0.9,
    top           = 1.5
)

# Outlines drawn when all thresholds are final (backgate())
ag.late.outlines <- c( "bright", "diagonal" )


#' Ask for the diagonal gate of transitional B cells
#'
#' @title Give a Transitional Outline
#'
#' @param gate.defs List of gate definitions.
#' @param planned Named character vector, population key to the cell type planned.
#' @param channel.map Named list channel -> marker name.
#'
#' @return The definitions.  A gate on the two markers of a population in
#'   \code{ag.transitional} has \code{gate.param$outline = "diagonal"} and
#'   \code{gate.param$outline.from$population}, the key of the naive B cells, where
#'   the model gates those on IgD and CD27.
#'
#' @keywords internal
give.transitional.outline <- function( gate.defs, planned, channel.map ) {
    carried <- function( g ) vapply( c( "x", "y" ), function( a ) {
        channel <- axis.channel( g, a )
        plain.marker( as.character( channel.map[[ channel ]] %||% channel ) )
    }, character( 1 ) )
    on.markers <- function( g, markers ) identical( g$gate.type, "2dsep" ) && setequal( carried( g ), plain.marker( markers ) )
    by.name <- gates.by.name( gate.defs )
    naive <- Filter( function( key ) {
        at <- parse.population.key( key, names( by.name ) )
        g <- by.name[[ at[ 1L ] ]]
        on.markers( g, ag.transitional$naive.markers ) &&
            identical( unname( population.regions( g )[ at[ 2L ] ] ),
                       if ( carried( g )[ 1L ] == plain.marker( ag.transitional$naive.markers[ 1L ] ) ) "x-y+" else "x+y-" )
    }, names( planned )[ planned %in% ag.transitional$naive ] )
    if ( length( naive ) == 0L ) return( gate.defs )
    lapply( gate.defs, function( g ) {
        types <- planned[ population.key( g$gate.name, names( population.regions( g ) ) ) ]
        markers <- ag.transitional$populations[ names( ag.transitional$populations ) %in% types ]
        if ( length( markers ) == 0L || !on.markers( g, markers[[ 1L ]] ) ) return( g )
        from <- independent.populations( naive, g, gate.defs )
        if ( length( from ) ) g$gate.param[ c( "outline", "outline.from" ) ] <- list( "diagonal", list( population = from[ 1L ] ) )
        g
    } )
}


#' Samples with mature B cells
#'
#' @title Mature Samples
#'
#' @param switched Logical, the switched memory cells among the B cells.
#' @param sample Sample of each B cell.
#' @param memory Smallest share of switched memory cells.
#'
#' @return Names of the samples that reach that share.
#'
#' @keywords internal
mature.samples <- function( switched, sample, memory = ag.transitional$memory ) {
    share <- tapply( switched, as.character( sample ), mean )
    names( share )[ !is.na( share ) & share >= memory ]
}


#' Diagonal gate above the naive B cells
#'
#' @title Transitional Outline
#'
#' @description
#' The slope rises by the spread of each marker among the most densely packed naive
#' B cells.  The long axis of these cells is not used: where they form a nearly round
#' cloud, as in stored samples, it can point anywhere.  The cut lies across the slope
#' at the upper edge of all naive B cells (\code{\link{threshold.upper.edge}}).
#'
#' @param xy Matrix with the values of both markers, of naive B cells from samples
#'   with mature B cells.
#' @param settings List like \code{ag.transitional}.
#'
#' @return Closed polygon (6 x 2 matrix), or \code{NULL} with too few cells or
#'   where nearly all have the same value of a marker.
#'
#' @keywords internal
outline.transitional <- function( xy, settings = ag.transitional ) {
    xy <- unname( xy[ is.finite( rowSums( xy ) ), , drop = FALSE ] )
    if ( nrow( xy ) < settings$min.events ) return( NULL )
    q <- xy[ round( seq( 1, nrow( xy ), length.out = min( nrow( xy ), settings$max.core ) ) ), , drop = FALSE ]
    h <- apply( q, 2L, MASS::bandwidth.nrd )
    if ( !all( h > 0 ) ) return( NULL )
    k <- MASS::kde2d( q[ , 1L ], q[ , 2L ], n = settings$grid, h = h )
    density <- k$z[ cbind( findInterval( q[ , 1L ], k$x, all.inside = TRUE ), findInterval( q[ , 2L ], k$y, all.inside = TRUE ) ) ]
    peak <- arrayInd( which.max( k$z ), dim( k$z ) )
    peak <- c( k$x[ peak[ 1L ] ], k$y[ peak[ 2L ] ] )
    along <- apply( q[ density >= stats::quantile( density, 1 - settings$core ), ], 2L, stats::sd )
    along <- along / sqrt( sum( along^2 ) )
    across <- c( -along[ 2L ], along[ 1L ] )
    edge <- threshold.upper.edge( c( xy %*% along ), settings$tail )
    middle <- peak + ( edge - sum( peak * along ) ) * along
    half <- sqrt( stats::qchisq( settings$width, 2 ) ) * stats::mad( c( xy %*% across ) )
    a <- middle + half * across
    b <- middle - half * across
    top <- settings$top
    unname( rbind( a, c( a[ 1L ], top ), c( top, top ), c( top, b[ 2L ] ), b, a ) )
}


#' Add the diagonal gate of transitional B cells
#'
#' @title Add a Transitional Outline
#'
#' @description
#' For gates with \code{gate.param$outline = "diagonal"} and populations that are
#' positive on both channels.  Thresholds set by hand are kept as they are.
#'
#' @param gate.def Effective gate definition.
#' @param boundary Boundary entries of the gate.
#' @param data All events.
#' @param result Gating result so far, with the gate of the naive B cells.
#' @param by.name Named list of gate definitions.
#' @param sample Sample of each event, or \code{NULL} for events of one sample.
#' @param reference Boundary entries calculated before, on all samples.  They
#'   decide whether there is a diagonal gate; it is kept where these events give
#'   none, as in a sample of cord blood.
#'
#' @return List: \code{boundary}, where the entries of the populations have
#'   \code{outlines} with one polygon for all tissues, and \code{note}, the reason
#'   when the thresholds hold instead (or \code{NULL}).
#'
#' @keywords internal
add.transitional.outline <- function( gate.def, boundary, data, result, by.name, sample = NULL, reference = NULL ) {
    gp <- gate.def$gate.param
    as.is <- list( boundary = boundary, note = NULL )
    if ( !identical( gp$outline, "diagonal" ) || length( boundary ) == 0L || is.shape.boundary( boundary ) ||
         !identical( gate.type.of( gate.def ), "2dsep" ) ||
         has.value( gp$fixed.threshold.x ) || has.value( gp$fixed.threshold.y ) )
        return( as.is )
    regions <- population.regions( gate.def, boundary )
    concerned <- names( regions )[ regions == "x+y+" ]
    if ( length( concerned ) == 0L ) return( as.is )
    known <- reference[[ concerned[ 1L ] ]]$outlines
    if ( concerned[ 1L ] %in% names( reference ) && length( known ) == 0L ) return( as.is )

    from <- naive.and.switched( gp$outline.from$population, data, result, by.name )
    poly <- NULL
    why <- "the naive B cells it is calculated on are not gated"
    if ( !is.null( from ) ) {
        of <- if ( length( sample ) == nrow( data ) ) as.character( sample ) else rep( "", nrow( data ) )
        mature <- mature.samples( from$switched, of[ from$parent ] )
        why <- sprintf( "no sample has %g%% or more switched memory B cells", 100 * ag.transitional$memory )
        if ( length( mature ) ) {
            rows <- from$naive[ of[ from$naive ] %in% mature ]
            poly <- outline.transitional( data[ rows, gate.channels( gate.def ), drop = FALSE ] )
            why <- sprintf( "the %d naive B cells of samples with memory B cells are too few", length( rows ) )
        }
    }
    outlines <- if ( is.null( poly ) ) known else list( list( tissue = ag.every.tissue, boundary = poly ) )
    for ( p in concerned ) boundary[[ p ]]$outlines <- outlines
    list( boundary = boundary, note = if ( length( outlines ) == 0L ) paste( "straight thresholds instead of the diagonal gate:", why ) )
}


#' Naive and switched memory B cells
#'
#' @title Naive and Switched Cells
#'
#' @param key Population key of the naive B cells.
#' @param data All events.
#' @param result Gating result so far.
#' @param by.name Named list of gate definitions.
#'
#' @return List with \code{parent} and \code{naive} (row indices) and
#'   \code{switched} (logical over \code{parent}: on the other side of both
#'   thresholds), or \code{NULL} when the gate has no thresholds.
#'
#' @keywords internal
naive.and.switched <- function( key, data, result, by.name ) {
    if ( !has.value( key ) ) return( NULL )
    at <- parse.population.key( key, names( by.name ) )
    gate <- by.name[[ at[ 1L ] ]]
    boundary <- result$boundaries[[ at[ 1L ] ]]
    parent <- result$parent.events[[ at[ 1L ] ]]
    if ( is.null( gate ) || length( boundary ) == 0L || length( parent ) == 0L || is.shape.boundary( boundary ) ) return( NULL )
    gate <- effective.gate.def( gate, by.name )
    region <- population.regions( gate, boundary )[ at[ 2L ] ]
    if ( !identical( gate.type.of( gate ), "2dsep" ) || !( region %in% c( "x-y+", "x+y-" ) ) ) return( NULL )
    cells <- data[ parent, , drop = FALSE ]
    x <- threshold.distance( gate, boundary, "x", cells ) >= 0
    y <- threshold.distance( gate, boundary, "y", cells ) >= 0
    list( parent = parent, naive = result$events[[ at[ 1L ] ]][[ at[ 2L ] ]],
          switched = if ( region == "x-y+" ) x & !y else !x & y )
}
