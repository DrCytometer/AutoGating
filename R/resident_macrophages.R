# CD45 on tissue-resident macrophages of the mouse.  Microglia and the macrophages
# of other tissues carry less CD45 than other leukocytes, so a threshold set on
# all cells may cut them off.  CD11b (else CD64 or F4/80, see ag.marker.rules)
# shows them: the CD45 threshold is lowered to the lower edge of the cells
# positive for that marker, and for these cells only, so that no other cells with
# little CD45 come in.
#
# Settings:
#   separation   fewest standard deviations between two components that count as
#                separate populations
#   dim          the same for cells with little and with much CD45, which lie closer
#                together
#   min.events   fewest marked cells
#   peak         smallest peak on CD45 that counts, as a fraction of the highest
#   spreads      distance of the lower edge from the lowest peak, in spreads of the
#                cells below that peak
#   min.weight   smallest share of a separate component
#   below        share of the other leukocytes below the threshold for dim cells
#   apart        fewest standard deviations between the upper two of three
#                components for the highest to count as a population
#   above        tail of the negative cells that the threshold keeps clear of where
#                it does not
#   rare.peak    smallest peak above a valley, as a fraction of the highest
#   valley       density at the valley, as a fraction of the lower of its two peaks
ag.resident <- list(
    separation = 3,
    dim        = 2.5,
    min.events = 50L,
    peak       = 0.1,
    spreads    = 3,
    min.weight = 0.02,
    below      = 0.02,
    apart      = 2,
    above      = 0.001,
    rare.peak  = 0.01,
    valley     = 0.9
)


#' Distance between two components
#'
#' @title Component Separation
#'
#' @param fit Two-component fit (\code{\link{fit.mixture}}).
#'
#' @return Distance of the means over the mean standard deviation; 0 where a
#'   component holds less than \code{ag.resident$min.weight} of the cells.
#'
#' @keywords internal
component.separation <- function( fit ) {
    if ( min( fit$weight ) < ag.resident$min.weight ) return( 0 )
    abs( diff( fit$mean ) ) / mean( fit$sd )
}


#' Threshold with a lower step on marked cells
#'
#' @title Stepped Threshold
#'
#' @param x Values of the marker that is cut (CD45).
#' @param marker Values of the marker that shows the dim cells (CD11b).
#' @param threshold Threshold for the other cells.
#' @param floor Lowest value of \code{x} that counts as stained.
#'
#' @return Knots of the threshold along \code{marker}, two rows on either side of
#'   the marker's own threshold, or \code{NULL} where the marker does not separate
#'   two populations or its positive cells do not reach below \code{threshold}.
#'
#' @keywords internal
stepped.threshold <- function( x, marker, threshold, floor ) {
    above <- x > threshold
    if ( sum( above, na.rm = TRUE ) < ag.defaults$min.events ) return( NULL )
    fit <- fit.mixture( marker[ which( above ) ], 2L )
    if ( component.separation( fit ) < ag.resident$separation ) return( NULL )
    at <- mixture.crossing( fit )
    v <- x[ which( marker > at & x > floor ) ]
    if ( length( v ) < ag.resident$min.events ) return( NULL )
    k <- kde.grid( v )
    peaks <- find.peaks( k$density )
    peaks <- peaks[ k$density[ peaks ] > ag.resident$peak * max( k$density ) ]
    peak <- k$grid[ c( peaks, which.max( k$density ) )[ 1L ] ]
    lower <- max( floor, peak - ag.resident$spreads * sqrt( mean( ( v[ v < peak ] - peak )^2 ) ) )
    if ( !is.finite( lower ) || lower >= threshold ) return( NULL )
    step <- 1e-3 * diff( range( marker, na.rm = TRUE ) )
    cbind( at + c( -step, 0 ), c( threshold, lower ) )
}


#' Threshold between two populations, or below other cells
#'
#' @title Separate Threshold
#'
#' @param x Values of the cells that hold a dim population (CD45 of CD11b+
#'   cells).
#' @param other Values of the other cells of the gate, or \code{NULL}.
#'
#' @return The crossing of two components of \code{x} where they are separate
#'   (\code{ag.resident$dim}).  Else all of \code{x} may be dim or
#'   none, and the threshold is the lower edge of \code{other}
#'   (\code{ag.resident$below}), or of \code{x} where there are too few.
#'
#' @keywords internal
threshold.separate <- function( x, other = NULL ) {
    x <- as.numeric( x )
    if ( length( x ) < ag.defaults$min.events ) return( threshold.mixture( x ) )
    fit <- fit.mixture( x, 2L )
    if ( component.separation( fit ) >= ag.resident$dim ) return( mixture.crossing( fit ) )
    threshold.positive.tail( if ( length( other ) >= ag.defaults$min.events ) other else x, ag.resident$below )
}


#' Threshold of the brightest of three populations
#'
#' @title Brightest Threshold
#'
#' @param x Values of the marker.
#' @param brighter Values of those of the cells that are brighter in a second
#'   marker, or \code{NULL}.  A small group at the upper end of both markers, such
#'   as Ly6C high monocytes among CD11b+ cells, can show among these only.
#'
#' @return The crossing of the upper two of three components.  Where these are
#'   not separate (\code{ag.resident$apart}), few cells may be positive and the
#'   components only divide the negative ones.  The threshold is then the first
#'   valley of the density above that crossing (\code{ag.resident$valley}), in all
#'   cells or else in \code{brighter}, or, without one, at least the upper tail of the negative cells
#'   (\code{ag.resident$above}).
#'
#' @keywords internal
threshold.brightest <- function( x, brighter = NULL ) {
    x <- as.numeric( x )
    x <- x[ is.finite( x ) ]
    cut <- threshold.mixture( x, 3L, "upper" )
    if ( length( x ) < ag.defaults$min.events ) return( cut )
    below.group <- function( x ) {
        fit <- fit.mixture( x, 3L )
        top <- order( fit$mean )[ 2:3 ]
        own <- threshold.mixture( x, 3L, "upper" )
        if ( diff( fit$mean[ top ] ) / mean( fit$sd[ top ] ) >= ag.resident$apart ) return( own )
        k <- kde.grid( x )
        peaks <- find.peaks( k$density )
        peaks <- peaks[ k$density[ peaks ] > ag.resident$rare.peak * max( k$density ) ]
        for ( i in seq_along( peaks )[ -1L ] ) {
            between <- peaks[ i - 1L ]:peaks[ i ]
            low <- between[ which.min( k$density[ between ] ) ]
            if ( k$grid[ low ] > own && k$density[ low ] <= ag.resident$valley * min( k$density[ peaks[ c( i - 1L, i ) ] ] ) )
                return( k$grid[ low ] )
        }
        NULL
    }
    brighter <- brighter[ is.finite( brighter ) ]
    below.group( x ) %||% ( if ( length( brighter ) >= ag.defaults$min.events ) below.group( brighter ) ) %||%
        max( cut, threshold.robust.tail( x, ag.resident$above ) )
}
