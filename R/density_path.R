# density_path.R
#
# A threshold that bends along the gap between two populations.
#
# The other sloped thresholds follow the edge of the negative cells, so they need
# cells negative for the marker on both sides of the other marker.  Two markers
# that exclude each other do not have them: nearly all CD4- T cells are CD8+, and
# the cells low for CD62L are high for CD44.  Here the threshold follows the path
# along which there are fewest cells instead, as a hand-drawn gate does.  It is
# the density valley of openCyto's gate_mindensity() and flowDensity's deGate(),
# found along the whole other channel at once: each place on the path costs the
# density there, as a share of the highest density at that value of the other
# channel, and bending and leaving the straight threshold cost something too.
# Where few cells lie near the threshold or there is no gap, these costs keep the
# path straight, so it needs no test of its own and no fall-back.
#
# The path changes the shape of a threshold, not its height: it is moved so that
# on average, over the cells near it, it lies on the straight threshold.  A
# threshold calculated on one side of the other marker (within.x, within.y: CD44
# on the CD62L+ cells) stays as calculated on that side and bends on the other.

# Settings (display scale, 0 to 1).
#   lo, step, n     grid of the density on both channels
#   smooth          bandwidths on the separation channel and on the other one, in grid steps
#   every           grid steps from one place on the path to the next
#   body            share of the events left out at each end of the other channel
#   reach           furthest distance from the straight threshold
#   bend            cost of bending: times the squared change from one place to the next
#   leave           cost of lying reach away from the straight threshold
#   few             events per grid step at which the density counts half
#   min.events      fewest events
ag.path <- list(
    lo         = -0.2,
    step       = 0.005,
    n          = 261L,
    smooth     = c( 4, 8 ),
    every      = 4L,
    body       = 0.005,
    reach      = 0.15,
    bend       = 200,
    leave      = 0.15,
    few        = 20,
    min.events = 200L
)


#' Gaussian smoothing of the columns of a matrix
#'
#' @title Smooth Columns
#'
#' @param m Numeric matrix.
#' @param sd Standard deviation in rows.
#' @param edge Value beyond the first and last rows: 0, or \code{"nearest"} for
#'   that of the last row.
#'
#' @return Matrix of the same size.
#'
#' @keywords internal
smooth.columns <- function( m, sd, edge = 0 ) {
    half <- as.integer( 4 * sd + 0.5 )
    weight <- exp( -0.5 * ( -half:half )^2 / sd^2 )
    weight <- weight / sum( weight )
    rows <- nrow( m )
    out <- matrix( 0, rows, ncol( m ) )
    for ( k in -half:half ) {
        from <- seq_len( rows ) + k
        if ( identical( edge, "nearest" ) ) from <- pmin( pmax( from, 1L ), rows )
        ok <- from >= 1L & from <= rows
        out[ ok, ] <- out[ ok, ] + weight[ k + half + 1L ] * m[ from[ ok ], , drop = FALSE ]
    }
    out
}


#' Density that a path meets on its way from the straight threshold
#'
#' @title Density on the Way
#'
#' @description
#' The density at each distance, or the largest climb in density on the way there
#' where that is more.  A path can thus go down into a gap but not through a
#' population to the empty space behind it.
#'
#' @param density Density from the straight threshold outwards.
#'
#' @return Numeric vector as long as \code{density}.
#'
#' @keywords internal
density.on.the.way <- function( density ) pmax( density, cummax( density - cummin( density ) ) )


#' Threshold along the gap between two populations
#'
#' @title Density Path
#'
#' @description
#' The path of least density along the other channel, near a straight threshold
#' (see the header of \code{density_path.R}), found by dynamic programming.
#'
#' @param values Separation channel values.
#' @param cond Other channel values.
#' @param straight Straight threshold.
#' @param hold \code{NULL}, or a function of the other channel's values that is
#'   \code{TRUE} where the threshold keeps its height.  Without it, the path as a
#'   whole keeps the height of the straight threshold.
#'
#' @return As \code{\link{fit.sloped.threshold}}.
#'
#' @keywords internal
density.path <- function( values, cond, straight, hold = NULL ) {
    ok <- is.finite( values ) & is.finite( cond )
    v <- as.numeric( values )[ ok ]
    c <- as.numeric( cond )[ ok ]
    s <- ag.path
    fail <- function( note ) list( knots = NULL, note = paste0( note, "; a straight threshold was used" ) )
    if ( length( v ) < s$min.events )
        return( fail( sprintf( "%d events are too few for a curved threshold (at least %d needed)", length( v ), s$min.events ) ) )
    grid <- s$lo + s$step * ( seq_len( s$n ) - 1L )
    lim <- stats::quantile( c, c( s$body, 1 - s$body ), names = FALSE )
    along <- which( grid >= lim[ 1L ] & grid <= lim[ 2L ] )
    along <- along[ seq_along( along ) %% s$every == 1L ]
    near <- which( abs( grid - straight ) <= s$reach )
    if ( length( along ) < 4L || length( near ) < 3L )
        return( fail( "the cells do not spread along the other channel" ) )

    bin <- function( x ) pmin( pmax( as.integer( floor( ( x - s$lo ) / s$step + 0.5 ) ) + 1L, 1L ), s$n )
    counts <- matrix( tabulate( bin( v ) + s$n * ( bin( c ) - 1L ), s$n * s$n ), s$n )
    density <- t( smooth.columns( t( smooth.columns( counts, s$smooth[ 1L ] ) ), s$smooth[ 2L ] ) )[ , along, drop = FALSE ]

    at <- grid[ near ]
    off <- at - straight
    middle <- which.min( abs( off ) )
    held <- if ( is.null( hold ) ) rep( FALSE, length( along ) ) else hold( grid[ along ] )
    cost <- matrix( 0, length( near ), length( along ) )
    for ( j in seq_along( along ) ) {
        d <- density[ near, j ] / max( density[ , j ], 1e-12 )
        d[ middle:length( d ) ] <- density.on.the.way( d[ middle:length( d ) ] )
        d[ middle:1L ] <- density.on.the.way( d[ middle:1L ] )
        events <- sum( density[ , j ] )
        cost[ , j ] <- events / ( events + s$few ) * sqrt( d ) + s$leave * ( off / s$reach )^2 +
            if ( held[ j ] ) 1000 * off^2 else 0
    }
    turn <- s$bend * outer( at, at, `-` )^2
    best <- cost[ , 1L ]
    from <- matrix( 0L, length( near ), length( along ) )
    for ( j in seq_along( along )[ -1L ] ) {
        total <- turn + rep( best, each = length( near ) )
        from[ , j ] <- max.col( -total, ties.method = "first" )
        best <- total[ cbind( seq_along( near ), from[ , j ] ) ] + cost[ , j ]
    }
    path <- integer( length( along ) )
    path[ length( path ) ] <- which.min( best )
    for ( j in rev( seq_along( along )[ -1L ] ) ) path[ j - 1L ] <- from[ path[ j ], j ]
    moved <- smooth.columns( matrix( off[ path ] ), 2, "nearest" )[ , 1L ]

    if ( is.null( hold ) ) {
        beside <- c[ abs( v - straight ) <= s$reach ]
        if ( length( beside ) )
            moved <- moved - mean( stats::approx( grid[ along ], moved, xout = beside, rule = 2 )$y )
    } else moved[ held ] <- 0
    list( knots = cbind( grid[ along ], straight + pmin( pmax( moved, -s$reach ), s$reach ) ), note = "" )
}
