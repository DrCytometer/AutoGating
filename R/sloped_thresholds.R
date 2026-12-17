# sloped_thresholds.R
#
# Sloped thresholds, as in Honeychrome Automated Gating: a threshold whose
# value changes with the other plot channel (a 1dsep gate's view channel,
# the other marker of a 2dsep gate).
#
# The shape of a threshold is gate.param "boundary.shape" (1dsep) or
# "boundary.shape.x" / "boundary.shape.y" (2dsep): "straight" (default) or
# "sloped".  A sloped threshold is the mirror image of the negative
# population's lower edge, traced along the other channel (see
# fit.sloped.threshold), so the boundary opens where spillover spread
# widens the negatives and drifts with them.  Boundary entries of a sloped
# threshold hold its knots as curve.x / curve.y: a k x 2 matrix of (value
# of the other channel, threshold there) in ascending order of the other
# channel, joined by straight lines and flat beyond the first and last
# knots; threshold.x / threshold.y then hold the first knot's threshold.
#
# Settings (gate.param; one value per gate, shared by both axes of a 2dsep
# gate): slope.negatives ("main", or "rare" for positives too rare to form
# a population of their own), slope.slices, slope.min.events, slope.body.
# The traced edge is the tail.fraction quantile (per axis on a 2dsep gate)
# whatever the gate's algorithm; with algorithm "mixture" the mirrored edge
# is then shifted so that it crosses the straight mixture threshold at the
# negatives' median on the other channel.

ag.boundary.shapes <- c( "straight", "sloped" )
ag.slope.negatives <- c( "main", "rare" )

# Tracing: the main body of the negatives on the other channel runs between
# its quantiles body and 1 - body, cut into slices of equal width, each with
# at least min.events negative events; at least min.slices slices are
# needed.  The traced edge is smoothed by LOWESS over smooth.fraction of the
# slices, extended past each end of the main body by extend of its width
# along its end slope, and flat beyond that.  Rare-population negatives:
# a density peak counts when it reaches rare.peak of the slice's highest
# peak; the population's own upper edge is looked for no further from its
# peak than rare.skew times the mirrored edge's distance; above its top
# knot the boundary closes off at close.margin of the separation channel's
# axis span past its upper limit.  Lines are drawn with curve.points points.
ag.slope <- list(
    body           = 0.02,
    slices         = 20L,
    min.events     = 50L,
    min.slices     = 4L,
    smooth.fraction = 0.5,
    extend         = 0.05,
    negatives      = "main",
    rare.peak      = 0.05,
    rare.skew      = 2,
    close.margin   = 0.05,
    curve.points   = 64L
)


#' gate.param key of a threshold's shape
#'
#' @title Boundary Shape Key
#'
#' @param gate.def Gate definition.
#' @param axis \code{"x"} or \code{"y"}.
#'
#' @return \code{"boundary.shape.x"} / \code{".y"} for a 2dsep gate, else
#'   \code{"boundary.shape"}.
#'
#' @keywords internal
boundary.shape.key <- function( gate.def, axis ) {
    if ( identical( gate.def$gate.type, "2dsep" ) ) paste0( "boundary.shape.", axis )
    else "boundary.shape"
}


#' Channel a sloped threshold changes with
#'
#' @title Condition Channel
#'
#' @param gate.def Gate definition.
#' @param axis \code{"x"} or \code{"y"}.
#'
#' @return The other plot channel (a 1dsep gate's view channel), or
#'   \code{NULL} for a histogram.
#'
#' @keywords internal
condition.channel <- function( gate.def, axis ) {
    ch <- if ( axis == "x" ) gate.def$gate.marker.y else gate.def$gate.marker.x
    if ( has.value( ch ) ) ch else NULL
}


#' Shape of one threshold of a gate
#'
#' @title Boundary Shape
#'
#' @description
#' Always \code{"straight"} for gates other than threshold gates, for
#' imported gates and for a 1dsep gate drawn as a histogram.  The names
#' \code{"hinge"} and \code{"curve"} of an earlier form of the sloped
#' threshold read as \code{"sloped"}.
#'
#' @param gate.def Gate definition.
#' @param axis \code{"x"} or \code{"y"}.
#'
#' @return \code{"straight"} or \code{"sloped"}.
#'
#' @keywords internal
boundary.shape <- function( gate.def, axis = "x" ) {
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) ||
         identical( gate.def$algorithm, "imported" ) ||
         !( axis %in% threshold.axes( gate.def ) ) || is.null( condition.channel( gate.def, axis ) ) )
        return( "straight" )
    shape <- gate.def$gate.param[[ boundary.shape.key( gate.def, axis ) ]]
    if ( !has.value( shape ) ) return( "straight" )
    if ( shape %in% c( "hinge", "curve" ) ) shape <- "sloped"
    if ( shape %in% ag.boundary.shapes ) shape else "straight"
}


#' Axes with a sloped threshold
#'
#' @title Sloped Axes
#'
#' @param gate.def Gate definition.
#'
#' @return Character vector of axes.
#'
#' @keywords internal
sloped.axes <- function( gate.def ) {
    axes <- threshold.axes( gate.def )
    axes[ vapply( axes, function( a ) boundary.shape( gate.def, a ) == "sloped", logical( 1 ) ) ]
}


#' Knots of a boundary entry's sloped threshold
#'
#' @title Entry Curve
#'
#' @param entry Boundary entry.
#' @param axis \code{"x"} or \code{"y"}.
#'
#' @return k x 2 matrix in ascending order of the other channel, or
#'   \code{NULL} when the threshold is straight.
#'
#' @keywords internal
entry.curve <- function( entry, axis ) {
    k <- entry[[ paste0( "curve.", axis ) ]]
    if ( is.null( k ) ) return( NULL )
    if ( is.list( k ) ) k <- matrix( as.numeric( unlist( k ) ), ncol = 2L, byrow = TRUE )
    if ( !is.matrix( k ) || ncol( k ) != 2L || nrow( k ) < 2L ) return( NULL )
    k <- unname( k )
    k[ order( k[ , 1 ], method = "radix" ), , drop = FALSE ]
}


#' Threshold of a sloped threshold along the other channel
#'
#' @title Curve Values
#'
#' @param knots Knots (\code{\link{entry.curve}}).
#' @param c Values of the other channel.
#'
#' @return Thresholds: straight lines between knots, flat beyond the
#'   outermost ones.
#'
#' @keywords internal
curve.values <- function( knots, c ) {
    stats::approx( knots[ , 1 ], knots[ , 2 ], xout = as.numeric( c ), rule = 2,
                   ties = mean )$y
}


#' Knots from points
#'
#' @title Clean Knots
#'
#' @param points n x 2 matrix of (other channel, threshold).
#'
#' @return Matrix of finite knots in ascending order of the other channel,
#'   one per value (the mean threshold of repeated values).
#'
#' @keywords internal
clean.knots <- function( points ) {
    pts <- matrix( as.numeric( points ), ncol = 2L )
    pts <- pts[ is.finite( pts[ , 1 ] ) & is.finite( pts[ , 2 ] ), , drop = FALSE ]
    if ( nrow( pts ) == 0L ) return( matrix( numeric( 0 ), ncol = 2L ) )
    pts <- pts[ order( pts[ , 1 ], method = "radix" ), , drop = FALSE ]
    g <- cumsum( c( TRUE, diff( pts[ , 1 ] ) != 0 ) )
    t <- as.numeric( rowsum( pts[ , 2 ], g, reorder = FALSE ) ) / tabulate( g )
    unname( cbind( pts[ !duplicated( g ), 1 ], t ) )
}


#' Threshold as a function of the other channel
#'
#' @title Threshold Function
#'
#' @param knots Knots, or \code{NULL} for a straight threshold.
#' @param constant Threshold of a straight threshold.
#'
#' @return Function of the other channel's values; its \code{breaks}
#'   attribute holds the knots' positions on the other channel, where an
#'   outline must have a vertex.
#'
#' @keywords internal
threshold.function <- function( knots, constant ) {
    if ( is.null( knots ) ) {
        f <- function( c ) rep( as.numeric( constant ), length( c ) )
        attr( f, "breaks" ) <- numeric( 0 )
    } else {
        f <- function( c ) curve.values( knots, c )
        attr( f, "breaks" ) <- knots[ , 1 ]
    }
    f
}


#' Points along a sloped threshold
#'
#' @title Curve Points
#'
#' @param knots Knots.
#' @param lo,hi Range of the other channel.
#' @param n Number of even steps.
#'
#' @return List with \code{c} (other channel) and \code{t} (thresholds):
#'   \code{n} even steps plus the knots between.
#'
#' @keywords internal
curve.points <- function( knots, lo, hi, n = ag.slope$curve.points ) {
    a <- min( lo, hi )
    b <- max( lo, hi )
    inner <- knots[ knots[ , 1 ] > a & knots[ , 1 ] < b, 1 ]
    c <- sort( unique( c( seq( a, b, length.out = max( as.integer( n ), 2L ) ), inner ) ) )
    list( c = c, t = curve.values( knots, c ) )
}


#' Where an x and a y threshold meet
#'
#' @title Threshold Crossing
#'
#' @param fx Function: x threshold at each y.
#' @param fy Function: y threshold at each x.
#' @param x.lo,x.hi,y.lo,y.hi Limits.
#' @param n Number of steps along y.
#'
#' @return \code{c(x, y)}: the meeting point within the limits, or the
#'   closest point to a meeting when they do not meet there.
#'
#' @keywords internal
threshold.crossing <- function( fx, fy, x.lo, x.hi, y.lo, y.hi, n = 1024L ) {
    ys <- seq( y.lo, y.hi, length.out = n )
    g <- fy( fx( ys ) ) - ys
    neg <- g < 0
    change <- which( neg[ -n ] != neg[ -1L ] )
    if ( length( change ) ) {
        i <- change[ 1L ]
        denom <- g[ i ] - g[ i + 1L ]
        frac <- if ( denom != 0 ) g[ i ] / denom else 0
        y <- ys[ i ] + frac * ( ys[ i + 1L ] - ys[ i ] )
    } else {
        y <- ys[ which.min( abs( g ) ) ]
    }
    c( fx( y ), y )
}


#' Steps along a threshold function
#'
#' @title Threshold Steps
#'
#' @param f Threshold function (\code{\link{threshold.function}}).
#' @param a,b Ends on the other channel, in drawing order.
#' @param n Number of even steps.
#'
#' @return Values of the other channel from \code{a} to \code{b}: even
#'   steps plus the function's breaks between them.
#'
#' @keywords internal
threshold.steps <- function( f, a, b, n = ag.slope$curve.points ) {
    lo <- min( a, b )
    hi <- max( a, b )
    br <- attr( f, "breaks" ) %||% numeric( 0 )
    v <- sort( unique( c( seq( lo, hi, length.out = n ), br[ br > lo & br < hi ] ) ) )
    if ( a <= b ) v else rev( v )
}


#' Closed outline
#'
#' @title Closed Outline
#'
#' @param pts n x 2 matrix.
#'
#' @return \code{pts} with its first point repeated at the end (unless the
#'   last point already is the first, to within rounding).
#'
#' @keywords internal
closed.outline <- function( pts ) {
    if ( nrow( pts ) && max( abs( pts[ 1, ] - pts[ nrow( pts ), ] ) ) > 1e-12 )
        pts <- rbind( pts, pts[ 1, ] )
    unname( pts )
}


#' Outline of a 2dsep region with sloped thresholds
#'
#' @title Sloped Region Polygon
#'
#' @description
#' Shaped as \code{\link{region.polygon}}: one quadrant, a side, an L of
#' three quadrants, or two opposite quadrants traced through the crossing
#' of the thresholds, with the thresholds following their functions.
#'
#' @param region Character region.
#' @param fx Function: x threshold at each y.
#' @param fy Function: y threshold at each x.
#' @param x.lo,x.hi,y.lo,y.hi Display limits.
#'
#' @return Closed polygon (n x 2 matrix), or an empty matrix.
#'
#' @keywords internal
sloped.region.polygon <- function( region, fx, fy, x.lo, x.hi, y.lo, y.hi ) {
    quads <- region.quadrants( region )
    if ( length( quads ) == 0L ) return( matrix( numeric( 0 ), ncol = 2L ) )
    if ( length( quads ) == 4L ) return( rect.polygon( x.lo, x.hi, y.lo, y.hi ) )
    cr <- threshold.crossing( fx, fy, x.lo, x.hi, y.lo, y.hi )
    x.end <- c( `-` = x.lo, `+` = x.hi )
    y.end <- c( `-` = y.lo, `+` = y.hi )
    along.x <- function( y0, y1 ) { ys <- threshold.steps( fx, y0, y1 ); cbind( fx( ys ), ys ) }
    along.y <- function( x0, x1 ) { xs <- threshold.steps( fy, x0, x1 ); cbind( xs, fy( xs ) ) }
    quadrant <- function( q ) {
        xe <- x.end[[ substr( q, 2L, 2L ) ]]
        ye <- y.end[[ substr( q, 4L, 4L ) ]]
        closed.outline( rbind( along.x( cr[ 2 ], ye ), c( xe, ye ), along.y( xe, cr[ 1 ] ) ) )
    }
    if ( length( quads ) == 1L ) return( quadrant( quads ) )
    if ( length( quads ) == 2L ) {
        sx <- unique( substr( quads, 2L, 2L ) )
        sy <- unique( substr( quads, 4L, 4L ) )
        if ( length( sx ) == 1L ) {
            xe <- x.end[[ sx ]]
            return( closed.outline( rbind( along.x( y.lo, y.hi ), c( xe, y.hi ), c( xe, y.lo ) ) ) )
        }
        if ( length( sy ) == 1L ) {
            ye <- y.end[[ sy ]]
            return( closed.outline( rbind( along.y( x.lo, x.hi ), c( x.hi, ye ), c( x.lo, ye ) ) ) )
        }
        qa <- sort( quads, method = "radix" )
        return( rbind( quadrant( qa[ 1 ] ), quadrant( qa[ 2 ] ) ) )
    }
    missing <- setdiff( ag.quadrant.regions, quads )
    xm <- x.end[[ substr( missing, 2L, 2L ) ]]
    ym <- y.end[[ substr( missing, 4L, 4L ) ]]
    x.opp <- if ( xm == x.lo ) x.hi else x.lo
    y.opp <- if ( ym == y.lo ) y.hi else y.lo
    closed.outline( rbind( c( fx( ym ), ym ), c( x.opp, ym ), c( x.opp, y.opp ), c( xm, y.opp ),
                          along.y( xm, cr[ 1 ] ), along.x( cr[ 2 ], ym ) ) )
}


#' Outline of one side of a sloped 1dsep threshold
#'
#' @title Sloped Side Polygon
#'
#' @param knots Knots.
#' @param region \code{"above"} or \code{"below"}.
#' @param t.lo,t.hi Limits on the separation channel.
#' @param c.lo,c.hi Limits on the view channel.
#'
#' @return Closed polygon in (separation channel, view channel)
#'   coordinates.
#'
#' @keywords internal
sloped.side.polygon <- function( knots, region, t.lo, t.hi, c.lo, c.hi ) {
    cp <- curve.points( knots, c.lo, c.hi )
    edge <- if ( identical( region, "above" ) ) t.hi else t.lo
    n <- length( cp$c )
    closed.outline( rbind( cbind( cp$t, cp$c ), c( edge, cp$c[ n ] ), c( edge, cp$c[ 1L ] ) ) )
}


#' Upper boundary of the furthest-up population in one slice
#'
#' @title Rare Slice Boundary
#'
#' @description
#' For rare-population negatives: in one slice of the other channel, the
#' population whose density peak lies furthest up the separation channel
#' (peaks below \code{ag.slope$rare.peak} of the highest are ignored).  Its
#' boundary is the larger of its mirrored lower edge (2 x peak minus the
#' \eqn{2q} quantile of its events between the deepest density dip on its
#' left, above any lower peak, and the peak) and its own upper edge (the
#' \eqn{1 - 2q} quantile of its events between the peak and the first
#' density dip above it, at most \code{ag.slope$rare.skew} times the
#' mirrored edge's distance from the peak), so a stream that trails further
#' up than down stays negative.
#'
#' @param x Separation channel values of the slice.
#' @param q Tail fraction.
#'
#' @return Numeric, or \code{NULL} when the slice has too few such events.
#'
#' @keywords internal
rare.slice.boundary <- function( x, q ) {
    if ( !( diff( range( x ) ) > 0 ) ) return( NULL )
    k <- kde.grid( x )
    grid <- k$grid
    density <- k$density
    peaks <- find.peaks( density )
    if ( length( peaks ) == 0L ) peaks <- which.max( density )
    peaks <- peaks[ density[ peaks ] >= ag.slope$rare.peak * max( density[ peaks ] ) ]
    top <- max( peaks )
    left <- peaks[ peaks < top ]
    start <- if ( length( left ) ) max( left ) else 1L
    dips <- find.peaks( -density )
    below <- dips[ dips > start & dips < top ]
    valley <- if ( length( below ) ) grid[ below[ which.min( density[ below ] ) ] ]
        else if ( length( left ) ) grid[ start - 1L + which.min( density[ start:top ] ) ]
        else -Inf
    peak <- grid[ top ]
    half <- x[ x >= valley & x <= peak ]
    if ( length( half ) < ag.defaults$min.events ) return( NULL )
    mirrored <- 2 * peak - stats::quantile( half, min( 2 * q, 1 ), names = FALSE )
    above <- dips[ dips > top ]
    ceiling <- if ( length( above ) ) grid[ min( above ) ] else Inf
    ceiling <- min( ceiling, peak + ag.slope$rare.skew * ( mirrored - peak ) )
    upper <- x[ x >= peak & x <= ceiling ]
    if ( length( upper ) < ag.defaults$min.events ) return( mirrored )
    max( mirrored, stats::quantile( upper, max( 1 - 2 * q, 0 ), names = FALSE ) )
}


#' Fit a sloped threshold
#'
#' @title Fit Sloped Threshold
#'
#' @description
#' The positive boundary on the separation channel along the other plot
#' channel, as the mirror image of the negative population's lower edge.
#' The tail algorithm mirrors one lower edge of the negatives about their
#' peak to place one threshold; here the lower edge is traced along the
#' other channel instead, so the boundary opens wherever the negatives
#' spread (the trumpet that spillover spread draws) and drifts with them.
#' \enumerate{
#'   \item The negatives are the events below the straight threshold of
#'     \code{algorithm}.
#'   \item Their main body on the other channel, between its quantiles
#'     \code{slope.body} and 1 - \code{slope.body} (2\% to 98\%), is cut
#'     into \code{slope.slices} (20) slices of equal width.  In each slice
#'     with at least \code{slope.min.events} (50) negatives the lower edge
#'     is the \code{tail.fraction} quantile of the negatives.
#'   \item The traced edge is smoothed by LOWESS (over half the slices),
#'     extended past each end of the main body by 5\% of its width along
#'     its end slope, and flat beyond that.
#'   \item The edge is mirrored about the negatives' density peak:
#'     boundary = 2 x peak - edge.
#'   \item With \code{algorithm = "mixture"} the mirrored edge is shifted so
#'     that, at the negatives' median on the other channel, it equals the
#'     straight mixture threshold: the line keeps the traced shape but runs
#'     through the mixture's cut instead of just above the negatives.
#' }
#' With \code{slope.negatives = "rare"} (positives too rare to form a
#' population of their own, such as antigen-specific T cells beside a
#' stream of spillover from a bright marker on the other channel), the
#' slices are taken over all events and each slice's boundary comes from
#' \code{\link{rare.slice.boundary}}; the line is then smoothed and extended
#' as in step 3.  The gate's threshold factor nudges the whole line
#' afterwards (\code{\link{sloped.knots}}).
#'
#' @param values Separation channel values.
#' @param cond Other channel values.
#' @param algorithm Threshold algorithm of the straight threshold.
#' @param params Named list: \code{tail.fraction}, \code{axis.lo},
#'   \code{axis.hi}, \code{mixture.components}, \code{mixture.cut},
#'   \code{slope.negatives}, \code{slope.slices}, \code{slope.min.events},
#'   \code{slope.body}.
#'
#' @return List with \code{knots} (k x 2 matrix, or \code{NULL} when a
#'   straight threshold must be used) and \code{note} (why not).
#'
#' @keywords internal
fit.sloped.threshold <- function( values, cond, algorithm, params = list() ) {
    v <- as.numeric( values )
    c <- as.numeric( cond )
    ok <- is.finite( v ) & is.finite( c )
    v <- v[ ok ]
    c <- c[ ok ]
    min.events <- max( as.integer( params[[ "slope.min.events" ]] %||% ag.slope$min.events ),
                       ag.defaults$min.events )
    min.slices <- ag.slope$min.slices
    fail <- function( note ) list( knots = NULL, note = note )
    short <- sprintf( paste( "%d events are too few for a sloped threshold (at least %d negative",
                             "events needed); a straight threshold was used" ),
                      length( v ), min.slices * min.events )
    if ( length( v ) < min.slices * min.events ) return( fail( short ) )
    rare <- identical( params[[ "slope.negatives" ]] %||% ag.slope$negatives, "rare" )
    if ( rare ) {
        vn <- v
        cn <- c
    } else {
        calc <- crop.to.region( v,
            as.numeric( params[[ "axis.lo" ]] %||% default.axis.lo( algorithm ) ),
            as.numeric( params[[ "axis.hi" ]] %||% ag.defaults$axis.hi ) )
        t0 <- compute.threshold( if ( length( calc ) >= ag.defaults$min.events ) calc else v,
                                 algorithm, params )
        neg <- v < t0
        vn <- v[ neg ]
        cn <- c[ neg ]
        if ( length( vn ) < min.slices * min.events ) return( fail( short ) )
    }
    body <- min( max( as.numeric( params[[ "slope.body" ]] %||% ag.slope$body ), 0 ), 0.45 )
    lim <- stats::quantile( cn, c( body, 1 - body ), names = FALSE )
    lo <- lim[ 1 ]
    hi <- lim[ 2 ]
    if ( !( hi > lo ) )
        return( fail( paste( "the negative population does not spread along the other channel;",
                             "a straight threshold was used" ) ) )
    q <- min( max( as.numeric( params[[ "tail.fraction" ]] %||% ag.defaults$tail.fraction ), 0 ), 0.5 )
    k <- max( as.integer( params[[ "slope.slices" ]] %||% ag.slope$slices ), min.slices )
    edges <- seq( lo, hi, length.out = k + 1L )
    centres <- lower <- numeric( 0 )
    for ( j in seq_len( k ) ) {
        s <- cn >= edges[ j ] & ( if ( j < k ) cn < edges[ j + 1L ] else cn <= edges[ j + 1L ] )
        if ( sum( s ) < min.events ) next
        edge <- if ( rare ) rare.slice.boundary( vn[ s ], q )
                else stats::quantile( vn[ s ], q, names = FALSE )
        if ( is.null( edge ) ) next
        centres <- c( centres, stats::median( cn[ s ] ) )
        lower <- c( lower, edge )
    }
    if ( length( centres ) < min.slices )
        return( fail( sprintf( paste( "only %d slices of the negative population hold %d events",
                                      "(at least %d needed); a straight threshold was used" ),
                               length( centres ), min.events, min.slices ) ) )
    smooth <- stats::lowess( centres, lower, f = ag.slope$smooth.fraction, iter = 3L, delta = 0 )$y
    n <- length( centres )
    m <- min( 3L, n )
    end.slope <- function( i ) stats::cov( centres[ i ], smooth[ i ] ) / stats::var( centres[ i ] )
    slope.lo <- end.slope( seq_len( m ) )
    slope.hi <- end.slope( ( n - m + 1L ):n )
    reach <- ag.slope$extend * ( hi - lo )
    c.ext <- c( centres[ 1L ] - reach, centres, centres[ n ] + reach )
    l.ext <- c( smooth[ 1L ] - slope.lo * reach, smooth, smooth[ n ] + slope.hi * reach )
    boundary <- if ( rare ) l.ext else 2 * kde.mode( vn ) - l.ext
    if ( !rare && identical( algorithm, "mixture" ) )
        boundary <- boundary + t0 - stats::approx( c.ext, boundary, xout = stats::median( cn ),
                                                   rule = 2, ties = mean )$y
    list( knots = clean.knots( cbind( c.ext, boundary ) ), note = "" )
}


#' Close a rare-population boundary above its top knot
#'
#' @title Closed-off Knots
#'
#' @description
#' Adds one knot just above the top knot on the other channel (by a
#' millionth of the knots' range) at \code{top} +
#' \code{ag.slope$close.margin} x \code{span} on the separation channel,
#' past every event, so nothing above the top knot is positive and the
#' boundary turns horizontal there (as a gate drawn under a diagonal stream
#' does) instead of running on beside the stream's brightest, most variable
#' end.
#'
#' @param knots Knots.
#' @param top Upper limit of the separation channel.
#' @param span Axis span of the separation channel.
#'
#' @return Knots.
#'
#' @keywords internal
closed.off.knots <- function( knots, top, span ) {
    width <- diff( range( knots[ , 1 ] ) )
    if ( !( width > 0 ) ) width <- 1
    beyond <- top + ag.slope$close.margin * max( span, 0 )
    n <- nrow( knots )
    if ( knots[ n, 2 ] >= beyond ) return( knots )
    rbind( knots, c( knots[ n, 1 ] + 1e-6 * width, beyond ) )
}
