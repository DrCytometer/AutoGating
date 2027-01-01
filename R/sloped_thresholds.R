# sloped_thresholds.R
#
# Sloped thresholds, as in Honeychrome Automated Gating: a threshold whose
# value changes with the other plot channel (a 1dsep gate's view channel,
# the other marker of a 2dsep gate).
#
# The shape of a threshold is gate.param "boundary.shape" (1dsep) or
# "boundary.shape.x" / "boundary.shape.y" (2dsep): "straight" (default) or
# "sloped".  A sloped threshold follows the upper edge of the negative
# population along the other channel (see fit.sloped.threshold), so the
# boundary rises where spillover widens the negatives or lifts them, and
# never falls towards the bright end.  Boundary entries of a sloped
# threshold hold its knots as curve.x / curve.y: a k x 2 matrix of (value
# of the other channel, threshold there) in ascending order of the other
# channel, joined by straight lines and flat beyond the first and last
# knots; threshold.x / threshold.y then hold the first knot's threshold.
#
# Settings (gate.param; one value per gate, shared by both axes of a 2dsep
# gate): slope.negatives ("main"; "rare" for positives too rare to form
# a population of their own; "split" to threshold the cells negative and
# positive for the other channel's marker separately and join the two, see
# fit.split.threshold; "auto", the default of gates on two markers, for the
# same where both sides show the negatives, and along the gap between the two
# populations elsewhere; "gap" for a line along that gap everywhere, see
# least.density.path), slope.slices, slope.min.events, slope.body.
# Except with algorithm "tail", the line is moved so that it crosses the
# algorithm's straight threshold at the negatives' median on the other
# channel (the algorithms in ag.slope$anchored).

ag.boundary.shapes <- c( "straight", "sloped" )
ag.slope.negatives <- c( "main", "rare", "split", "auto", "gap" )

# Gates on two markers that get a "split" boundary: the marker with the sloped
# threshold, the marker that its cells are split on, and the algorithm of the
# cells below the split.  The other marker keeps its own, straight threshold:
# other is its algorithm where that is fixed, and with alone a drawn gate is
# converted without that threshold.  With on, only gates drawn on that cell type
# count.  With level, the line stays level below the split instead of falling to
# the edge of the negatives one level up: natural killer cells have passed a CD56
# threshold already, and the mixture on the CD16- ones parts dim from bright
# cells, not negative from positive ones.
ag.split.markers <- list(
    list( marker = "FOXP3", against = "CD127", algorithm = "mixture", other = "mixture" ),
    list( marker = "CD56",  against = "CD16",  algorithm = "mixture", on = "NK", level = TRUE ),
    list( marker = "CD3",   against = "CD27",  algorithm = "mixture", on = "B cell" ),
    list( marker = "CD123", against = "CD45",  algorithm = "blend", alone = TRUE ) )

# Markers whose threshold gets no default slope against another marker, because
# the cells positive for the other one carry less of the marker itself.  Memory
# B cells (CD27+) are dimmer for IgD than naive ones, so a threshold that rises
# with CD27 counts IgM+ memory cells as class-switched.  B cell subsets change
# CD24 together with CD38, and CD21 together with CD27, so the edge of the
# negatives along one of the pair is not the edge along the other.  CD303+
# plasmacytoid dendritic cells stand clear of the other dendritic cells, and differ
# from them in CD11c and CD123 as well, so a line that follows the negative cells
# leaves the gap.
ag.straight.markers <- list(
    list( marker = "IgD",  against = "CD27" ),
    list( marker = "CD38", against = "CD24" ),
    list( marker = "CD24", against = "CD38" ),
    list( marker = "CD21", against = "CD27" ),
    list( marker = "CD27", against = "CD21" ),
    list( marker = "CD303", against = "CD11c" ),
    list( marker = "CD303", against = "CD123" ),
    list( marker = "CD123", against = "CD303" ) )

# Pairs of markers whose thresholds both bend along the gap between the
# populations (slope.negatives "gap").  T cells lose CD62L as they gain CD44, so
# few of the cells low for CD62L are low for CD44 and none of the other lines fits.
ag.gap.markers <- list( c( "CD44", "CD62L" ) )

# Tracing: the main body of the negatives on the other channel runs between
# its quantiles body and 1 - body, cut into slices of equal width, joined
# until each has min.events negative events; at least min.slices slices are
# needed.  The negatives are found again below the traced line, in all
# passes times.  A slice with more than slice.events events is thinned to
# that many, evenly over its sorted values, and above the negatives'
# median on the other channel it counts only when at most slice.positives of
# all its events are positive: above the straight limit of the negatives by
# more than their spread.  The edge of a slice lies at most slice.shift times
# the negatives' spread from the edge of all negatives, and an anchored line at
# most line.fall times their spread below the straight threshold and
# slice.shift times above it.  The traced edge is smoothed by
# LOWESS over smooth.fraction of the slices, extended past each end of the
# main body by extend of its width along its end slope, and flat beyond that.
# Rare-population negatives:
# a density peak counts when it reaches rare.peak of the slice's highest
# peak; the population's own upper edge is looked for no further from its
# peak than rare.skew times the mirrored edge's distance; above its top
# knot the boundary closes off at close.margin of the separation channel's
# axis span past its upper limit.  Lines are drawn with curve.points points.
# With slope.negatives "auto" a split boundary also stays between line.fall
# times the negatives' spread below and auto.rise times above the straight
# threshold, and the negatives' peak above the split within auto.shift times it
# of the peak of all negatives.
# Split boundaries: the density peaks are found on at most density.events
# events, and the bend above the upper point is drawn by ease.points knots.
ag.slope <- list(
    body           = 0.02,
    slices         = 20L,
    min.events     = 50L,
    min.slices     = 4L,
    smooth.fraction = 0.5,
    extend         = 0.05,
    passes         = 3L,
    slice.events   = 500L,
    slice.positives = 0.35,
    slice.shift    = 2,
    line.fall      = 1,
    auto.rise      = 1.5,
    auto.shift     = 1,
    negatives      = "main",
    rare.peak      = 0.05,
    rare.skew      = 2,
    close.margin   = 0.05,
    curve.points   = 64L,
    density.events = 20000L,
    ease.points    = 12L,
    anchored       = c( "mixture", "robust_tail", "positive_tail", "blend" )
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


#' Line that never falls
#'
#' @title Rising Line
#'
#' @description
#' Weighted least-squares fit that nowhere decreases (isotonic regression).
#' Spillover and autofluorescence only add signal, so the negatives of one
#' marker do not reach higher where the cells carry less of the other.
#'
#' @param y Values in the order of the other channel.
#' @param size Number of events behind each value.
#'
#' @return Numeric vector as long as \code{y}.
#'
#' @keywords internal
rising.line <- function( y, size ) {
    times <- pmax( 1L, as.integer( round( size / min( size ) ) ) )
    stats::isoreg( rep( y, times ) )$yf[ cumsum( times ) ]
}


#' Part of the negatives' widening that a sloped threshold follows
#'
#' @title Spread Weight
#'
#' @description
#' A threshold at the negatives' upper edge moves with that edge.  One in the
#' middle of the gap between two separate populations moves half as far when
#' the negatives widen.  The weight of the spread is thus 1 for the tail
#' algorithms, and falls to 0.5 for the others as the populations separate
#' (by the mixture's weight in \code{\link{threshold.blend}}).
#'
#' @param x Separation channel values.
#' @param algorithm Threshold algorithm.
#'
#' @return Number from 0.5 to 1.
#'
#' @keywords internal
spread.weight <- function( x, algorithm ) {
    if ( !( algorithm %in% c( "mixture", "blend" ) ) || length( x ) < 20L ) return( 1 )
    1 - mixture.weight( fit.mixture( x, 2L ) ) / 2
}


#' Evenly thinned values
#'
#' @title Thinned Slice
#'
#' @param x Numeric vector.
#'
#' @return \code{x}, or \code{ag.slope$slice.events} of its sorted values at
#'   even steps when it is longer.
#'
#' @keywords internal
thinned.slice <- function( x ) {
    n <- ag.slope$slice.events
    if ( length( x ) <= n ) x else sort( x )[ round( seq( 1, length( x ), length.out = n ) ) ]
}


#' Edge of the negatives traced along the other channel
#'
#' @title Traced Line
#'
#' @param v Separation channel values of all events.
#' @param cond Other channel values.
#' @param limit Upper limit of the negatives at each event (\code{Inf} to
#'   take all events as negatives).
#' @param edge Function of the negatives' values in a slice, giving its edge
#'   or \code{NULL}.
#' @param params,min.events As in \code{\link{fit.sloped.threshold}}; a slice
#'   with fewer than \code{min.events} negatives is joined to the next.
#' @param rising Whether the line may not fall.  Below the negatives' median
#'   it then takes the lowest edge between a slice and the median, since a
#'   higher edge at the low end is made by positives (Tregs, FoxP3+ with
#'   little CD127), and above it the closest line that never falls
#'   (\code{\link{rising.line}}).
#' @param highest Values up to here are not counted as positives of a slice
#'   (slices above the negatives' median with mostly positives are left out).
#'
#' @return List with \code{c} (middles of the slices), \code{t} (the smoothed
#'   edge there) and \code{width} (of the main body on the other channel), or
#'   with \code{note}, why there is no line.
#'
#' @keywords internal
traced.line <- function( v, cond, limit, edge, params, min.events, rising = FALSE, highest = Inf ) {
    limit <- rep( limit, length.out = length( v ) )
    negative <- v < limit
    min.slices <- ag.slope$min.slices
    body <- min( max( as.numeric( params[[ "slope.body" ]] %||% ag.slope$body ), 0 ), 0.45 )
    lim <- stats::quantile( cond[ negative ], c( body, 1 - body ), names = FALSE )
    if ( !( lim[ 2L ] > lim[ 1L ] ) )
        return( list( note = paste( "the negative population does not spread along the other channel;",
                                    "a straight threshold was used" ) ) )
    centre <- stats::median( cond[ negative ] )
    k <- max( as.integer( params[[ "slope.slices" ]] %||% ag.slope$slices ), min.slices )
    slice <- findInterval( cond, seq( lim[ 1L ], lim[ 2L ], length.out = k + 1L ), rightmost.closed = TRUE )
    middles <- edges <- size <- numeric( 0 )
    s <- integer( 0 )
    for ( j in seq_len( k ) ) {
        s <- c( s, which( slice == j ) )
        low <- s[ negative[ s ] ]
        if ( length( low ) < min.events ) next
        counts <- stats::median( cond[ low ] ) <= centre || mean( v[ s ] > highest ) <= ag.slope$slice.positives
        e <- if ( counts ) edge( v[ low ] )
        if ( !is.null( e ) && is.finite( e ) ) {
            middles <- c( middles, stats::median( cond[ low ] ) )
            edges <- c( edges, e )
            size <- c( size, length( low ) )
        }
        s <- integer( 0 )
    }
    if ( length( middles ) < min.slices )
        return( list( note = sprintf( paste( "only %d slices of the negative population hold %d events",
                                             "(at least %d needed); a straight threshold was used" ),
                                      length( middles ), min.events, min.slices ) ) )
    smooth <- stats::lowess( middles, edges, f = ag.slope$smooth.fraction, iter = 3L, delta = 0 )$y
    smooth <- pmin( pmax( smooth, min( edges ) ), max( edges ) )
    if ( rising ) {
        lower <- middles <= centre
        smooth[ lower ] <- rev( cummin( rev( smooth[ lower ] ) ) )
        smooth <- rising.line( smooth, size )
    }
    list( c = middles, t = smooth, width = lim[ 2L ] - lim[ 1L ] )
}


#' Fit a sloped threshold
#'
#' @title Fit Sloped Threshold
#'
#' @description
#' The positive boundary on the separation channel along the other plot
#' channel: the robust tail of the negatives in each slice of that channel,
#' passing through the straight threshold of the gate's algorithm.
#' \enumerate{
#'   \item The negatives are the events below the straight threshold of
#'     \code{algorithm}, or below a 2-component mixture's where that is lower.
#'   \item Their main body on the other channel is cut into slices
#'     (\code{\link{traced.line}}).  The upper edge of a slice is its density
#'     peak plus the spread of its lower half reflected about that peak
#'     (\code{\link{negative.spread}}), out to \code{tail.fraction}.  For a
#'     mixture or blend the spread counts less the further apart the two
#'     populations are (\code{\link{spread.weight}}).  It lies
#'     at most two spreads from the edge of all negatives.  Slices with more
#'     than \code{ag.slope$slice.positives} positive cells above the negatives'
#'     median are left out: where two markers go together, their few events
#'     below the line are the lower end of the positives.
#'   \item The edge is smoothed by LOWESS, within the range of the slices'
#'     edges, and may not fall towards higher values of the other channel (\code{\link{rising.line}}).
#'   \item The negatives are taken again as the events below this line, and
#'     the line is traced again (three passes in all), so positive cells
#'     found at one end only do not lift it.
#'   \item It is extended past each end of the main body by 5% of its width
#'     along its end slope, and flat beyond that.
#'   \item With \code{algorithm = "mixture"}, \code{"robust_tail"},
#'     \code{"positive_tail"} or \code{"blend"} the line is shifted so that,
#'     at the negatives' median on the other channel, it equals the straight
#'     threshold.  It lies at most one
#'     spread below and two above that threshold.  With \code{"tail"} it stays
#'     where it was traced.
#' }
#' With \code{slope.negatives = "rare"} (positives too rare to form a
#' population of their own, such as antigen-specific T cells beside a
#' stream of spillover from a bright marker on the other channel), the
#' slices are taken over all events and each slice's boundary comes from
#' \code{\link{rare.slice.boundary}}; the line is then smoothed and extended
#' as in steps 3 and 5, and may fall.  With \code{slope.negatives = "split"}
#' or \code{"auto"} the boundary comes from \code{\link{fit.split.threshold}} instead.  The gate's
#' threshold factor nudges the whole line
#' afterwards (\code{\link{sloped.knots}}).
#'
#' @param values Separation channel values.
#' @param cond Other channel values.
#' @param algorithm Threshold algorithm of the straight threshold.
#' @param params Named list: \code{tail.fraction}, \code{axis.lo},
#'   \code{axis.hi}, \code{mixture.components}, \code{mixture.cut},
#'   \code{slope.negatives}, \code{slope.slices}, \code{slope.min.events},
#'   \code{slope.body}; for a split boundary also \code{slope.zero} and
#'   \code{slope.above}.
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
    if ( isTRUE( params[[ "slope.negatives" ]] %in% c( "split", "auto" ) ) )
        return( fit.split.threshold( v, c, algorithm, params ) )
    min.events <- max( as.integer( params[[ "slope.min.events" ]] %||% ag.slope$min.events ),
                       ag.defaults$min.events )
    min.slices <- ag.slope$min.slices
    fail <- function( note ) list( knots = NULL, note = note )
    short <- sprintf( paste( "%d events are too few for a sloped threshold (at least %d negative",
                             "events needed); a straight threshold was used" ),
                      length( v ), min.slices * min.events )
    if ( length( v ) < min.slices * min.events ) return( fail( short ) )
    q <- min( max( as.numeric( params[[ "tail.fraction" ]] %||% ag.defaults$tail.fraction ), 0 ), 0.5 )
    rare <- identical( params[[ "slope.negatives" ]] %||% ag.slope$negatives, "rare" )
    if ( rare ) {
        line <- traced.line( v, c, Inf, function( x ) rare.slice.boundary( x, q ), params, min.events )
    } else {
        calc <- crop.to.region( v,
            as.numeric( params[[ "axis.lo" ]] %||% default.axis.lo( algorithm ) ),
            as.numeric( params[[ "axis.hi" ]] %||% ag.defaults$axis.hi ) )
        if ( length( calc ) < ag.defaults$min.events ) calc <- v
        t0 <- compute.threshold( calc, algorithm, params )
        z <- spread.weight( v, algorithm ) * stats::qnorm( 1 - max( q, 1e-12 ) )
        upper.edge <- function( x ) {
            x <- thinned.slice( x )
            peak <- kde.mode( x )
            if ( sum( x <= peak ) >= 20L ) peak + z * negative.spread( x, peak )
        }
        near <- function( x ) {
            e <- upper.edge( x )
            if ( is.null( e ) || is.null( whole ) ) return( e )
            min( max( e, whole - ag.slope$slice.shift * spread ), whole + ag.slope$slice.shift * spread )
        }
        limit <- min( t0, if ( length( calc ) >= 20L ) threshold.mixture( calc ) )
        low <- thinned.slice( v[ v < limit ] )
        spread <- if ( length( low ) >= 20L ) negative.spread( low, kde.mode( low ) ) else Inf
        highest <- limit + spread
        whole <- if ( is.finite( spread ) ) upper.edge( low )
        for ( pass in seq_len( ag.slope$passes ) ) {
            neg <- v < limit
            if ( sum( neg ) < min.slices * min.events ) {
                if ( pass == 1L ) return( fail( short ) ) else break
            }
            next.line <- traced.line( v, c, limit, near, params, min.events, rising = TRUE,
                                      highest = highest )
            if ( is.null( next.line$c ) ) {
                if ( pass == 1L ) line <- next.line
                break
            }
            line <- next.line
            middle <- stats::median( c[ neg ] )
            limit <- stats::approx( line$c, line$t, xout = c, rule = 2, ties = mean )$y
        }
    }
    if ( is.null( line$c ) ) return( fail( line$note ) )
    centres <- line$c
    smooth <- line$t
    n <- length( centres )
    m <- min( 3L, n )
    end.slope <- function( i ) stats::cov( centres[ i ], smooth[ i ] ) / stats::var( centres[ i ] )
    reach <- ag.slope$extend * line$width
    c.ext <- c( centres[ 1L ] - reach, centres, centres[ n ] + reach )
    boundary <- c( smooth[ 1L ] - end.slope( seq_len( m ) ) * reach, smooth,
                   smooth[ n ] + end.slope( ( n - m + 1L ):n ) * reach )
    # Rounding can leave a flat stretch falling by a last digit.
    if ( !rare ) boundary <- cummax( boundary )
    if ( !rare && algorithm %in% ag.slope$anchored ) {
        boundary <- boundary + t0 - stats::approx( c.ext, boundary, xout = middle,
                                                   rule = 2, ties = mean )$y
        if ( is.finite( spread ) )
            boundary <- pmin( pmax( boundary, t0 - ag.slope$line.fall * spread ),
                              t0 + ag.slope$slice.shift * spread )
    }
    list( knots = clean.knots( cbind( c.ext, boundary ) ), note = "" )
}


#' Fit a boundary on the two sides of another marker
#'
#' @title Fit Split Threshold
#'
#' @description
#' The positive boundary of one marker (FOXP3) on cells that are negative and
#' cells that are positive for another (CD127), joined into one line that
#' never falls towards higher values of the other marker:
#' \enumerate{
#'   \item A 2-component mixture on the other channel splits the cells.
#'   \item The threshold of the cells below the split comes from
#'     \code{algorithm}, that of the cells above it from their robust tail,
#'     where that is higher.  Most cells below the split can be positive
#'     (their density peak is above the robust tail of the others), as for
#'     naive B cells.  The few negative cells are then hidden, and the
#'     threshold lies between the negative peak of the cells above the split
#'     and that positive peak, equally many spreads from both; the spreads are
#'     those of the negatives' lower and the positives' upper half.
#'   \item Each threshold is placed where its cells are densest on the other
#'     channel, since most of the cells it was calculated on lie there, and
#'     the two points are joined by a straight line.
#'   \item Below the lower point the line falls gently to the robust tail of
#'     the cells below the split one level up in the hierarchy
#'     (\code{slope.above}), which it reaches at the other channel's zero, and
#'     is flat below zero.  It is flat from the lower point on when
#'     that tail is not lower, when the cells below the split are themselves at
#'     zero (closer than one spread), when the zero or the population above
#'     is not known, or with \code{slope.level}.
#'   \item Above the upper point the slope eases off to flat, within one
#'     spread of the negatives (\code{\link{negative.spread}}).
#' }
#' With \code{slope.negatives = "auto"} the boundary follows the gap between the
#' two populations instead (\code{\link{least.density.path}}), in three cases.  One side
#' has too few cells.  The robust tail above the split
#' is lower than the threshold below it, so that the boundary would have to
#' fall.  Or the cells above the split do not show the negatives: their density
#' peak is above the straight threshold (two markers of the same cells, such as
#' CD19 and CD20) or more than \code{ag.slope$auto.shift} spreads of the negatives
#' from the peak of all negatives, or one of the two points lies more than
#' \code{ag.slope$line.fall} spreads below or \code{ag.slope$auto.rise} above
#' the straight threshold.
#' In all cases, the line is lower beside the cells negative for both markers
#' (\code{\link{lower.beside.negatives}}).
#'
#' With \code{slope.negatives = "split"} the brightest and dimmest events are not left out unless
#' \code{quantile.trim}, \code{axis.lo} or \code{axis.hi} is set: the positive cells of
#' a fraction can be so few that they are a good part of the brightest 0.1%.
#'
#' @param values Separation channel values.
#' @param cond Other channel values.
#' @param algorithm Threshold algorithm of the cells below the split.
#' @param params Named list: \code{tail.fraction}, \code{axis.lo},
#'   \code{axis.hi}, \code{mixture.components}, \code{mixture.cut},
#'   \code{slope.min.events} (fewest events on each side), \code{slope.zero}
#'   (zero of the other channel in display units), \code{slope.level}
#'   (\code{TRUE} for a line that stays level below the lower point, for a
#'   threshold between dim and bright cells) and \code{slope.above}
#'   (matrix of separation and other channel values, the events of the
#'   population above the gate's parent).  \code{\link{sloped.knots}} sets the
#'   last two.
#'
#' @return As \code{\link{fit.sloped.threshold}}.
#'
#' @keywords internal
fit.split.threshold <- function( values, cond, algorithm, params = list() ) {
    min.events <- max( as.integer( params[[ "slope.min.events" ]] %||% ag.slope$min.events ),
                       ag.defaults$min.events )
    split <- if ( length( cond ) ) threshold.mixture( cond ) else NA_real_
    low <- cond < split
    n <- c( sum( low, na.rm = TRUE ), sum( !low, na.rm = TRUE ) )
    auto <- identical( params[[ "slope.negatives" ]], "auto" )
    if ( auto ) {
        calc <- crop.to.region( values, as.numeric( params[[ "axis.lo" ]] %||% default.axis.lo( algorithm ) ),
                                as.numeric( params[[ "axis.hi" ]] %||% ag.defaults$axis.hi ) )
        straight <- compute.threshold( if ( length( calc ) < ag.defaults$min.events ) values else calc, algorithm, params )
    }
    tail.fraction <- as.numeric( params[[ "tail.fraction" ]] %||% ag.defaults$tail.fraction )
    beside <- function( fit ) {
        fit$knots <- lower.beside.negatives( fit$knots, values, cond, straight, split, tail.fraction, min.events )
        fit
    }
    if ( min( n ) < min.events && auto ) return( beside( least.density.path( values, cond, straight ) ) )
    if ( min( n ) < min.events )
        return( list( knots = NULL, note = sprintf(
            paste( "%d and %d events on the two sides of the other marker are too few for a",
                   "sloped threshold (at least %d each); a straight threshold was used" ),
            n[ 1L ], n[ 2L ], min.events ) ) )
    below <- crop.to.region( values[ low ], as.numeric( params[[ "axis.lo" ]] %||% 0 ),
                             as.numeric( params[[ "axis.hi" ]] %||% 1 ) )
    if ( length( below ) < ag.defaults$min.events ) below <- values[ low ]
    t.low <- compute.threshold( below, algorithm, params )
    t.high <- threshold.robust.tail( values[ !low ], tail.fraction )
    negatives <- kde.mode( values[ !low ] )
    positives <- kde.mode( values[ low ] )
    if ( positives > t.high ) {
        below <- negative.spread( values[ !low ], negatives )
        above <- negative.spread( -values[ low ], -positives )
        t.low <- min( t.high, negatives + ( positives - negatives ) * below / ( below + above ) )
    }
    rises <- t.high >= t.low
    t.high <- max( t.high, t.low )
    if ( auto ) {
        dim <- values[ values < straight ]
        middle <- if ( length( dim ) ) kde.mode( dim ) else NA_real_
        spread <- if ( length( dim ) >= 20L ) negative.spread( dim, middle ) else NA_real_
        shown <- negatives < straight && abs( negatives - middle ) <= ag.slope$auto.shift * spread &&
            t.low >= straight - ag.slope$line.fall * spread && t.high <= straight + ag.slope$auto.rise * spread
        if ( !isTRUE( shown && rises ) ) return( beside( least.density.path( values, cond, straight ) ) )
    }
    c.low <- densest.value( cond[ low ] )
    c.high <- densest.value( cond[ !low ] )
    slope <- ( t.high - t.low ) / ( c.high - c.low )
    knots <- rbind( c( c.low, t.low ), c( c.high, t.high ) )

    zero <- params[[ "slope.zero" ]]
    above <- params[[ "slope.above" ]]
    if ( !isTRUE( params[[ "slope.level" ]] ) && has.value( zero ) && is.matrix( above ) && c.low - zero > negative.spread( cond[ low ], c.low ) ) {
        above <- above[ is.finite( above[ , 1L ] ) & is.finite( above[ , 2L ] ) & above[ , 2L ] < split, 1L ]
        if ( length( above ) >= min.events )
            knots <- rbind( c( zero, min( threshold.robust.tail( above, tail.fraction ), t.low ) ), knots )
    }
    rise <- negative.spread( values, kde.mode( values ) )
    if ( slope > 0 && is.finite( rise ) && rise > 0 ) {
        # Four times the distance in which the slope alone would rise by one
        # spread: the line has come within 2% of its final height there.
        along <- seq( 0, 4, length.out = ag.slope$ease.points + 1L )[ -1L ]
        knots <- rbind( knots, cbind( c.high + along * rise / slope, t.high + rise * ( 1 - exp( -along ) ) ) )
    }
    fit <- list( knots = clean.knots( knots ), note = "" )
    if ( auto ) beside( fit ) else fit
}


#' Lower threshold for the cells negative for the other marker
#'
#' @title Lower Beside Negatives
#'
#' @description
#' The cells negative for the other marker carry none of its spillover spread, so
#' their negatives reach less far up than those of all cells: CD4- CD8- T cells end
#' well below the CD8 T cells on CD4.  Each marker has one cut for all cells, which
#' tells the two sides of the other marker apart.  On the side negative for the
#' other marker, the threshold is then the robust tail of the cells negative for both,
#' where that is lower than the line.  Unlike in \code{\link{threshold.robust.tail}}, the
#' tail is always measured from their highest density peak, since a few dimmer cells
#' can form a small peak below it.  From the densest place of these cells on the other channel
#' the line bends up, and it joins the line as it was at the cut of the other
#' marker.
#'
#' @param knots Knots of the sloped threshold, or \code{NULL}.
#' @inheritParams fit.split.threshold
#' @param straight Cut of the marker on all cells.
#' @param split Cut of the other marker on all cells.
#' @param tail.fraction Tail fraction.
#' @param min.events Fewest cells negative for both markers.
#'
#' @return Knots with the line as it was in a third column
#'   (\code{\link{shift.knots}}), or unchanged with too few cells negative for both
#'   markers or a tail that is not lower.
#'
#' @keywords internal
lower.beside.negatives <- function( knots, values, cond, straight, split, tail.fraction, min.events ) {
    both <- which( values < straight & cond < split )
    if ( is.null( knots ) || length( both ) < min.events ) return( knots )
    peak <- kde.mode( values[ both ] )
    level <- peak + stats::qnorm( 1 - min( max( tail.fraction, 1e-12 ), 0.5 ) ) * negative.spread( values[ both ], peak )
    start <- kde.mode( cond[ both ] )
    if ( !isTRUE( level < curve.values( knots, start ) && start < split ) ) return( knots )
    share <- seq( 0, 1, length.out = ag.slope$ease.points + 1L )
    at <- start + share * ( split - start )
    line <- curve.values( knots, at )
    weight <- share^2 * ( 3 - 2 * share )
    as.it.was <- knots[ , c( 1L, 2L, 2L ), drop = FALSE ]
    rbind( as.it.was[ knots[ , 1L ] < start & knots[ , 2L ] < level, , drop = FALSE ],
           cbind( at, pmin( line, level ) * ( 1 - weight ) + line * weight, line, deparse.level = 0 ),
           as.it.was[ knots[ , 1L ] > split, , drop = FALSE ] )
}


#' Move a sloped threshold
#'
#' @title Shift Knots
#'
#' @description
#' Backgating moves a threshold that cuts into a population.  Where a line was
#' lowered beside the cells negative for both markers
#' (\code{\link{lower.beside.negatives}}), a move up first takes that back: the rest of
#' the line keeps its place until the lowered part has reached it.
#'
#' @param knots Knots, with the line before it was lowered in a third column if it was.
#' @param shift Move.
#'
#' @return Knots in two columns.
#'
#' @keywords internal
shift.knots <- function( knots, shift ) {
    if ( ncol( knots ) < 3L || shift <= 0 ) return( cbind( knots[ , 1L ], knots[ , 2L ] + shift ) )
    lowered <- max( knots[ , 3L ] - knots[ , 2L ] )
    cbind( knots[ , 1L ], pmin( knots[ , 3L ], knots[ , 2L ] + shift ) + max( 0, shift - lowered ) )
}


#' Share of events trimmed from each end of a channel
#'
#' @title Trim Quantile
#'
#' @param gate.param Gate parameters.
#'
#' @return \code{quantile.trim}, by default 0 for a split boundary
#'   (\code{\link{fit.split.threshold}}) and \code{ag.defaults$quantile.trim}
#'   otherwise.
#'
#' @keywords internal
trim.quantile <- function( gate.param ) {
    as.numeric( gate.param[[ "quantile.trim" ]] %||%
        if ( identical( gate.param[[ "slope.negatives" ]], "split" ) ) 0 else ag.defaults$quantile.trim )
}


#' Value at which events are densest
#'
#' @title Densest Value
#'
#' @param x Numeric vector.
#'
#' @return Position of the highest point of the density of \code{x} (bandwidth
#'   by Sheather and Jones) within the range of \code{x}, on at most
#'   \code{ag.slope$density.events} evenly spaced order statistics.
#'
#' @keywords internal
densest.value <- function( x ) {
    limits <- range( x )
    if ( limits[ 1L ] == limits[ 2L ] ) return( limits[ 1L ] )
    if ( length( x ) > ag.slope$density.events )
        x <- sort( x )[ round( seq( 1, length( x ), length.out = ag.slope$density.events ) ) ]
    d <- tryCatch( stats::density( x, bw = "SJ", n = 1024L, from = limits[ 1L ], to = limits[ 2L ] ),
                   error = function( e ) stats::density( x, n = 1024L, from = limits[ 1L ], to = limits[ 2L ] ) )
    d$x[ which.max( d$y ) ]
}


#' Split boundary that a gate on two markers gets
#'
#' @title Find Split Rule
#'
#' @param gate.def Threshold gate definition.
#' @param type Cell type of the gate's parent, or of the nearest population
#'   above it that is recognised.
#' @param channel.map Named list channel -> marker; channels missing from it
#'   are read as marker names.
#'
#' @return \code{NULL}, or the entry of \code{ag.split.markers} that the gate is
#'   drawn on, with \code{axis}: the axis of its sloped marker.  A 1dsep gate
#'   counts when that marker is the one it separates.
#'
#' @keywords internal
find.split.rule <- function( gate.def, type = NA_character_, channel.map = list() ) {
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) ) return( NULL )
    marker.of <- function( ch ) plain.marker( as.character( channel.map[[ ch ]] %||% ch ) )
    for ( axis in threshold.axes( gate.def ) ) {
        channels <- c( axis.channel( gate.def, axis ), condition.channel( gate.def, axis ) )
        if ( length( channels ) != 2L ) next
        for ( rule in ag.split.markers )
            if ( marker.of( channels[ 1L ] ) == plain.marker( rule$marker ) &&
                 marker.of( channels[ 2L ] ) == plain.marker( rule$against ) &&
                 ( is.null( rule$on ) || rule$on %in% type ) )
                return( c( rule, list( axis = axis ) ) )
    }
    NULL
}


#' Give a gate a split boundary
#'
#' @title Split Boundary Definition
#'
#' @param gate.def Gate definition.
#' @param rule Result of \code{\link{find.split.rule}}.
#'
#' @return The definition with a split boundary on the rule's axis and a straight
#'   threshold on the other, where no shape is set, and the rule's algorithms
#'   (\code{algorithm}, and \code{other} for the other axis) where none is set.
#'
#' @keywords internal
give.split.boundary <- function( gate.def, rule ) {
    gp <- gate.def$gate.param %||% list()
    two <- identical( gate.def$gate.type, "2dsep" )
    for ( a in threshold.axes( gate.def ) ) {
        if ( two && !has.value( gp[[ paste0( "algorithm.", a ) ]] ) )
            gp[[ paste0( "algorithm.", a ) ]] <- if ( a == rule$axis ) rule$algorithm else rule$other
        key <- boundary.shape.key( gate.def, a )
        if ( is.null( gp[[ key ]] ) )
            gp[[ key ]] <- if ( a == rule$axis ) "sloped" else "straight"
    }
    if ( is.null( gp$slope.negatives ) ) gp$slope.negatives <- "split"
    if ( isTRUE( rule$level ) && is.null( gp$slope.level ) ) gp$slope.level <- TRUE
    gate.def$gate.param <- gp
    gate.def
}


#' Give a gate on two markers its default slopes
#'
#' @title Default Slopes
#'
#' @param gate.def Gate definition.
#' @param channel.map As in \code{\link{find.split.rule}}.
#'
#' @return The definition with the shape "sloped" on each threshold axis that is
#'   seen against another marker, where no shape is set, and
#'   \code{slope.negatives} "auto" where it is not set ("gap" for both thresholds of
#'   the pairs in \code{ag.gap.markers}).  Scatter channels, and a
#'   threshold calculated on one side of the other (\code{within.x},
#'   \code{within.y}), stay straight, and so do the pairs in
#'   \code{ag.straight.markers}.
#'
#' @keywords internal
give.slopes <- function( gate.def, channel.map = list() ) {
    marker.of <- function( ch ) plain.marker( as.character( channel.map[[ ch ]] %||% ch ) )
    kept.straight <- function( ch ) any( vapply( ag.straight.markers, function( p )
        marker.of( ch[ 1L ] ) == plain.marker( p$marker ) && marker.of( ch[ 2L ] ) == plain.marker( p$against ), logical( 1 ) ) )
    gp <- gate.def$gate.param %||% list()
    given <- FALSE
    if ( identical( gate.def$gate.type, "2dsep" ) && is.null( gp$slope.negatives ) ) {
        markers <- marker.of( gate.def$gate.marker.x )
        markers[ 2L ] <- marker.of( gate.def$gate.marker.y )
        if ( any( vapply( ag.gap.markers, function( p ) setequal( markers, plain.marker( p ) ), logical( 1 ) ) ) ) {
            for ( key in c( "boundary.shape.x", "boundary.shape.y" ) ) if ( is.null( gp[[ key ]] ) ) gp[[ key ]] <- "sloped"
            gp$slope.negatives <- "gap"
            gate.def$gate.param <- gp
            return( gate.def )
        }
    }
    for ( a in threshold.axes( gate.def ) ) {
        channels <- c( axis.channel( gate.def, a ), condition.channel( gate.def, a ) )
        key <- boundary.shape.key( gate.def, a )
        if ( length( channels ) != 2L || any( fj.is.scatter( channels ) ) || !is.null( gp[[ key ]] ) ||
             nzchar( gp[[ paste0( "within.", a ) ]] %||% "" ) || kept.straight( channels ) ) next
        gp[[ key ]] <- "sloped"
        given <- TRUE
    }
    if ( given && is.null( gp$slope.negatives ) ) gp$slope.negatives <- "auto"
    gate.def$gate.param <- gp
    gate.def
}


#' Let a viability threshold rise with side scatter
#'
#' @title Slope Along Side Scatter
#'
#' @description
#' Large and granular cells take up more of a viability dye than small ones, so
#' a straight threshold that leaves out small dead cells also leaves out living
#' monocytes and granulocytes.  The threshold follows the upper edge of the
#' living cells along side scatter instead.
#'
#' @param gate.def Definition of a gate on one marker.
#' @param side.scatter Names of the side scatter area channels.
#'
#' @return The definition with the first of these channels as the second one and
#'   a sloped threshold; unchanged without such a channel, or when the gate
#'   already has a second channel or a shape.
#'
#' @keywords internal
slope.along.scatter <- function( gate.def, side.scatter ) {
    if ( length( side.scatter ) == 0L || !identical( gate.def$gate.type, "1dsep" ) ||
         has.value( gate.def$gate.marker.y ) || !is.null( gate.def$gate.param$boundary.shape ) ) return( gate.def )
    gate.def$gate.marker.y <- side.scatter[ 1L ]
    gate.def$gate.param$boundary.shape <- "sloped"
    gate.def$gate.param$slope.negatives <- "main"
    gate.def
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
