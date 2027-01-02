# transform.R
#
# Gating-ML 2.0 scale transformations used for display and gating:
# linear (flin), logicle (flogicle) and logarithmic (flog). Every transform
# maps raw intensities onto a common display scale on which the top of the
# instrument range (T) is 1, the same scale as Honeychrome and FlowKit, so
# gate boundaries are portable between the two.
#
# Transform parameters are kept as a named list per channel:
#   id         0 = linear, 1 = logicle, 2 = log, NULL = identity (e.g. time)
#   scale.t    T, top of the data range in raw units
#   linear.a   A of flin (offset)
#   logicle.w  W of flogicle (linearisation width, decades)
#   logicle.m  M of flogicle (decades of the full display)
#   logicle.a  A of flogicle (additional negative decades)
#   log.m      M of flog (decades)
#
# The logicle transform is AutoSpectral::biexp.transform() (Parks, Roederer
# & Moore, Cytometry A 2006) with channelRange = 1, which puts it on the
# Gating-ML 0 to 1 scale: T = maxValue, M = pos, W = log10(-widthBasis) / 2.
# biexp.transform() supports A = 0 only; a logicle with A != 0 stops with
# its error message.


#' Build forward and inverse functions for one channel transform
#'
#' @title Make a Channel Transform
#'
#' @description
#' Returns the forward (raw to display) and inverse (display to raw)
#' functions for a Gating-ML 2.0 linear, logicle or log transform, or the
#' identity when \code{params} is \code{NULL} or has no recognised
#' \code{id}.
#'
#' @param params Named list of transform parameters (see the file header of
#'   \code{transform.R}): \code{id}, \code{scale.t}, and \code{linear.a},
#'   \code{logicle.w}/\code{logicle.m}/\code{logicle.a} or \code{log.m}.
#'
#' @return A list with elements \code{forward} and \code{inverse}, each a
#'   vectorised function of a numeric vector.
#'
#' @seealso \code{\link{read.transformation}},
#'   \code{\link[AutoSpectral]{biexp.transform}}
#'
#' @importFrom AutoSpectral biexp.transform
#'
#' @keywords internal
make.transform <- function( params ) {

    identity.fn <- function( x ) x
    id <- if ( is.null( params ) ) NULL else params$id

    if ( is.null( id ) || !( id %in% 0:2 ) )
        return( list( forward = identity.fn, inverse = identity.fn ) )

    t.top <- as.numeric( params$scale.t )
    stopifnot( length( t.top ) == 1L, t.top > 0 )

    if ( id == 0 ) {
        a <- as.numeric( params$linear.a %||% 0 )
        return( list(
            forward = function( x ) ( x + a ) / ( t.top + a ),
            inverse = function( y ) y * ( t.top + a ) - a
        ) )
    }

    if ( id == 2 ) {
        m <- as.numeric( params$log.m )
        return( list(
            forward = function( x ) suppressWarnings( log10( x / t.top ) / m + 1 ),
            inverse = function( y ) t.top * 10^( ( y - 1 ) * m )
        ) )
    }

    w <- as.numeric( params$logicle.w )
    logicle.args <- list( channelRange = 1, maxValue = t.top,
        pos = as.numeric( params$logicle.m ),
        neg = as.numeric( params$logicle.a %||% 0 ),
        widthBasis = -10^( 2 * w ) )
    list(
        forward = do.call( biexp.transform, c( logicle.args, inverse = FALSE ) ),
        inverse = do.call( biexp.transform, c( logicle.args, inverse = TRUE ) )
    )
}


#' Convert FlowJo biexponential settings to Gating-ML logicle parameters
#'
#' @title FlowJo Biex to Logicle Parameters
#'
#' @description
#' Converts FlowJo-style biex settings (the arguments of
#' \code{\link[AutoSpectral]{biexp.transform}}) to Gating-ML logicle
#' parameters: T = \code{max.range}, M = \code{pos}, A = \code{neg} and
#' W = \eqn{\log_{10}(-\mathrm{width}) / 2}, on the 0 to 1 display scale
#' instead of \code{length} channels.
#'
#' @param max.range,pos,neg,width FlowJo biex settings (as in the legacy
#'   transformation CSV).
#'
#' @return Named list of logicle transform parameters.
#'
#' @keywords internal
flowjo.biex.to.logicle <- function( max.range, pos, neg, width ) {
    w <- if ( width < 0 ) log10( -width ) / 2 else 0
    list( id = 1L, scale.t = max.range, logicle.w = w,
          logicle.m = pos, logicle.a = neg )
}


#' Test whether two channel transforms are the same
#'
#' @title Same Transform
#'
#' @param a,b Transform parameter lists (see \code{\link{make.transform}}).
#' @param tol Relative tolerance for numeric parameters.
#'
#' @return \code{TRUE} when every parameter matches (display limits are
#'   ignored); \code{FALSE} when either list is empty.
#'
#' @keywords internal
same.transform <- function( a, b, tol = 1e-9 ) {
    if ( length( a ) == 0L || length( b ) == 0L )
        return( FALSE )
    for ( key in c( "id", "scale.t", "linear.a", "logicle.w", "logicle.m",
                    "logicle.a", "log.m" ) ) {
        va <- a[[ key ]]
        vb <- b[[ key ]]
        if ( is.numeric( va ) && is.numeric( vb ) && length( va ) == 1L && length( vb ) == 1L ) {
            if ( abs( va - vb ) > tol * max( 1, abs( va ) ) )
                return( FALSE )
        } else if ( !identical( va, vb ) ) {
            return( FALSE )
        }
    }
    TRUE
}


#' Add points along polygon edges
#'
#' @title Densify Polygon
#'
#' @description
#' Inserts evenly spaced points along each edge, so that a polygon keeps its
#' shape when its vertices are moved to a different (non-linear) axis
#' transform.
#'
#' @param coords Polygon vertices (n x 2 matrix).
#' @param points.per.edge Pieces each edge is cut into.
#' @param max.spacing When given, an edge is cut only into as many pieces
#'   (up to \code{points.per.edge}) as keep them no longer than this, so a
#'   polygon whose edges are already short gains no points and repeated
#'   conversions do not multiply its vertices.
#'
#' @return Matrix of the vertices with the added points.
#'
#' @keywords internal
densify.polygon <- function( coords, points.per.edge = 64L, max.spacing = NULL ) {
    n <- nrow( coords )
    if ( n < 2L )
        return( coords )
    pieces <- rep( as.integer( points.per.edge ), n - 1L )
    if ( !is.null( max.spacing ) && max.spacing > 0 ) {
        len <- sqrt( rowSums( ( coords[ -1L, , drop = FALSE ] - coords[ -n, , drop = FALSE ] )^2 ) )
        pieces <- pmin( pieces, pmax( 1L, as.integer( ceiling( len / max.spacing ) ) ) )
    }
    idx <- rep( seq_len( n - 1L ), times = pieces )
    t <- unlist( lapply( pieces, function( k ) ( seq_len( k ) - 1 ) / k ) )
    a <- coords[ idx, , drop = FALSE ]
    b <- coords[ idx + 1L, , drop = FALSE ]
    unname( rbind( a + t * ( b - a ), coords[ n, , drop = FALSE ] ) )
}


#' Drop polygon vertices that do not change its outline
#'
#' @title Simplify Polygon
#'
#' @description
#' Drops the vertices of a closed polygon that lie within \code{tolerance}
#' of the straight line through the vertices kept on either side of them
#' (Douglas-Peucker).  The outline moves by at most \code{tolerance}; the
#' first and last vertex are kept, so a closed polygon stays closed.
#'
#' @param coords Polygon vertices (n x 2 matrix).
#' @param tolerance Largest distance of a dropped vertex from the outline.
#'
#' @return Matrix of the kept vertices.
#'
#' @keywords internal
simplify.polygon <- function( coords, tolerance ) {
    n <- nrow( coords )
    if ( n < 4L )
        return( coords )
    keep <- logical( n )
    keep[ c( 1L, n ) ] <- TRUE
    split <- which.max( sqrt( ( coords[ , 1 ] - coords[ 1, 1 ] )^2 + ( coords[ , 2 ] - coords[ 1, 2 ] )^2 ) )
    keep[ split ] <- TRUE
    stack <- list( c( 1L, split ), c( split, n ) )
    while ( length( stack ) ) {
        ij <- stack[[ length( stack ) ]]
        stack[[ length( stack ) ]] <- NULL
        i <- ij[ 1L ]
        j <- ij[ 2L ]
        if ( j - i < 2L ) next
        a <- coords[ i, ]
        ab <- coords[ j, ] - a
        pts <- coords[ ( i + 1L ):( j - 1L ), , drop = FALSE ]
        len <- sqrt( sum( ab^2 ) )
        dist <- if ( len == 0 ) sqrt( ( pts[ , 1 ] - a[ 1 ] )^2 + ( pts[ , 2 ] - a[ 2 ] )^2 )
                else abs( ab[ 1 ] * ( pts[ , 2 ] - a[ 2 ] ) - ab[ 2 ] * ( pts[ , 1 ] - a[ 1 ] ) ) / len
        k <- which.max( dist )
        if ( dist[ k ] > tolerance ) {
            m <- i + k
            keep[ m ] <- TRUE
            stack[[ length( stack ) + 1L ]] <- c( i, m )
            stack[[ length( stack ) + 1L ]] <- c( m, j )
        }
    }
    coords[ keep, , drop = FALSE ]
}


#' Convert gate boundaries between channel transforms
#'
#' @title Remap Boundaries
#'
#' @description
#' Moves thresholds, the knots of sloped thresholds (on both channels),
#' ranges and polygon vertices from the transforms they were calculated in
#' to other transforms (raw units in between).
#' Thresholds convert exactly.  With \code{points.per.edge} above 1, the
#' edges of polygon gates and shapes as drawn longer than
#' \code{ag.defaults$densify.spacing} are cut into pieces (at most
#' \code{points.per.edge}) before conversion, and the converted outline is
#' simplified to within \code{ag.defaults$simplify.tolerance}, so repeated
#' conversions keep the vertices the shape needs rather than multiplying
#' them.  Channels whose transforms match, or that lack parameters on
#' either side, are left unchanged.
#'
#' @param gate.defs List of gate definitions.
#' @param boundaries Named list gate -> population -> boundary entry.
#' @param src.params,dst.params Named lists channel -> transform parameters.
#' @param points.per.edge Densification of polygon edges.
#'
#' @return List with \code{boundaries} and \code{report} (named character
#'   vector channel -> "same", "remapped" or "unknown").
#'
#' @keywords internal
remap.boundaries <- function( gate.defs, boundaries, src.params, dst.params,
                              points.per.edge = 64L ) {
    report <- character( 0 )
    cache <- list()
    converter <- function( ch ) {
        if ( ch %in% names( report ) )
            return( cache[[ ch ]] )
        sp <- src.params[[ ch ]]
        dp <- dst.params[[ ch ]]
        if ( length( sp ) == 0L || length( dp ) == 0L ) {
            report[ ch ] <<- "unknown"
            cache[ ch ] <<- list( NULL )
        } else if ( same.transform( sp, dp ) ) {
            report[ ch ] <<- "same"
            cache[ ch ] <<- list( NULL )
        } else {
            report[ ch ] <<- "remapped"
            src <- make.transform( sp )
            dst <- make.transform( dp )
            # Corners of a sloped boundary can lie where no raw value is finite.
            cache[[ ch ]] <<- function( v ) dst$forward( src$inverse( pmin( pmax( as.numeric( v ), -5 ), 5 ) ) )
        }
        cache[[ ch ]]
    }

    by.name <- gates.by.name( gate.defs )
    for ( name in names( boundaries ) ) {
        gdef <- by.name[[ name ]]
        if ( is.null( gdef ) )
            next
        eff <- effective.gate.def( gdef, by.name )
        chans <- gate.channels( eff )
        entries <- boundaries[[ name ]]
        for ( p in names( entries ) ) {
            e <- entries[[ p ]]
            shape <- unlist( e[[ "shape.channels" ]] )
            shape <- shape[ vapply( shape, has.value, logical( 1 ) ) ]
            convs <- lapply( if ( length( shape ) ) shape else chans, converter )
            e$tissue.cuts <- if ( length( e$tissue.cuts ) ) lapply( e$tissue.cuts, function( cut ) {
                for ( axis in c( "x", "y" ) ) {
                    convert <- converter( cut[[ paste0( "channel.", axis ) ]] )
                    key <- paste0( "threshold.", axis )
                    if ( !is.null( convert ) && has.value( cut[[ key ]] ) ) cut[[ key ]] <- convert( cut[[ key ]] )
                }
                cut
            } )
            entries[[ p ]] <- e
            if ( all( vapply( convs, is.null, logical( 1 ) ) ) )
                next
            for ( k in 1:2 ) {
                key <- c( "threshold.x", "threshold.y" )[ k ]
                if ( k <= length( convs ) && !is.null( convs[[ k ]] ) && has.value( e[[ key ]] ) )
                    e[[ key ]] <- convs[[ k ]]( e[[ key ]] )
            }
            for ( axis in c( "x", "y" ) ) {
                knots <- entry.curve( e, axis )
                if ( is.null( knots ) || length( shape ) ) next
                along <- converter( axis.channel( eff, axis ) )
                cond <- condition.channel( eff, axis )
                across <- if ( is.null( cond ) ) NULL else converter( cond )
                # The last knots of a boundary that eases off can lie beyond any
                # value that has a raw equivalent.
                ends <- range( pmin( pmax( knots[ , 1 ], -0.5 ), 1.5 ) )
                if ( any( knots[ , 1 ] < ends[ 1L ] | knots[ , 1 ] > ends[ 2L ] ) ) {
                    at <- sort( unique( c( ends, knots[ knots[ , 1 ] > ends[ 1L ] & knots[ , 1 ] < ends[ 2L ], 1 ] ) ) )
                    knots <- cbind( at, stats::approx( knots[ , 1 ], knots[ , 2 ], at, rule = 2, ties = "ordered" )$y )
                    dimnames( knots ) <- NULL
                }
                if ( !is.null( along ) ) knots[ , 2 ] <- along( knots[ , 2 ] )
                if ( !is.null( across ) ) knots[ , 1 ] <- across( knots[ , 1 ] )
                e[[ paste0( "curve.", axis ) ]] <- clean.knots( knots )
            }
            if ( !is.null( e[[ "range" ]] ) && !is.null( convs[[ 1L ]] ) )
                e[[ "range" ]] <- convs[[ 1L ]]( e[[ "range" ]] )
            b <- e[[ "boundary" ]]
            if ( is.matrix( b ) && ncol( b ) == 2L && nrow( b ) > 0L ) {
                dense <- points.per.edge > 1L &&
                    ( isTRUE( eff$gate.type %in% ag.polygon.types ) || length( shape ) > 0L )
                if ( dense )
                    b <- densify.polygon( b, points.per.edge, max.spacing = ag.defaults$densify.spacing )
                for ( k in seq_len( min( 2L, length( convs ) ) ) )
                    if ( !is.null( convs[[ k ]] ) )
                        b[ , k ] <- convs[[ k ]]( b[ , k ] )
                if ( dense )
                    b <- simplify.polygon( b, ag.defaults$simplify.tolerance )
                e[[ "boundary" ]] <- b
            }
            e$outlines <- if ( length( e$outlines ) ) lapply( e$outlines, function( o ) {
                b <- densify.polygon( o$boundary, points.per.edge, max.spacing = ag.defaults$densify.spacing )
                for ( k in which( lengths( convs ) > 0L ) ) b[ , k ] <- convs[[ k ]]( b[ , k ] )
                o$boundary <- simplify.polygon( b, ag.defaults$simplify.tolerance )
                o
            } )
            entries[[ p ]] <- e
        }
        boundaries[[ name ]] <- entries
    }
    list( boundaries = boundaries, report = report )
}


#' Convert a model's boundaries to other channel transforms
#'
#' @title Remap Model
#'
#' @description
#' Converts the trained boundaries and the shapes as drawn of a gating model
#' (see \code{\link{read.agmodel}}) from the model's own transforms to
#' \code{dst.params}, the transforms of the data it will be applied to, as
#' Honeychrome does when a model is opened in another experiment.  The
#' returned model's \code{transforms} describe the converted boundaries.
#'
#' @param model Gating model.
#' @param dst.params Named list channel -> transform parameters.
#'
#' @return List with \code{model} and \code{messages} (character).
#'
#' @export
remap.model <- function( model, dst.params ) {
    src <- model$transforms
    if ( length( src ) == 0L )
        return( list( model = model, messages = character( 0 ) ) )
    matching <- matching.corrections( model, dst.params )
    model <- matching$model
    gate.defs <- model$gate.definitions
    res <- remap.boundaries( gate.defs, model$trained.boundaries, src, dst.params )
    report <- res$report
    model$trained.boundaries <- res$boundaries
    for ( key in c( "template", "template.original" ) ) {
        has <- vapply( gate.defs, function( g ) length( g[[ key ]] ) > 0L, logical( 1 ) )
        if ( !any( has ) )
            next
        templates <- stats::setNames( lapply( gate.defs[ has ], `[[`, key ),
            vapply( gate.defs[ has ], function( g ) g$gate.name, character( 1 ) ) )
        tr <- remap.boundaries( gate.defs, templates, src, dst.params )
        for ( ch in setdiff( names( tr$report ), names( report ) ) )
            report[ ch ] <- tr$report[[ ch ]]
        for ( i in which( has ) )
            model$gate.definitions[[ i ]][[ key ]] <- tr$boundaries[[ gate.defs[[ i ]]$gate.name ]]
    }
    remapped <- sort( names( report )[ report == "remapped" ] )
    for ( ch in remapped )
        model$transforms[[ ch ]] <- dst.params[[ ch ]]
    unknown <- names( report )[ report == "unknown" ]
    no.source <- sort( unknown[ !( unknown %in% names( src ) ) ] )
    no.target <- sort( unknown[ unknown %in% names( src ) & !( unknown %in% names( dst.params ) ) ] )
    messages <- c(
        if ( length( remapped ) )
            paste( "Boundaries were converted to the data's axis transforms on:",
                   paste( remapped, collapse = ", " ) ),
        if ( length( no.source ) )
            paste0( "The model has no stored transform for: ", paste( no.source, collapse = ", " ),
                    ". Boundaries on these channels are used as stored." ),
        if ( length( no.target ) )
            paste0( "The data have no transform for: ", paste( no.target, collapse = ", " ),
                    ". Boundaries on these channels are used as stored." ),
        matching$messages )
    list( model = model, messages = messages )
}


#' Negative reference value of one channel
#'
#' @title Negative Reference
#'
#' @description
#' The negative value \eqn{r} of Parks, Roederer & Moore 2006 for one
#' channel.  A sample counts only when its negative events are a population
#' (at least \code{min.fraction} of its events): in a channel where nearly
#' every event is positive, the few negative events are outliers whose 5th
#' percentile can lie a hundred times further out than the spread at zero.
#' \eqn{r} is the median over the samples with at least \code{min.events}
#' negative events of each one's 5th percentile of the negative events, so
#' one sample cannot set it; when no sample has that many, the 5th
#' percentile of the counted samples' negative events pooled, if they reach
#' \code{min.events} together.
#'
#' @param x List of numeric vectors of raw values, one per sample (a
#'   numeric vector is one sample).
#' @param min.fraction Smallest share of a sample's events below zero for
#'   its negatives to count.
#' @param min.events Fewest negative events for a sample's own estimate.
#'
#' @return Numeric \eqn{r}, or \code{NULL} when no sample counts.
#'
#' @keywords internal
negative.reference <- function( x, min.fraction = ag.defaults$auto.w.min.negative.fraction,
                                min.events = ag.defaults$auto.w.min.negative.events ) {
    if ( !is.list( x ) ) x <- list( x )
    own <- numeric( 0 )
    counted <- list()
    for ( a in x ) {
        a <- as.numeric( a )
        a <- a[ is.finite( a ) ]
        if ( length( a ) == 0L ) next
        neg <- a[ a < 0 ]
        if ( length( neg ) == 0L || length( neg ) < min.fraction * length( a ) ) next
        counted[[ length( counted ) + 1L ]] <- neg
        if ( length( neg ) >= min.events )
            own <- c( own, stats::quantile( neg, 0.05, names = FALSE ) )
    }
    if ( length( own ) )
        return( stats::median( own ) )
    pooled <- unlist( counted )
    if ( length( pooled ) && length( pooled ) >= min.events )
        return( stats::quantile( pooled, 0.05, names = FALSE ) )
    NULL
}


#' Logicle width from the negative events
#'
#' @title Parks-Moore Logicle Width
#'
#' @description
#' Logicle width basis for one channel after Parks, Roederer & Moore,
#' Cytometry A 2006 (Eq. 6): \eqn{W = (M - \log_{10}(T / (k |r|))) / 2},
#' with \eqn{r} from \code{\link{negative.reference}} (one vector of
#' events per sample), \eqn{k} the headroom, \eqn{T} the top of scale and
#' \eqn{M} the channel's logicle M.  Clamped to \eqn{[0, M/2]}.  The same
#' rule as Honeychrome's auto-transform (\code{parks_moore_w}).
#'
#' @param x List of numeric vectors of raw (compensated) values, one per
#'   sample; a numeric vector is one sample.
#' @param top Top of scale \eqn{T} in raw units.
#' @param decades Logicle \eqn{M}.
#' @param headroom \eqn{k} (default \code{ag.defaults$auto.w.headroom}, 2).
#'
#' @return Numeric W, or \code{NULL} when the channel has no negative
#'   population to set W from.
#'
#' @export
parks.moore.w <- function( x, top, decades, headroom = ag.defaults$auto.w.headroom ) {
    r <- negative.reference( x )
    if ( is.null( r ) || r == 0 )
        return( NULL )
    w <- ( decades - log10( top / ( headroom * abs( r ) ) ) ) / 2
    if ( !is.finite( w ) )
        return( NULL )
    max( 0, min( decades / 2, w ) )
}


#' Density peak nearest zero
#'
#' @title Peak Nearest Zero
#'
#' @description
#' Of the density peaks at least \code{min.height} as high as the highest,
#' the one nearest zero.  The density is a 512-bin histogram smoothed with a
#' Gaussian kernel, as in Honeychrome's \code{_peak_nearest_zero}.
#'
#' @param y Numeric vector of finite values that are not all equal.
#' @param min.height Smallest height of a peak, as a fraction of the highest.
#'
#' @return Position of the peak.
#'
#' @keywords internal
peak.nearest.zero <- function( y, min.height = ag.defaults$robust.w.peak.min ) {
    n <- length( y )
    bins <- 512L
    low <- min( y )
    step <- ( max( y ) - low ) / bins
    counts <- tabulate( pmin( bins, floor( ( y - low ) / step ) + 1L ), bins )
    centres <- low + ( seq_len( bins ) - 0.5 ) * step
    sigma <- max( 1, sqrt( mean( ( y - mean( y ) )^2 ) ) * n^-0.2 / step )
    half <- ceiling( 4 * sigma )
    kernel <- exp( -0.5 * ( ( -half:half ) / sigma )^2 )
    kernel <- kernel / sum( kernel )
    f <- stats::convolve( counts, rev( kernel ), type = "open" )[ half + seq_len( bins ) ]
    peaks <- which( f > c( -1, f[ -bins ] ) & f >= c( f[ -1L ], -1 ) & f >= min.height * max( f ) )
    centres[ peaks[ which.min( abs( centres[ peaks ] ) ) ] ]
}


#' Negative population of one sample
#'
#' @title Negative Population
#'
#' @description
#' Peak and standard deviation of the negative population of one channel in
#' one sample.  The peak is the density peak nearest zero on an arcsinh
#' scale, so the dead cells and debris that compensation throws far below
#' zero, a peak of their own in some channels, are not taken for it.  The
#' standard deviation comes from the events just below that peak alone
#' (\code{\link{negative.spread}}, as in \code{\link{threshold.robust.tail}}),
#' which outliers hardly move.
#'
#' @param a Numeric vector of finite raw values.
#'
#' @return Numeric vector with \code{peak} and \code{spread}.
#'
#' @keywords internal
negative.population <- function( a ) {
    cofactor <- max( stats::quantile( abs( a ), 0.25, names = FALSE ), 1e-6 )
    peak <- spread <- NaN
    for ( round in 1:2 ) {      # the second round is on a scale set by the spread itself
        y <- asinh( a / cofactor )
        ends <- stats::quantile( y, c( 0.001, 0.999 ), names = FALSE )
        y <- y[ y >= ends[ 1L ] & y <= ends[ 2L ] ]
        if ( !( ends[ 2L ] > ends[ 1L ] ) ) break
        peak <- cofactor * sinh( peak.nearest.zero( y ) )
        below <- peak - a[ a <= peak ]
        if ( length( below ) == 0L ) break
        near <- ag.defaults$robust.w.reach * stats::median( below ) / stats::qnorm( 0.75 )
        spread <- negative.spread( a[ a >= peak - near ], peak )
        if ( !isTRUE( spread > 0 ) ) break
        cofactor <- spread
    }
    c( peak = peak, spread = spread )
}


#' Robust negative reference of one channel
#'
#' @title Robust Reference
#'
#' @description
#' A stand-in for the magnitude of \code{\link{negative.reference}} that dead
#' cells, debris and wrongly compensated events hardly move.  A sample's
#' value is the smaller of two estimates of the 5th percentile of its
#' negative events: from the standard deviation of its negative population
#' (\code{\link{negative.population}}), and from the median of its events
#' below zero, where they are a population.  Dead cells inflate the second,
#' and a channel in which every cell is bright inflates the first.  The
#' result is the median over the samples.
#'
#' @param x List of numeric vectors of raw values, one per sample (a numeric
#'   vector is one sample).
#'
#' @return List with \code{r}, or \code{NULL} without a sample of enough
#'   events, and \code{negatives}, \code{FALSE} when no sample has a negative
#'   population; \code{r} is then an upper bound only.
#'
#' @keywords internal
robust.reference <- function( x ) {
    if ( !is.list( x ) ) x <- list( x )
    z <- -stats::qnorm( 0.025 )
    values <- numeric( 0 )
    negatives <- FALSE
    for ( a in x ) {
        a <- as.numeric( a )
        a <- a[ is.finite( a ) ]
        if ( length( a ) < ag.defaults$robust.w.min.events ) next
        found <- z * negative.population( a )[[ "spread" ]]
        found <- found[ is.finite( found ) & found > 0 ]
        neg <- a[ a < 0 ]
        if ( length( neg ) >= max( ag.defaults$auto.w.min.negative.events,
                                   ag.defaults$auto.w.min.negative.fraction * length( a ) ) ) {
            negatives <- TRUE
            found <- c( found, z * stats::median( -neg ) / stats::qnorm( 0.75 ) )
        }
        if ( length( found ) ) values <- c( values, min( found ) )
    }
    list( r = if ( length( values ) ) stats::median( values ), negatives = negatives )
}


#' Logicle parameters from a negative reference
#'
#' @title Reference to Logicle
#'
#' @description
#' W for a fixed M by the equation of \code{\link{parks.moore.w}}, or, with
#' \code{zero.position}, both W and M such that zero sits at that place on
#' the display: \eqn{M = \log_{10}(T / (k r)) / (1 - 2 z)} and \eqn{W = z M}.
#'
#' @param r Magnitude of the negative reference.
#' @param p Transform parameters of the channel (logicle).
#' @param headroom \eqn{k}.
#' @param zero.position \eqn{z}, or \code{NULL} to keep M.
#'
#' @return \code{p} with the new \code{logicle.w}, and \code{logicle.m} with
#'   \code{zero.position}.
#'
#' @keywords internal
reference.to.logicle <- function( r, p, headroom, zero.position = NULL ) {
    decades <- log10( as.numeric( p$scale.t ) / ( headroom * abs( r ) ) )
    m <- as.numeric( p$logicle.m )
    if ( is.null( zero.position ) ) {
        p$logicle.w <- max( 0, min( m / 2, ( m - decades ) / 2 ) )
        return( p )
    }
    p$logicle.m <- max( decades, 1 ) / ( 1 - 2 * zero.position )
    p$logicle.w <- zero.position * p$logicle.m
    p
}


#' Scatter and viability gates of a panel
#'
#' @title Clean-Up Gates
#'
#' @description
#' The gates from all events down to the viable cells, or to the single cells
#' or cells in a panel without a viability dye, as
#' \code{\link{build.gating.model}} makes them.
#'
#' @param fcs.setup Setup from \code{\link{setup.autogating}}.
#'
#' @return List of gate definitions, or \code{NULL} when the panel has no
#'   scatter channels to gate on.
#'
#' @keywords internal
clean.up.gates <- function( fcs.setup ) {
    map <- fcs.setup$fcs.channel.map %||% stats::setNames( nm = colnames( fcs.setup$fcs.expr.data ) )
    panel <- fcs.setup$fcs.panel
    species <- detect.species( map, panel )$species
    if ( is.na( species ) ) species <- "human"
    for ( type in c( "Viable cells", "Single cells", "Cells" ) ) {
        model <- tryCatch( suppressMessages( build.gating.model(
            plan.populations( type, map, panel, species, origin.gates = FALSE ), map, panel, species = species ) ),
            error = function( e ) NULL )
        if ( !is.null( model ) ) return( model$gate.definitions )
    }
    NULL
}


#' Gates needed to reach one gate
#'
#' @title Gates Leading To
#'
#' @param gate.defs List of gate definitions.
#' @param name Name of a gate.
#'
#' @return The gate definitions of \code{name} and of every gate it depends
#'   on (\code{\link{gate.dependencies}}).
#'
#' @keywords internal
gates.leading.to <- function( gate.defs, name ) {
    by.name <- gates.by.name( gate.defs )
    found <- character( 0 )
    open <- name
    while ( length( open ) ) {
        found <- c( found, open )
        open <- setdiff( unlist( lapply( by.name[ open ], gate.dependencies ), use.names = FALSE ), found )
        open <- intersect( open, names( by.name ) )
    }
    gate.defs[ names( by.name ) %in% found ]
}


#' Events that the display scales are fitted on
#'
#' @title Scaling Events
#'
#' @description
#' Gates the training events down to the viable cells, so that debris,
#' doublets and dead cells, which spread far below zero, do not set the
#' scales.  The scatter gates come first.  The viability dye is then scaled
#' on the cells they leave (\code{fit}), and the viability gate is
#' calculated on that scale.
#'
#' @param fcs.setup Setup from \code{\link{setup.autogating}}.
#' @param rows Row indices of the events to gate.
#' @param model Optional gating model.  Its gates down to its anchor
#'   population (\code{\link{anchor.population}}) are used, with their stored
#'   boundaries where it has them; without a model, or one without an anchor
#'   population, \code{\link{clean.up.gates}}.
#' @param fit Function of a setup, row indices and channels that returns the
#'   setup with those channels scaled on those events.
#'
#' @return List with \code{fcs.setup} (the viability dye rescaled),
#'   \code{rows} (the events inside), \code{fitted} (channels scaled already)
#'   and \code{population} (its name, or \code{NULL} when the events could not
#'   be gated and \code{rows} are all of them).
#'
#' @keywords internal
scaling.events <- function( fcs.setup, rows, model = NULL, fit = function( fcs.setup, rows, channels ) fcs.setup ) {
    panel <- fcs.setup$fcs.panel
    ungated <- list( fcs.setup = fcs.setup, rows = rows, fitted = character( 0 ), population = NULL )
    done <- list()
    # A population the user marked as the anchor may lie below gates on
    # markers without a scale yet.
    unmarked <- function( gate.defs ) lapply( gate.defs, function( g ) {
        g$populations <- lapply( g$populations, function( p ) { p$anchor <- NULL; p } )
        g
    } )
    anchor <- if ( !is.null( model ) ) anchor.population( unmarked( model$gate.definitions ), panel )
    if ( is.null( anchor ) ) model <- NULL
    if ( !is.null( anchor ) ) {
        model <- prepare.model( model, fcs.setup )$model
        gate.defs <- model$gate.definitions
        done <- model$trained.boundaries
    } else {
        gate.defs <- clean.up.gates( fcs.setup )
        if ( is.null( gate.defs ) ) return( ungated )
        anchor <- anchor.population( gate.defs, panel )
        if ( is.null( anchor ) ) return( ungated )
    }
    at <- parse.population.key( anchor, vapply( gate.defs, `[[`, "", "gate.name" ) )
    chain <- gates.leading.to( gate.defs, at[ 1L ] )
    names( chain ) <- vapply( chain, `[[`, "", "gate.name" )
    if ( length( missing.gate.channels( chain, colnames( fcs.setup$fcs.expr.data ) ) ) ) return( ungated )
    done <- done[ intersect( names( done ), names( chain ) ) ]
    tissue <- unname( sample.tissue( fcs.setup )[ as.character( fcs.setup$fcs.event.sample[ rows ] ) ] )
    train <- function( fs, gates, done ) {
        params <- fs$ap$transform.params
        train.boundaries( gates, fs$fcs.expr.data[ rows, , drop = FALSE ], done = done,
                          transforms = params[ lengths( params ) > 0L ], tissue = if ( length( tissue ) ) tissue )
    }

    last <- chain[[ at[ 1L ] ]]
    dyes <- intersect( viability.channels( referenced.channels( last ), panel ), colnames( fcs.setup$fcs.expr.data ) )
    fitted <- character( 0 )
    if ( length( dyes ) && !( at[ 1L ] %in% names( done ) ) ) {
        above <- chain[ names( chain ) != at[ 1L ] ]
        before <- seq_along( rows )
        if ( length( above ) ) {
            result <- train( fcs.setup, above, done )
            done <- result$boundaries
            if ( has.value( last$parent.gate ) )
                before <- result$events[[ last$parent.gate ]][[ last$parent.popul ]]
        }
        if ( length( before ) >= ag.defaults$scaling.min.events ) {
            fcs.setup <- fit( fcs.setup, rows[ before ], dyes )
            fitted <- dyes
            if ( !is.null( model ) ) {              # shapes drawn on the dye move with its scale
                params <- fcs.setup$ap$transform.params
                moved <- remap.model( list( gate.definitions = chain, trained.boundaries = done, transforms = model$transforms ),
                                      params[ lengths( params ) > 0L ] )$model
                chain <- moved$gate.definitions
                done <- moved$trained.boundaries
            }
        }
    }
    inside <- train( fcs.setup, chain, done )$events[[ at[ 1L ] ]][[ at[ 2L ] ]]
    if ( length( inside ) < ag.defaults$scaling.min.events ) return( ungated )
    list( fcs.setup = fcs.setup, rows = rows[ inside ], fitted = fitted, population = at[ 2L ] )
}


#' Logicle widths fitted to the data
#'
#' @title Auto-Transform
#'
#' @description
#' Sets the logicle width W of every logicle channel of a setup from its
#' own events (\code{\link{parks.moore.w}} on the raw values of the
#' \code{events}, read per sample), keeping T, M and A, and re-expresses
#' all events on the new transforms.  By default the events are gated
#' first (\code{\link{scaling.events}}), because debris, doublets and dead
#' cells spread far below zero and widen W: the scatter gates, then the
#' viability gate on the dye's own fitted scale, then every other channel
#' fitted on the viable cells.  A message names the population used.
#' A channel with no negative population in any sample (under 1% of the
#' events below zero) is left unchanged, with a message naming it.
#' \code{\link{define.gates}} and \code{\link{run.autogating}} convert a
#' model's boundaries to these transforms (\code{\link{remap.model}}).
#'
#' With \code{rule = "robust"}, the spread of the negatives is that of the
#' population nearest zero (\code{\link{robust.reference}}) instead of the 5th
#' percentile of all events below zero, so dead cells and debris among the
#' \code{events} hardly change it.  A channel without negatives then takes
#' the median reference of the other channels where that is smaller than its
#' own.  With \code{zero.position}, M is fitted too, so that zero and the room
#' for the negatives are the same on every fitted channel: use it to compare
#' experiments or instruments.
#'
#' @param fcs.setup Setup from \code{\link{setup.autogating}}.
#' @param events Row indices (or logical) of the events W is fitted on,
#'   without gating; \code{TRUE} for every event.  \code{NULL} (default)
#'   gates \code{ap$events.per.sample} events of each sample down to the
#'   viable cells.
#' @param channels Channels to fit (default every logicle channel).
#' @param headroom Passed to \code{\link{parks.moore.w}}.
#' @param samples Samples whose events W is fitted on (default every
#'   loaded sample).
#' @param model Gating model whose scatter and viability gates are used
#'   instead of those made from the panel.  Only without \code{events}.
#' @param rule \code{"percentile"} (default), the rule of
#'   \code{\link{parks.moore.w}}, or \code{"robust"}.
#' @param zero.position Place of zero on the display (0 to 1, for example
#'   0.2), or \code{NULL} (default) to keep M.  Needs \code{rule = "robust"}.
#'
#' @return The setup with \code{fcs.expr.data} and \code{ap$transform},
#'   \code{ap$transform.inv} and \code{ap$transform.params} replaced on the
#'   fitted channels (\code{\link{retransform.channel}}).
#'
#' @export
auto.transform <- function( fcs.setup, events = NULL, channels = NULL,
                            headroom = ag.defaults$auto.w.headroom, samples = NULL,
                            model = NULL,
                            rule = c( "percentile", "robust" ), zero.position = NULL ) {
    rule <- match.arg( rule )
    if ( !is.null( zero.position ) ) {
        if ( rule != "robust" )
            stop( "zero.position needs rule = \"robust\"." )
        if ( !( length( zero.position ) == 1L && isTRUE( zero.position > 0 && zero.position < 0.5 ) ) )
            stop( "zero.position must be one number between 0 and 0.5." )
    }
    n <- nrow( fcs.setup$fcs.expr.data )
    by.sample <- fcs.setup$fcs.event.sample
    if ( length( by.sample ) != n )
        by.sample <- fcs.setup$fcs.event.sample <- factor( rep( "all", n ) )
    unknown <- setdiff( samples, levels( by.sample ) )
    if ( length( unknown ) )
        stop( "Samples not in the setup: ", paste( unknown, collapse = ", " ) )
    if ( !is.null( events ) && !is.null( model ) )
        stop( "Give either events or model." )
    params <- fcs.setup$ap$transform.params
    is.logicle <- vapply( params, function( p ) !is.null( p ) && identical( as.numeric( p$id ), 1 ), logical( 1 ) )
    chans <- intersect( names( params )[ is.logicle ], colnames( fcs.setup$fcs.expr.data ) )
    if ( !is.null( channels ) )
        chans <- intersect( chans, channels )
    fit <- function( fcs.setup, rows, channels )
        fit.widths( fcs.setup, rows, intersect( chans, channels ), headroom, rule, zero.position )

    if ( !is.null( events ) ) {
        rows <- if ( isTRUE( events ) ) seq_len( n ) else if ( is.logical( events ) ) which( events ) else events
        if ( !is.null( samples ) )
            rows <- rows[ by.sample[ rows ] %in% samples ]
        return( fit( fcs.setup, rows, chans ) )
    }
    fcs.setup$fcs.event.n <- n
    rows <- training.events( fcs.setup, samples %||% levels( droplevels( by.sample ) ),
                             as.integer( fcs.setup$ap$events.per.sample %||% 50000L ), fcs.setup$ap$seed %||% 1L )$rows
    gated <- scaling.events( fcs.setup, rows, model, fit )
    if ( is.null( gated$population ) )
        message( "Scales fitted on all events: the scatter and viability gates could not be calculated." )
    else
        message( sprintf( "Scales fitted on %s (%.0f%% of the events)%s.", gated$population,
                          100 * length( gated$rows ) / length( rows ),
                          if ( length( gated$fitted ) ) paste0( ", ", paste( gated$fitted, collapse = ", " ), " on the cells before that gate" ) else "" ) )
    fit( gated$fcs.setup, gated$rows, setdiff( chans, gated$fitted ) )
}


#' Fit the logicle widths of some channels on some events
#'
#' @title Fit Widths
#'
#' @inheritParams auto.transform
#' @param rows Row indices of the events.
#' @param chans Logicle channels to fit.
#'
#' @return The setup with those channels rescaled.
#'
#' @keywords internal
fit.widths <- function( fcs.setup, rows, chans, headroom, rule, zero.position ) {
    params <- fcs.setup$ap$transform.params
    groups <- droplevels( fcs.setup$fcs.event.sample[ rows ] )
    skipped <- character( 0 )
    raw.by.sample <- function( ch )
        split( fcs.setup$ap$transform.inv[[ ch ]]( fcs.setup$fcs.expr.data[ rows, ch ] ), groups )
    if ( rule == "robust" ) {
        found <- lapply( stats::setNames( chans, chans ), function( ch ) robust.reference( raw.by.sample( ch ) ) )
        found <- found[ !vapply( found, function( f ) is.null( f$r ), logical( 1 ) ) ]
        known <- vapply( found, `[[`, logical( 1 ), "negatives" )
        typical <- stats::median( vapply( found[ known ], `[[`, numeric( 1 ), "r" ) )
        for ( ch in names( found ) ) {
            r <- found[[ ch ]]$r
            if ( !known[[ ch ]] ) r <- min( r, typical, na.rm = TRUE )
            fcs.setup <- retransform.channel( fcs.setup, ch,
                reference.to.logicle( r, params[[ ch ]], headroom, zero.position ) )
        }
        skipped <- setdiff( chans, names( found ) )
        if ( length( skipped ) )
            message( "Left unchanged, with too few events: ", paste( skipped, collapse = ", " ), "." )
        return( fcs.setup )
    }
    for ( ch in chans ) {
        p <- params[[ ch ]]
        w <- parks.moore.w( raw.by.sample( ch ), as.numeric( p$scale.t ), as.numeric( p$logicle.m ), headroom )
        if ( is.null( w ) ) {
            skipped <- c( skipped, ch )
            next
        }
        p$logicle.w <- w
        fcs.setup <- retransform.channel( fcs.setup, ch, p )
    }
    if ( length( skipped ) )
        message( sprintf( "Left unchanged, with no negative population in any sample (under %s of the events below zero): %s.",
                          paste0( 100 * ag.defaults$auto.w.min.negative.fraction, "%" ),
                          paste( skipped, collapse = ", " ) ) )
    fcs.setup
}
