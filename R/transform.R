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
            cache[[ ch ]] <<- function( v ) dst$forward( src$inverse( as.numeric( v ) ) )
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
                    ". Boundaries on these channels are used as stored." ) )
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


#' Logicle widths fitted to the data
#'
#' @title Auto-Transform
#'
#' @description
#' Sets the logicle width W of every logicle channel of a setup from its
#' own events (\code{\link{parks.moore.w}} on the raw values of the
#' \code{events}, read per sample), keeping T, M and A, and re-expresses
#' all events on the new transforms.  Pass the events of a cells or
#' singlets population: off-scale and debris events spread far below zero
#' and widen W (Honeychrome fits W on its Singlets or Cells population).
#' A channel with no negative population in any sample (under 1\% of the
#' events below zero) is left unchanged, with a message naming it.
#' \code{\link{define.gates}} and \code{\link{run.autogating}} convert a
#' model's boundaries to these transforms (\code{\link{remap.model}}).
#'
#' @param fcs.setup Setup from \code{\link{setup.autogating}}.
#' @param events Row indices (or logical) of the events W is fitted on;
#'   \code{NULL} (default) uses every event.
#' @param channels Channels to fit (default every logicle channel).
#' @param headroom Passed to \code{\link{parks.moore.w}}.
#' @param samples Samples whose events W is fitted on (default every
#'   loaded sample).
#'
#' @return The setup with \code{fcs.expr.data} and \code{ap$transform},
#'   \code{ap$transform.inv} and \code{ap$transform.params} replaced on the
#'   fitted channels (\code{\link{retransform.channel}}).
#'
#' @export
auto.transform <- function( fcs.setup, events = NULL, channels = NULL,
                            headroom = ag.defaults$auto.w.headroom, samples = NULL ) {
    n <- nrow( fcs.setup$fcs.expr.data )
    rows <- if ( is.null( events ) ) seq_len( n ) else if ( is.logical( events ) ) which( events ) else events
    by.sample <- fcs.setup$fcs.event.sample
    if ( length( by.sample ) != n )
        by.sample <- factor( rep( "all", n ) )
    if ( !is.null( samples ) ) {
        unknown <- setdiff( samples, levels( by.sample ) )
        if ( length( unknown ) )
            stop( "Samples not in the setup: ", paste( unknown, collapse = ", " ) )
        rows <- rows[ by.sample[ rows ] %in% samples ]
    }
    groups <- droplevels( by.sample[ rows ] )
    params <- fcs.setup$ap$transform.params
    is.logicle <- vapply( params, function( p ) !is.null( p ) && identical( as.numeric( p$id ), 1 ), logical( 1 ) )
    chans <- intersect( names( params )[ is.logicle ], colnames( fcs.setup$fcs.expr.data ) )
    if ( !is.null( channels ) )
        chans <- intersect( chans, channels )
    skipped <- character( 0 )
    for ( ch in chans ) {
        p <- params[[ ch ]]
        raw <- fcs.setup$ap$transform.inv[[ ch ]]( fcs.setup$fcs.expr.data[ rows, ch ] )
        w <- parks.moore.w( split( raw, groups ), as.numeric( p$scale.t ), as.numeric( p$logicle.m ), headroom )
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
