# gate_calculation.R
#
# Calculates one gate's boundary from its parent population's events, as
# Honeychrome Automated Gating does.
#
# Boundary entries (one per population) are named lists:
#   boundary     closed polygon (n x 2 matrix) for drawing and for polygon
#                gates
#   range        c(lo, hi) of a one-dimensional shape
#   threshold.x, threshold.y   thresholds of threshold gates (NA otherwise)
#   curve.x, curve.y           knots of a sloped threshold (see
#                              sloped_thresholds.R); threshold.x / .y then
#                              hold the first knot's threshold
#   region       side of the thresholds, or "inside" / "outside" the
#                polygon of a free gate
#   label        population label
#   n.events, fraction   added when the gate is applied
#
# Gate types:
#   singlets  "singlets": a band about a line through the origin (robust
#             height-to-area ratio), widening with the area, between the
#             area channel's density edges; "singlets_mixture": a band
#             spanning the populations on the height-to-area ratio;
#             saturated piles are left out of the fit
#   1dsep     one threshold on gate.marker.x, straight or sloped along the
#             view channel
#   2dsep     one threshold per axis, each straight or sloped along the
#             other channel; populations are quadrants or unions
#   free      "cells": a rectangle from the debris cut on forward scatter to
#             where the cells' density falls to edge.density of its peak;
#             "landmarks": the outline of viable CD45+ lineage marker positive
#             cells on forward against side scatter (landmark_gate.R);
#             "lymphocytes": everything below the upper end of the lymphocytes
#             on side scatter (lymphocyte_gate.R);
#             "not_debris": everything above a curve cutting off the debris
#             corner of forward against side scatter;
#             "all": convex hull of the events;
#             a population with region "outside" is the complement of the
#             polygon within the gate's events
#   imported  shapes as drawn (e.g. from FlowJo), applied as they are


#' New calculation context
#'
#' @title Gate Calculation Context
#'
#' @param axis.limits Named list channel -> \code{c(lo, hi)} display limits,
#'   used to draw threshold rectangles (missing channels use the data
#'   range).
#' @param transforms Named list channel -> transform parameters (see
#'   \code{\link{make.transform}}), needed for threshold factors.
#' @param tail.fraction Tail fraction of the thresholds without one of their
#'   own.
#'
#' @param sample Sample of each event, or \code{NULL} when not known.
#'
#' @return Environment with \code{axis.limits}, \code{transforms},
#'   \code{tail.fraction}, \code{sample} and \code{notes}.
#'
#' @keywords internal
gate.context <- function( axis.limits = NULL, transforms = NULL, tail.fraction = ag.defaults$tail.fraction, sample = NULL ) {
    ctx <- new.env( parent = emptyenv() )
    ctx$axis.limits <- axis.limits %||% list()
    ctx$transforms  <- transforms %||% list()
    ctx$tail.fraction <- tail.fraction %||% ag.defaults$tail.fraction
    ctx$sample      <- sample
    ctx$notes       <- character( 0 )
    ctx
}


#' Threshold multiplied by the gate's threshold factor
#'
#' @title Scaled Threshold
#'
#' @param ctx Calculation context.
#' @param t Threshold.
#' @param gate.param Gate parameters.
#' @param suffix \code{""}, \code{".x"} or \code{".y"}.
#' @param channel Channel name.
#'
#' @return Numeric threshold; a note is added to \code{ctx} when the factor
#'   cannot be applied.
#'
#' @keywords internal
scaled.threshold <- function( ctx, t, gate.param, suffix, channel ) {
    res <- nudge.threshold( t, threshold.factor( gate.param, suffix ),
                            ctx$transforms[[ channel ]] )
    if ( nzchar( res$note ) )
        ctx$notes <- c( ctx$notes, paste0( channel, ": ", res$note ) )
    res$threshold
}


#' Knots of a sloped threshold, multiplied by the threshold factor
#'
#' @title Sloped Knots
#'
#' @description
#' Fits the sloped threshold on one axis (\code{\link{fit.sloped.threshold}})
#' and multiplies each knot's threshold by the axis's threshold factor in
#' raw units.  A rare-population threshold is closed off above its top knot
#' (\code{\link{closed.off.knots}}); a split boundary is given the zero of the
#' other channel.
#'
#' @param ctx Calculation context (notes are added to it).
#' @param gate.def Gate definition.
#' @param axis \code{"x"} or \code{"y"}.
#' @param values Separation channel values.
#' @param cond Other channel values.
#' @param algorithm Threshold algorithm.
#' @param params Parameters of the axis.
#' @param suffix \code{""}, \code{".x"} or \code{".y"}.
#'
#' @return Knots, or \code{NULL} (with a note) when there are too few
#'   events for a sloped threshold.
#'
#' @keywords internal
sloped.knots <- function( ctx, gate.def, axis, values, cond, algorithm, params, suffix ) {
    channel <- axis.channel( gate.def, axis )
    scale <- ctx$transforms[[ condition.channel( gate.def, axis ) ]]
    if ( length( scale ) ) params$slope.zero <- make.transform( scale )$forward( 0 )
    params$slope.above <- gate.def$gate.param[[ paste0( "slope.above.", axis ) ]]
    fit <- fit.sloped.threshold( values, cond, algorithm, params )
    if ( is.null( fit$knots ) ) {
        ctx$notes <- c( ctx$notes, paste0( channel, ": ", fit$note ) )
        return( NULL )
    }
    knots <- fit$knots
    factor <- threshold.factor( gate.def$gate.param, suffix )
    notes <- character( 0 )
    for ( k in seq_len( ncol( knots ) )[ -1L ] ) for ( i in seq_len( nrow( knots ) ) ) {
        res <- nudge.threshold( knots[ i, k ], factor, ctx$transforms[[ channel ]] )
        knots[ i, k ] <- res$threshold
        if ( nzchar( res$note ) ) notes <- c( notes, res$note )
    }
    if ( length( notes ) )
        ctx$notes <- c( ctx$notes, paste0( channel, ": ", paste( sort( unique( notes ) ), collapse = "; " ) ) )
    if ( identical( params[[ "slope.negatives" ]] %||% ag.slope$negatives, "rare" ) ) {
        lim <- axis.limits.of( ctx, channel, values )
        knots <- closed.off.knots( knots, max( lim[ 2 ], if ( length( values ) ) max( values ) else lim[ 2 ] ),
                              lim[ 2 ] - lim[ 1 ] )
    }
    knots
}


#' Whether a threshold bends along the gap between two populations
#'
#' @title Bends Along Gap
#'
#' @param gate.def Gate definition.
#' @param axis \code{"x"} or \code{"y"}.
#'
#' @return \code{TRUE} for a sloped threshold with \code{slope.negatives = "gap"}.
#'
#' @keywords internal
bends.along.gap <- function( gate.def, axis )
    identical( gate.def$gate.param$slope.negatives, "gap" ) && boundary.shape( gate.def, axis ) == "sloped"


#' Knots of a threshold along the gap between two populations
#'
#' @title Gap Knots
#'
#' @inheritParams sloped.knots
#' @param pair Two-column matrix: separation channel, other channel.
#' @param straight Straight threshold.
#' @param hold As in \code{\link{least.density.path}}.
#'
#' @return Knots, or \code{NULL} (with a note) when the threshold stays straight.
#'
#' @keywords internal
gap.knots <- function( ctx, gate.def, axis, pair, straight, hold = NULL ) {
    fit <- least.density.path( pair[ , 1L ], pair[ , 2L ], straight, hold )
    if ( is.null( fit$knots ) ) ctx$notes <- c( ctx$notes, paste0( axis.channel( gate.def, axis ), ": ", fit$note ) )
    fit$knots
}


#' Display limits of a channel
#'
#' @title Axis Limits
#'
#' @param ctx Calculation context.
#' @param channel Channel name.
#' @param values Events on the channel.
#'
#' @return \code{c(lo, hi)}.
#'
#' @keywords internal
axis.limits.of <- function( ctx, channel, values ) {
    lim <- ctx$axis.limits[[ channel ]]
    if ( length( lim ) >= 2L ) return( as.numeric( lim[ 1:2 ] ) )
    if ( length( values ) ) return( range( values ) )
    c( 0, 1 )
}


#' Calculate a gate's boundary
#'
#' @title Calculate Gate
#'
#' @param data Matrix of the parent population's events (transformed),
#'   columns named by channel.
#' @param gate.def Gate definition (effective definition for replicate
#'   gates, see \code{\link{effective.gate.def}}).
#' @param ctx Calculation context (\code{\link{gate.context}}).
#' @param trained Boundaries calculated earlier in the same run; replicate
#'   gates copy their origin's boundary from here.
#'
#' @return Named list of boundary entries, empty when the gate cannot be
#'   calculated (missing channels, too few events, no origin boundary).
#'
#' @export
calculate.gate <- function( data, gate.def, ctx = gate.context(), trained = NULL ) {
    ctx$notes <- character( 0 )
    gate.type <- gate.type.of( gate.def )
    origin <- gate.def$replicate.of
    if ( !has.value( origin ) && gate.type == "replicate" ) origin <- gate.def$origin.gate
    if ( has.value( origin ) )
        return( trained[[ origin ]] %||% list() )
    if ( !all( gate.channels( gate.def ) %in% colnames( data ) ) )
        return( list() )

    result <- if ( identical( gate.def$algorithm, "imported" ) )
        calc.imported( data, gate.def, ctx )
    else switch( gate.type,
        singlets = calc.singlets( data, gate.def, ctx ),
        `1dsep`  = calc.1dsep( data, gate.def, ctx ),
        `2dsep`  = calc.2dsep( data, gate.def, ctx ),
        calc.free( data, gate.def, ctx ) )

    for ( p in names( result ) ) {
        lab <- gate.def$populations[[ p ]][[ "label" ]]
        result[[ p ]]$label <- if ( has.value( lab ) ) lab else p
    }
    result
}


#' Boundary of an imported gate
#'
#' @title Imported Gate Boundary
#'
#' @description
#' Shapes as drawn are returned as they are; imported threshold gates keep
#' their thresholds and have their rectangles redrawn to the axis limits.
#'
#' @inheritParams calculate.gate
#'
#' @return Named list of boundary entries.
#'
#' @keywords internal
calc.imported <- function( data, gate.def, ctx ) {
    template <- gate.def$template
    if ( length( template ) == 0L )
        return( list() )
    if ( is.shape.boundary( template ) ) {
        if ( !all( shape.channels( gate.def ) %in% colnames( data ) ) )
            return( list() )
        return( template )
    }
    if ( gate.def$gate.type %in% ag.threshold.types ) {
        tx <- template[[ 1L ]]$threshold.x
        ty <- template[[ 1L ]]$threshold.y
        if ( !has.value( tx ) || ( gate.def$gate.type == "2dsep" && !has.value( ty ) ) )
            return( list() )
        y.values <- if ( gate.def$gate.type == "2dsep" ) data[ , gate.def$gate.marker.y ] else NULL
        return( threshold.boundaries( gate.def, tx, if ( has.value( ty ) ) ty else NA_real_,
                                      data[ , gate.def$gate.marker.x ], y.values, ctx ) )
    }
    keys <- c( "boundary", "range", "threshold.x", "threshold.y", "region" )
    lapply( template, function( e ) e[ intersect( keys, names( e ) ) ] )
}


#' Singlet gate
#'
#' @title Singlet Gate Boundary
#'
#' @description
#' A trapezoid around the main diagonal of the area and height (or width)
#' channels.  The line runs through the origin, with the slope a robust
#' (Huber M-estimator, \code{\link[MASS]{rlm}}) estimate of the
#' height-to-area ratio: a single particle's pulse height is proportional
#' to its area, from debris to the largest cells, while a line with an
#' intercept, fitted to the cells, misses the small events.  The spread
#' about it grows with the signal, so the residuals are taken relative to
#' the area value and the half-width at area \eqn{x} is \code{width.sd} SDs
#' times \eqn{x}.  The SD comes from the residuals above the line only (the
#' singlet side; doublets lie below it): the median positive relative
#' residual divided by \eqn{\Phi^{-1}(0.75)}, the half-normal median, so
#' doublets do not widen the band.
#'
#' The band runs between the lowest and highest points where the area
#' channel's density is at least \code{edge.density} (default 0.002) of its
#' peak, ending just below a saturated pile on the area channel.  The gate
#' removes doublets only: debris and dead cells on the diagonal stay in it,
#' for the scatter gates to separate.  Saturated events and events at or
#' below zero on the area channel are left out of the fit.
#'
#' The \code{"singlets_mixture"} algorithm instead takes the band from the
#' populations on the height-to-area ratio (\code{\link{singlet.ratio.band}}),
#' so populations with different ratios (neutrophils and lymphocytes) are
#' not mistaken for spread, and runs it from the lowest event to the
#' saturation cut or the top of the axis.  It needs debris removed upstream
#' (a \code{"not_debris"} gate).
#'
#' @inheritParams calculate.gate
#'
#' @return Named list with one boundary entry.
#'
#' @keywords internal
calc.singlets <- function( data, gate.def, ctx ) {
    gp <- gate.def$gate.param
    q <- as.numeric( gp[[ "quantile.trim" ]] %||% ag.defaults$quantile.trim )
    width.sd <- as.numeric( gp[[ "width.sd" ]] %||% 3 )
    sat <- as.numeric( gp[[ "saturation.fraction" ]] %||% 5e-4 )
    edge <- as.numeric( gp[[ "edge.density" ]] %||% ag.defaults$edge.density )
    mx <- gate.def$gate.marker.x
    full.x <- data[ , mx ]
    xy <- data[ , c( mx, gate.def$gate.marker.y ), drop = FALSE ]
    unsat <- rep( TRUE, nrow( xy ) )
    x.pile <- NULL
    for ( k in 1:2 ) {
        pile <- saturation.cut( xy[ , k ], sat )
        if ( !is.null( pile ) ) {
            unsat <- unsat & xy[ , k ] < pile
            if ( k == 1L ) x.pile <- pile
        }
    }
    sel <- unsat & full.x > 0
    xy <- trim.events( xy[ sel, , drop = FALSE ], q )
    xy <- xy[ xy[ , 1L ] > 0, , drop = FALSE ]
    if ( nrow( xy ) < 50L )
        return( list() )
    x <- xy[ , 1L ]
    y <- xy[ , 2L ]
    pop <- names( gate.def$populations )[ 1L ] %||% "in"
    entry <- function( poly ) stats::setNames( list( list( boundary = unname( poly ),
        threshold.x = NA_real_, threshold.y = NA_real_, region = "inside" ) ), pop )
    if ( identical( gate.def$algorithm, "singlets_mixture" ) ) {
        band <- singlet.ratio.band( x, y, width.sd )
        band[ 1L ] <- band[ 1L ] * 10^threshold.shift( "ratio", gp )
        x.left <- min( x )
        x.right <- if ( !is.null( x.pile ) ) x.pile else axis.limits.of( ctx, mx, full.x )[ 2L ]
        return( entry( cbind( c( x.left, x.right, x.right, x.left, x.left ),
                              c( band[ 1 ] * x.left, band[ 1 ] * x.right, band[ 2 ] * x.right,
                                 band[ 2 ] * x.left, band[ 1 ] * x.left ) ) ) )
    }
    ratio <- y / x
    slope <- unname( MASS::rlm( matrix( 1, length( ratio ), 1L ), ratio, maxit = 100 )$coefficients[ 1 ] )
    rel <- ( y - slope * x ) / x
    sigma <- if ( any( rel > 0 ) ) stats::median( rel[ rel > 0 ] ) / stats::qnorm( 0.75 ) else 0
    if ( !( sigma > 0 ) ) sigma <- 0.01
    ends <- kde.extent( trim.events( full.x[ sel ], q ), edge )
    x.left <- ends[ 1L ]
    x.right <- ends[ 2L ]
    if ( !is.null( x.pile ) ) x.right <- min( x.right, x.pile )
    if ( !( x.right > x.left ) ) {
        x.left <- min( x )
        x.right <- max( x )
    }
    line <- function( v ) slope * v
    half <- function( v ) width.sd * sigma * abs( v )
    entry( cbind(
        c( x.left, x.right, x.right, x.left, x.left ),
        c( line( x.left ) - half( x.left ), line( x.right ) - half( x.right ),
           line( x.right ) + half( x.right ), line( x.left ) + half( x.left ),
           line( x.left ) - half( x.left ) ) ) )
}


#' Height-to-area ratio band of the singlets
#'
#' @title Singlet Ratio Band
#'
#' @description
#' A Gaussian mixture (1 to \code{ag.defaults$singlet.max.components}
#' components, chosen by BIC) is fitted to \eqn{\log_{10}(height / area)}
#' (a seeded subsample of at most \code{ag.defaults$scatter.fit.events}).
#' The singlet populations are the heaviest component and any other holding
#' at least \code{ag.defaults$singlet.min.weight} of the events whose ratio
#' is within a factor \code{ag.defaults$singlet.ratio.step} of it; doublets,
#' with about twice the area at the same height, sit near half the ratio
#' and are left out.  The band runs from the lowest singlet component's
#' mean minus \code{width.sd} of its SDs to the highest one's mean plus
#' \code{width.sd} SDs, so each population's own spread sets the width
#' rather than the distance between populations.
#'
#' @param area,height Numeric vectors of the area and height channels.
#' @param width.sd Half-width of each population, in its SDs.
#' @param seed Seed of the subsample (the caller's random stream is
#'   restored).
#'
#' @return \code{c(lowest, highest)} height-to-area ratio of the singlets
#'   (\code{c(0.5, 1.2)} with fewer than 50 usable events).
#'
#' @keywords internal
singlet.ratio.band <- function( area, height, width.sd = 3, seed = 0L ) {
    area <- as.numeric( area )
    height <- as.numeric( height )
    ok <- area > 0 & height > 0
    lr <- log10( height[ ok ] / area[ ok ] )
    lr <- lr[ is.finite( lr ) & lr > -1 & lr < 0.3 ]
    if ( length( lr ) < 50L )
        return( c( 0.5, 1.2 ) )
    fit <- best.mixture( scatter.subsample( lr, seed ), seq_len( ag.defaults$singlet.max.components ) )
    top <- fit$mean[ which.max( fit$weight ) ]
    singlets <- which( fit$mean >= top - log10( ag.defaults$singlet.ratio.step ) &
                       fit$weight >= ag.defaults$singlet.min.weight )
    10^c( min( fit$mean[ singlets ] - width.sd * fit$sd[ singlets ] ),
          max( fit$mean[ singlets ] + width.sd * fit$sd[ singlets ] ) )
}


#' Seeded subsample for the scatter mixtures
#'
#' @title Scatter Subsample
#'
#' @param x Numeric vector.
#' @param seed Seed (the caller's random stream is restored).
#'
#' @return \code{x}, or a seeded subsample of
#'   \code{ag.defaults$scatter.fit.events} of its values.
#'
#' @keywords internal
scatter.subsample <- function( x, seed = 0L ) {
    n <- ag.defaults$scatter.fit.events
    if ( length( x ) <= n ) return( x )
    x[ seeded.call( seed, function() sample.int( length( x ), n ) ) ]
}


#' Gaussian mixture with the number of components chosen by BIC
#'
#' @title Best Mixture
#'
#' @param x Numeric vector.
#' @param components Numbers of components to try.
#'
#' @return The \code{\link{fit.mixture}} result with the lowest BIC.
#'
#' @keywords internal
best.mixture <- function( x, components ) {
    fits <- lapply( components, function( k ) fit.mixture( x, k ) )
    fits[[ which.min( vapply( fits, `[[`, numeric( 1 ), "bic" ) ) ]]
}


#' One-threshold gate
#'
#' @title 1dsep Gate Boundary
#'
#' @inheritParams calculate.gate
#'
#' @return Named list of boundary entries.
#'
#' @keywords internal
calc.1dsep <- function( data, gate.def, ctx ) {
    gp <- gate.def$gate.param %||% list()
    gp[[ "tail.fraction" ]] <- axis.tail.fraction( gate.def, "x", ctx$tail.fraction )
    q  <- trim.quantile( gp )
    ch <- gate.def$gate.marker.x
    full <- data[ , ch ]
    view.ch <- gate.def$gate.marker.y
    view <- if ( has.value( view.ch ) && view.ch %in% colnames( data ) ) data[ , view.ch ] else NULL
    fixed.curve <- gp[[ "fixed.curve.x" ]]
    if ( is.matrix( fixed.curve ) && !is.null( view ) )
        return( threshold.boundaries( gate.def, fixed.curve[ 1, 2 ], NA_real_, full, view, ctx,
                                      curves = list( x = fixed.curve ) ) )
    gap <- bends.along.gap( gate.def, "x" ) && !is.null( view )
    along.gap <- function( t ) {
        knots <- gap.knots( ctx, gate.def, "x", trim.events( cbind( full, view ), q ), t )
        threshold.boundaries( gate.def, if ( is.null( knots ) ) t else knots[ 1, 2 ], NA_real_, full, view, ctx,
                              curves = list( x = knots ) )
    }
    fixed <- gp[[ "fixed.threshold.x" ]]
    if ( has.value( fixed ) && gap && isTRUE( gp$bend.x ) ) return( along.gap( as.numeric( fixed ) ) )
    if ( has.value( fixed ) )
        return( threshold.boundaries( gate.def, as.numeric( fixed ), NA_real_, full, NULL, ctx ) )
    if ( identical( gate.def$algorithm, "replicate" ) )
        return( list() )
    algo <- if ( has.value( gate.def$algorithm ) ) gate.def$algorithm else "tail"
    if ( boundary.shape( gate.def, "x" ) == "sloped" && !gap && !is.null( view ) ) {
        pair <- trim.events( cbind( full, view ), q )
        if ( nrow( pair ) >= ag.defaults$min.events ) {
            knots <- sloped.knots( ctx, gate.def, "x", pair[ , 1 ], pair[ , 2 ], algo, gp, "" )
            if ( !is.null( knots ) )
                return( threshold.boundaries( gate.def, knots[ 1, 2 ], NA_real_, full, view, ctx,
                                              curves = list( x = knots ) ) )
        }
    }
    col <- trim.events( full, q )
    if ( length( col ) < ag.defaults$min.events )
        return( list() )
    calc <- crop.to.region( col,
        as.numeric( gp[[ "axis.lo" ]] %||% default.axis.lo( algo ) ),
        as.numeric( gp[[ "axis.hi" ]] %||% ag.defaults$axis.hi ) )
    if ( length( calc ) < ag.defaults$min.events ) calc <- col
    t <- compute.threshold( calc, algo, gp )
    if ( isTRUE( gp[[ "negatives.may.lack" ]] ) && !is.null( ctx$transforms[[ ch ]] ) )
        t <- threshold.without.negatives( calc, t, make.transform( ctx$transforms[[ ch ]] )$forward( 0 ) )
    if ( isTRUE( gp[[ "lower.on.positive" ]] ) && !is.null( view ) ) {
        zero <- if ( is.null( ctx$transforms[[ ch ]] ) ) 0 else make.transform( ctx$transforms[[ ch ]] )$forward( 0 )
        pair <- trim.events( cbind( full, view ), q )
        knots <- stepped.threshold( pair[ , 1L ], pair[ , 2L ], t, zero )
        if ( !is.null( knots ) ) {
            for ( i in 1:2 ) knots[ i, 2L ] <- scaled.threshold( ctx, knots[ i, 2L ], gp, "", ch )
            return( threshold.boundaries( gate.def, knots[ 1L, 2L ], NA_real_, full, view, ctx, curves = list( x = knots ) ) )
        }
    }
    t <- scaled.threshold( ctx, t, gp, "", ch )
    if ( gap ) return( along.gap( t ) )
    threshold.boundaries( gate.def, t, NA_real_, full, NULL, ctx )
}


#' Two-threshold gate
#'
#' @title 2dsep Gate Boundary
#'
#' @description
#' Each threshold is calculated on all events.  With
#' \code{gate.param$within.x} or \code{within.y} set to "+" or "-", that one
#' is calculated on the events on that side of the other threshold only
#' (CCR7 on the CD45RA- cells); with both set, only \code{within.x} counts.
#' With \code{slope.negatives = "gap"} the thresholds are calculated straight
#' and then bent along the gap between the populations
#' (\code{\link{least.density.path}}).
#'
#' @inheritParams calculate.gate
#'
#' @return Named list of boundary entries.
#'
#' @keywords internal
calc.2dsep <- function( data, gate.def, ctx ) {
    gp <- gate.def$gate.param
    q  <- trim.quantile( gp )
    split <- identical( gp$slope.negatives, "split" ) && length( sloped.axes( gate.def ) ) > 0L
    ch <- c( gate.def$gate.marker.x, gate.def$gate.marker.y )
    xy <- trim.events( data[ , ch, drop = FALSE ], q )
    fixed.axis <- function( axis ) has.value( gp[[ paste0( "fixed.threshold.", axis ) ]] ) ||
        is.matrix( gp[[ paste0( "fixed.curve.", axis ) ]] )
    both.fixed <- fixed.axis( "x" ) && fixed.axis( "y" )
    if ( nrow( xy ) < 20L && !both.fixed )
        return( list() )
    default.algo <- if ( has.value( gate.def$algorithm ) ) gate.def$algorithm else "tail"

    axis.params <- function( axis, algo ) {
        p <- gp
        p$tail.fraction <- axis.tail.fraction( gate.def, axis, ctx$tail.fraction )
        p$mixture.components <- gp[[ paste0( "mixture.components.", axis ) ]] %||%
            gp[[ "mixture.components" ]] %||% 2L
        p$mixture.cut <- gp[[ paste0( "mixture.cut.", axis ) ]] %||%
            gp[[ "mixture.cut" ]] %||% "outer"
        p$axis.lo <- as.numeric( gp[[ paste0( "axis.lo.", axis ) ]] %||% if ( split ) 0 else default.axis.lo( algo ) )
        p$axis.hi <- as.numeric( gp[[ paste0( "axis.hi.", axis ) ]] %||% if ( split ) 1 else ag.defaults$axis.hi )
        p
    }

    thresholds <- c( NA_real_, NA_real_ )
    curves <- list()
    within <- c( x = gp[[ "within.x" ]] %||% "", y = gp[[ "within.y" ]] %||% "" )
    if ( all( nzchar( within ) ) ) within[ "y" ] <- ""
    for ( k in order( nzchar( within ) ) ) {
        axis <- c( "x", "y" )[ k ]
        fixed.curve <- gp[[ paste0( "fixed.curve.", axis ) ]]
        if ( is.matrix( fixed.curve ) ) {
            curves[[ axis ]] <- fixed.curve
            thresholds[ k ] <- fixed.curve[ 1, 2 ]
            next
        }
        fixed <- gp[[ paste0( "fixed.threshold.", axis ) ]]
        if ( has.value( fixed ) ) {
            thresholds[ k ] <- as.numeric( fixed )
            next
        }
        algo <- gp[[ paste0( "algorithm.", axis ) ]]
        if ( !has.value( algo ) ) algo <- default.algo
        if ( algo == "replicate" )
            return( list() )
        used <- xy
        if ( nzchar( within[[ k ]] ) ) {
            high <- xy[ , 3L - k ] >= threshold.function( curves[[ c( "y", "x" )[ k ] ]], thresholds[ 3L - k ] )( xy[ , k ] )
            side <- if ( within[[ k ]] == "+" ) high else !high
            if ( sum( side, na.rm = TRUE ) >= ag.defaults$min.events ) used <- xy[ which( side ), , drop = FALSE ]
        }
        col <- used[ , k ]
        params <- axis.params( axis, algo )
        naive <- algo == "mixture" && identical( params$mixture.cut, "naive" )
        if ( nzchar( within[[ k ]] ) ) params$other.cells <- xy[ which( !side ), k ]
        if ( within[[ k ]] == "+" ) params$brighter <- col[ used[ , 3L - k ] >= stats::median( used[ , 3L - k ], na.rm = TRUE ) ]
        if ( naive && ( !nzchar( within[[ k ]] ) || nrow( used ) == nrow( xy ) ) ) params$other.cells <- NULL
        if ( boundary.shape( gate.def, axis ) == "sloped" && !bends.along.gap( gate.def, axis ) ) {
            knots <- sloped.knots( ctx, gate.def, axis, col, used[ , 3L - k ], algo, params,
                                   paste0( ".", axis ) )
            if ( !is.null( knots ) ) {
                curves[[ axis ]] <- knots
                thresholds[ k ] <- knots[ 1, 2 ]
                next
            }
        }
        calc <- crop.to.region( col, params$axis.lo, params$axis.hi )
        if ( length( calc ) < ag.defaults$min.events ) calc <- col
        if ( naive && !is.finite( threshold.naive( calc, params$other.cells ) ) )
            ctx$notes <- c( ctx$notes, sprintf( "%s: no clear naive cells on the side given by the other marker; threshold calculated on all cells", ch[ k ] ) )
        t <- compute.threshold( calc, algo, params )
        thresholds[ k ] <- scaled.threshold( ctx, t, gp, paste0( ".", axis ),
                                             axis.channel( gate.def, axis ) )
    }
    for ( k in 1:2 ) {
        axis <- c( "x", "y" )[ k ]
        if ( !bends.along.gap( gate.def, axis ) || is.matrix( curves[[ axis ]] ) ||
             fixed.axis( axis ) && !isTRUE( gp[[ paste0( "bend.", axis ) ]] ) ) next
        other <- thresholds[ 3L - k ]
        side <- within[[ k ]]
        curves[[ axis ]] <- gap.knots( ctx, gate.def, axis, xy[ , c( k, 3L - k ), drop = FALSE ], thresholds[ k ],
            if ( nzchar( side ) && is.finite( other ) ) function( v ) if ( side == "+" ) v >= other else v < other )
    }
    for ( a in names( curves ) ) thresholds[ match( a, c( "x", "y" ) ) ] <- curves[[ a ]][ 1, 2 ]
    threshold.boundaries( gate.def, thresholds[ 1 ], thresholds[ 2 ],
                          data[ , ch[ 1 ] ], data[ , ch[ 2 ] ], ctx, curves = curves )
}


#' Boundary entries of a threshold gate
#'
#' @title Threshold Boundaries
#'
#' @param gate.def Gate definition.
#' @param tx,ty Thresholds (\code{ty} \code{NA} for 1dsep).
#' @param x.values,y.values Events on each axis (for the drawing limits); a
#'   sloped 1dsep threshold is drawn against its view channel
#'   (\code{y.values}).
#' @param ctx Calculation context.
#' @param curves Named list axis -> knots of the axes whose thresholds are
#'   sloped; their entries keep the knots as \code{curve.x} /
#'   \code{curve.y} and their outlines follow them.
#'
#' @return Named list of boundary entries; outlines are drawn to the
#'   display limits, thresholds are open-ended.
#'
#' @keywords internal
threshold.boundaries <- function( gate.def, tx, ty, x.values = NULL, y.values = NULL,
                                  ctx = gate.context(), curves = list() ) {
    curves <- Filter( function( k ) is.matrix( k ) && nrow( k ) >= 2L, curves )
    shift <- vapply( c( x = "x", y = "y" ), threshold.shift, numeric( 1 ), gate.param = gate.def$gate.param )
    tx <- tx + shift[[ "x" ]]
    ty <- ty + shift[[ "y" ]]
    for ( a in names( curves ) ) curves[[ a ]] <- shift.knots( curves[[ a ]], shift[[ a ]] )
    if ( !is.null( curves$x ) ) tx <- curves$x[ 1L, 2L ]
    if ( !is.null( curves$y ) ) ty <- curves$y[ 1L, 2L ]
    kx <- curves$x
    ky <- curves$y
    xl <- axis.limits.of( ctx, gate.def$gate.marker.x, x.values )
    x.lo <- min( xl[ 1 ], tx )
    x.hi <- max( xl[ 2 ], tx )
    regions <- population.regions( gate.def )
    out <- list()
    if ( identical( gate.def$gate.type, "1dsep" ) ) {
        if ( !is.null( kx ) ) {
            yl <- axis.limits.of( ctx, gate.def$gate.marker.y, y.values )
            x.lo <- min( x.lo, kx[ , 2 ] )
            x.hi <- max( x.hi, kx[ , 2 ] )
            y.lo <- min( yl[ 1 ], kx[ , 1 ] )
            y.hi <- max( yl[ 2 ], kx[ , 1 ] )
        }
        for ( p in names( regions ) ) {
            if ( !is.null( kx ) ) {
                out[[ p ]] <- list( boundary = sloped.side.polygon( kx, regions[[ p ]], x.lo, x.hi, y.lo, y.hi ),
                                    threshold.x = tx, threshold.y = NA_real_,
                                    region = regions[[ p ]], curve.x = kx )
                next
            }
            box <- if ( regions[[ p ]] == "below" ) rect.polygon( x.lo, tx ) else rect.polygon( tx, x.hi )
            out[[ p ]] <- list( boundary = box, threshold.x = tx, threshold.y = NA_real_,
                                region = regions[[ p ]] )
        }
        return( out )
    }
    yl <- axis.limits.of( ctx, gate.def$gate.marker.y, y.values )
    y.lo <- min( yl[ 1 ], ty )
    y.hi <- max( yl[ 2 ], ty )
    if ( !is.null( kx ) ) {
        x.lo <- min( x.lo, kx[ , 2 ] )
        x.hi <- max( x.hi, kx[ , 2 ] )
        y.lo <- min( y.lo, kx[ , 1 ] )
        y.hi <- max( y.hi, kx[ , 1 ] )
    }
    if ( !is.null( ky ) ) {
        y.lo <- min( y.lo, ky[ , 2 ] )
        y.hi <- max( y.hi, ky[ , 2 ] )
        x.lo <- min( x.lo, ky[ , 1 ] )
        x.hi <- max( x.hi, ky[ , 1 ] )
    }
    fx <- threshold.function( kx, tx )
    fy <- threshold.function( ky, ty )
    for ( p in names( regions ) ) {
        boundary <- if ( length( curves ) )
            sloped.region.polygon( regions[[ p ]], fx, fy, x.lo, x.hi, y.lo, y.hi )
        else region.polygon( regions[[ p ]], tx, ty, x.lo, x.hi, y.lo, y.hi )
        out[[ p ]] <- list( boundary = boundary, threshold.x = tx, threshold.y = ty,
                            region = regions[[ p ]] )
        for ( a in names( curves ) )
            out[[ p ]][[ paste0( "curve.", a ) ]] <- curves[[ a ]]
    }
    out
}


#' Polygon gate (cells, all, ellipse)
#'
#' @title Free Gate Boundary
#'
#' @inheritParams calculate.gate
#'
#' @return Named list of boundary entries (\code{\link{free.entries}}).
#'
#' @keywords internal
calc.free <- function( data, gate.def, ctx ) {
    gp  <- gate.def$gate.param
    q   <- as.numeric( gp[[ "quantile.trim" ]] %||% ag.defaults$quantile.trim )
    pops <- free.populations( gate.def )
    x.ch <- gate.def$gate.marker.x
    y.ch <- gate.def$gate.marker.y
    entry <- function( poly, rng = NULL ) {
        e <- list( boundary = poly, threshold.x = NA_real_, threshold.y = NA_real_,
                   region = "inside" )
        if ( !is.null( rng ) ) e$range <- rng
        free.entries( e, pops )
    }
    if ( identical( gate.def$algorithm, "cells" ) && has.value( y.ch ) )
        return( calc.cells( data, gate.def, ctx, pops ) )
    if ( identical( gate.def$algorithm, "landmarks" ) && has.value( y.ch ) )
        return( calc.landmark.cells( data, gate.def, ctx, pops ) )
    if ( identical( gate.def$algorithm, "lymphocytes" ) && has.value( y.ch ) )
        return( calc.lymphocytes( data, gate.def, ctx, pops ) )
    if ( identical( gate.def$algorithm, "not_debris" ) && has.value( y.ch ) )
        return( calc.not.debris( data, gate.def, ctx, pops ) )
    if ( !has.value( y.ch ) ) {
        col <- trim.events( data[ , x.ch ], q )
        if ( length( col ) < ag.defaults$min.events )
            return( list() )
        return( entry( rect.polygon( min( col ), max( col ) ), c( min( col ), max( col ) ) ) )
    }
    cols <- trim.events( data[ , c( x.ch, y.ch ), drop = FALSE ], q )
    if ( nrow( cols ) < 4L )
        return( list() )
    poly <- if ( identical( gate.def$algorithm, "ellipse" ) ) ellipse.polygon( cols )
            else convex.hull.polygon( cols )
    if ( is.null( poly ) ) list() else entry( poly )
}


#' Populations of a free gate
#'
#' @title Free Gate Populations
#'
#' @description
#' The population the polygon keeps (the first whose region is not
#' "outside") and every population with region "outside" (the rest of the
#' gate's events), in gate order.
#'
#' @param gate.def Gate definition.
#'
#' @return Named character vector population -> "inside" or "outside";
#'   \code{c(in = "inside")} when the gate names no population.
#'
#' @keywords internal
free.populations <- function( gate.def ) {
    regions <- population.regions( gate.def )
    outside <- regions == "outside"
    keep <- outside | seq_along( regions ) %in% which( !outside )[ 1L ]
    pops <- ifelse( outside, "outside", "inside" )[ keep ]
    names( pops ) <- names( regions )[ keep ]
    if ( length( pops ) ) pops else c( `in` = "inside" )
}


#' Boundary entries of a free gate
#'
#' @title Free Gate Entries
#'
#' @param e Boundary entry of the polygon.
#' @param pops Populations (\code{\link{free.populations}}).
#'
#' @return Named list population -> \code{e} with the population's region.
#'
#' @keywords internal
free.entries <- function( e, pops ) {
    out <- lapply( unname( pops ), function( r ) { e$region <- r; e } )
    stats::setNames( out, names( pops ) )
}


#' Cell gate on two scatter channels
#'
#' @title Cells Gate Boundary
#'
#' @description
#' A rectangle whose lower side on the forward-scatter axis
#' (\code{debris.axis}, "x" or "y") is the debris cut (\code{\link{debris.cut}},
#' multiplied by the threshold factor); on the events above the cut, the
#' other sides are where each axis's density falls to \code{edge.density}
#' (per axis \code{edge.density.x} / \code{edge.density.y}, default 0.002)
#' of its peak.  \code{cell.side = "debris"} keeps the events below the cut
#' instead.  A saturated pile at the top of either axis is cut off.
#'
#' @inheritParams calculate.gate
#' @param pops Populations (\code{\link{free.populations}}).
#'
#' @return Named list of boundary entries (\code{\link{free.entries}}).
#'
#' @keywords internal
calc.cells <- function( data, gate.def, ctx, pops ) {
    gp <- gate.def$gate.param
    q  <- as.numeric( gp[[ "quantile.trim" ]] %||% ag.defaults$quantile.trim )
    chans <- c( gate.def$gate.marker.x, gate.def$gate.marker.y )
    xy <- data[ , chans, drop = FALSE ]
    if ( nrow( xy ) < 50L )
        return( list() )
    d <- if ( identical( gp[[ "debris.axis" ]], "y" ) ) 2L else 1L
    sat <- as.numeric( gp[[ "saturation.fraction" ]] %||% 5e-4 )
    piles <- lapply( 1:2, function( k ) saturation.cut( xy[ , k ], sat ) )
    on <- rep( TRUE, nrow( xy ) )
    for ( k in 1:2 ) if ( !is.null( piles[[ k ]] ) ) on <- on & xy[ , k ] < piles[[ k ]]
    if ( sum( on ) >= 50L ) xy <- xy[ on, , drop = FALSE ]
    cut <- scaled.threshold( ctx, debris.cut( xy[ , d ], gp ), gp, "", chans[ d ] )
    debris <- identical( gp[[ "cell.side" ]], "debris" )
    kept <- if ( debris ) xy[ xy[ , d ] < cut, , drop = FALSE ] else xy[ xy[ , d ] >= cut, , drop = FALSE ]
    if ( nrow( kept ) < 50L ) kept <- xy
    bounds <- matrix( NA_real_, 2L, 2L )
    for ( k in 1:2 ) {
        edge <- as.numeric( gp[[ paste0( "edge.density.", c( "x", "y" )[ k ] ) ]] %||%
                            gp[[ "edge.density" ]] %||% ag.defaults$edge.density )
        lh <- kde.extent( trim.events( kept[ , k ], q ), edge )
        if ( k == d ) {
            if ( debris ) lh[ 2 ] <- cut else lh[ 1 ] <- cut
        }
        if ( !is.null( piles[[ k ]] ) ) lh[ 2 ] <- min( lh[ 2 ], piles[[ k ]] )
        bounds[ k, ] <- lh
    }
    free.entries( list(
        boundary = rect.polygon( bounds[ 1, 1 ], bounds[ 1, 2 ], bounds[ 2, 1 ], bounds[ 2, 2 ] ),
        threshold.x = NA_real_, threshold.y = NA_real_, region = "inside" ), pops )
}


#' Everything but the debris corner of a scatter plot
#'
#' @title Not-Debris Gate Boundary
#'
#' @description
#' The events of a forward against side scatter plot above the curve
#' \eqn{FSC^w \times SSC^{2-w}} = constant placed by
#' \code{\link{not.debris.cut}}, out to the axis limits (or just below a
#' saturated pile).  Cells are kept wherever they sit on forward scatter, so
#' a population that moves between samples (neutrophils in fixed whole
#' blood) is not cut by a forward-scatter threshold.  With no debris
#' population the gate is the whole plot.
#'
#' With \code{debris.majority = TRUE} the corner population is the large
#' majority (e.g. PBMC below granulocytes on side scatter against CD15) and
#' the cells kept are the minority above it (\code{\link{not.debris.cut}});
#' with no such minority the polygon is empty.  A population with region
#' "outside" holds the events below the curve.
#'
#' The cut is placed with equal weights (\eqn{w = 1}); its pivot is the
#' point on that curve at the median log forward-to-side ratio of the events
#' near it.  \code{debris.fsc.weight} (\eqn{w}, default 1, within
#' \code{ag.defaults$debris.fsc.weight.range}) turns the curve about the
#' pivot, changing its shape only: above 1 it leans towards a cut on
#' forward scatter, below 1 towards a cut on side scatter.
#' \code{threshold.factor} then moves the curve out from the corner (above
#' 1) or in towards it (below 1) by that factor on both axes.
#' \code{debris.gap} and \code{debris.majority} are passed to
#' \code{\link{not.debris.cut}}.
#'
#' @inheritParams calculate.gate
#' @param pops Populations (\code{\link{free.populations}}).
#'
#' @return Named list of boundary entries (\code{\link{free.entries}}).
#'
#' @keywords internal
calc.not.debris <- function( data, gate.def, ctx, pops ) {
    gp <- gate.def$gate.param
    chans <- c( gate.def$gate.marker.x, gate.def$gate.marker.y )
    xy <- data[ , chans, drop = FALSE ]
    if ( nrow( xy ) < 50L )
        return( list() )
    sat <- as.numeric( gp[[ "saturation.fraction" ]] %||% 5e-4 )
    lims <- lapply( 1:2, function( k ) {
        lh <- axis.limits.of( ctx, chans[ k ], xy[ , k ] )
        pile <- saturation.cut( xy[ , k ], sat )
        if ( !is.null( pile ) ) lh[ 2L ] <- min( lh[ 2L ], pile )
        lh
    } )
    x0 <- lims[[ 1 ]][ 1 ]; x1 <- lims[[ 1 ]][ 2 ]
    y0 <- lims[[ 2 ]][ 1 ]; y1 <- lims[[ 2 ]][ 2 ]
    entry <- function( poly ) free.entries( list( boundary = unname( poly ),
        threshold.x = NA_real_, threshold.y = NA_real_, region = "inside" ), pops )
    on <- xy[ , 1L ] > 0 & xy[ , 2L ] > 0 & xy[ , 1L ] < x1 & xy[ , 2L ] < y1
    if ( sum( on ) < 50L )
        return( list() )
    lx <- log10( xy[ on, 1L ] )
    ly <- log10( xy[ on, 2L ] )
    s <- lx + ly
    majority <- isTRUE( as.logical( gp[[ "debris.majority" ]] %||% ag.defaults$debris.majority ) )
    cut <- not.debris.cut( s, as.numeric( gp[[ "debris.gap" ]] %||% ag.defaults$debris.gap ),
                           majority = majority )
    if ( is.null( cut ) )
        return( entry( if ( majority ) matrix( numeric( 0 ), 0L, 2L ) else rect.polygon( x0, x1, y0, y1 ) ) )
    near <- abs( s - cut ) <= 0.1
    d <- stats::median( if ( sum( near ) >= 20L ) ( lx - ly )[ near ] else lx - ly )
    wr <- ag.defaults$debris.fsc.weight.range
    wx <- min( max( as.numeric( gp[[ "debris.fsc.weight" ]] %||% ag.defaults$debris.fsc.weight ),
                    wr[ 1 ] ), wr[ 2 ] )
    wy <- 2 - wx
    cut <- wx * ( cut + d ) / 2 + wy * ( cut - d ) / 2
    cut <- cut + ( wx + wy ) * log10( threshold.factor( gp, "" ) )
    curve.y <- function( v ) 10^( ( cut - wx * log10( v ) ) / wy )
    curve.x <- function( v ) 10^( ( cut - wy * log10( v ) ) / wx )
    floor <- 1e-6 * max( x1, y1 )
    xa <- max( x0, curve.x( y1 ), floor )
    xb <- min( x1, curve.x( max( y0, floor ) ) )
    if ( !( xb > xa ) )
        return( entry( rect.polygon( x0, x1, y0, y1 ) ) )
    xs <- exp( seq( log( xa ), log( xb ), length.out = ag.slope$curve.points ) )
    poly <- cbind( xs, curve.y( xs ) )
    if ( xb < x1 ) poly <- rbind( poly, c( x1, curve.y( xb ) ) )
    entry( rbind( poly, c( x1, y1 ), c( xa, y1 ), poly[ 1L, ] ) )
}


#' Cut between debris and cells on summed log scatter
#'
#' @title Not-Debris Cut
#'
#' @description
#' Cut on \eqn{s = \log_{10}(FSC) + \log_{10}(SSC)} between the debris and
#' the cells.  A Gaussian mixture (2 to
#' \code{ag.defaults$not.debris.max.components} components, chosen by BIC)
#' is fitted to \eqn{s} (a seeded subsample of at most
#' \code{ag.defaults$scatter.fit.events}).  The main cell component is the
#' heaviest of all but the lowest one; every component whose mean lies at
#' least \code{gap} below it is debris.  The cut is the lowest point above
#' the debris means and below the main mean where the debris components'
#' posterior falls below 0.5.
#'
#' With \code{majority = TRUE} the corner population is the large majority
#' and the cells a minority above it: the corner component is the heaviest,
#' the cell components are those whose mean lies at least \code{gap} above
#' it, and the cut is the lowest point above the means of all other
#' components (the corner and any between it and the cells) and below the
#' lowest cell mean where the cell components' posterior reaches 0.5.
#'
#' On a scatter plot the cut is the curve
#' forward \eqn{\times} side = constant, which follows the edge of the
#' debris corner, so cells low on forward scatter but higher on side
#' scatter stay above it.
#'
#' @param s Numeric vector of summed log10 scatter values.
#' @param gap Smallest distance (log10 units) of a debris component's mean
#'   below the main cell component's (with \code{majority}, of a cell
#'   component's mean above the corner component's).
#' @param seed Seed of the subsample (the caller's random stream is
#'   restored).
#' @param majority Logical: the corner population is the heaviest
#'   component.
#'
#' @return Numeric cut, or \code{NULL} when there is no debris population
#'   (with \code{majority}, no cell population).
#'
#' @keywords internal
not.debris.cut <- function( s, gap = ag.defaults$debris.gap, seed = 0L, majority = FALSE ) {
    s <- as.numeric( s )
    s <- s[ is.finite( s ) ]
    if ( length( s ) < 50L )
        return( NULL )
    fit <- best.mixture( scatter.subsample( s, seed ), 2:ag.defaults$not.debris.max.components )
    if ( majority ) {
        corner <- which.max( fit$weight )
        cells <- which( fit$mean >= fit$mean[ corner ] + gap )
        if ( !length( cells ) )
            return( NULL )
        lo <- max( fit$mean[ -cells ] )
        hi <- min( fit$mean[ cells ] )
    } else {
        o <- order( fit$mean )
        rest <- o[ -1L ]
        main <- rest[ which.max( fit$weight[ rest ] ) ]
        debris <- which( fit$mean <= fit$mean[ main ] - gap )
        if ( !length( debris ) )
            return( NULL )
        lo <- max( fit$mean[ debris ] )
        hi <- fit$mean[ main ]
    }
    grid <- seq( stats::quantile( s, 0.001, names = FALSE ), stats::quantile( s, 0.999, names = FALSE ),
                 length.out = 512L )
    dens <- vapply( seq_along( fit$mean ), function( j )
        fit$weight[ j ] * stats::dnorm( grid, fit$mean[ j ], fit$sd[ j ] ), numeric( length( grid ) ) )
    dens <- matrix( dens, ncol = length( fit$mean ) )
    cell.side <- if ( majority ) rowSums( dens[ , cells, drop = FALSE ] ) / rowSums( dens ) >= 0.5
                 else rowSums( dens[ , debris, drop = FALSE ] ) / rowSums( dens ) < 0.5
    between <- grid > lo & grid < hi & cell.side
    if ( any( between, na.rm = TRUE ) ) grid[ which( between )[ 1L ] ] else NULL
}


#' Debris cut of a cells gate
#'
#' @title Debris Cut
#'
#' @description
#' Forward-scatter value separating debris and dead cells from the cells,
#' before any threshold factor.  Off-scale events and a saturated pile are
#' left out (\code{\link{saturation.cut}}) and the rest quantile-trimmed;
#' the density used below leaves out the top 1\% of the values (off-scale
#' events would otherwise stretch its grid).  Then, in order:
#' \enumerate{
#'   \item the density minimum between the two highest density peaks, when
#'     it is a dip (density at most \code{debris.valley.max}, default 0.5,
#'     of the lower peak) with at least half of the events above it (debris
#'     and cells as two peaks, e.g. adipose tissue);
#'   \item else the gate's \code{debris.algorithm} (default "mixture") on
#'     the values cropped to the \code{axis.lo}/\code{axis.hi} window, with
#'     the gate's own parameters, when the density at the cut is at most
#'     \code{debris.max.density} (default 0.5) of the highest density above
#'     it (the cells' peak, whether or not debris is the tallest peak
#'     overall).  The mixture is fitted on log10 scatter, where debris, dead
#'     cells and live cells are each close to a normal distribution (on a
#'     linear axis the cells' long right tail takes a component of its
#'     own), with \code{mixture.components} components (default 3) cut at
#'     \code{mixture.cut} (default "upper", between the two highest): debris
#'     and dead cells below, live cells above;
#'   \item else the lower point where the density falls to
#'     \code{edge.density} (default 0.002) of its peak: there is no debris
#'     population to separate (e.g. spleen after singlet gating).
#' }
#'
#' @param x Forward-scatter values.
#' @param gate.param Gate parameters.
#'
#' @return Numeric cut.
#'
#' @keywords internal
debris.cut <- function( x, gate.param = list() ) {
    gp <- gate.param
    x <- as.numeric( x )
    pile <- saturation.cut( x, as.numeric( gp[[ "saturation.fraction" ]] %||% 5e-4 ) )
    if ( !is.null( pile ) ) x <- x[ x < pile ]
    col <- trim.events( x, as.numeric( gp[[ "quantile.trim" ]] %||% ag.defaults$quantile.trim ) )
    if ( length( col ) < ag.defaults$min.events )
        return( if ( length( col ) ) min( col ) else 0 )
    k <- kde.grid( col[ col <= stats::quantile( col, 0.99, names = FALSE ) ] )
    peaks <- find.peaks( k$density )
    if ( length( peaks ) >= 2L ) {
        top <- sort( peaks[ order( k$density[ peaks ], decreasing = TRUE ) ][ 1:2 ] )
        v <- top[ 1L ] + which.min( k$density[ top[ 1L ]:top[ 2L ] ] ) - 1L
        valley.max <- as.numeric( gp[[ "debris.valley.max" ]] %||% ag.defaults$debris.valley.max )
        if ( k$density[ v ] <= valley.max * min( k$density[ top ] ) && mean( col > k$grid[ v ] ) >= 0.5 )
            return( k$grid[ v ] )
    }
    falloff <- kde.extent( col, as.numeric( gp[[ "edge.density" ]] %||% ag.defaults$edge.density ) )[ 1L ]
    algo <- gp[[ "debris.algorithm" ]]
    if ( !has.value( algo ) || !( algo %in% ag.threshold.algorithms ) )
        algo <- ag.defaults$debris.algorithm
    calc <- crop.to.region( col,
        as.numeric( gp[[ "axis.lo" ]] %||% default.axis.lo( algo ) ),
        as.numeric( gp[[ "axis.hi" ]] %||% ag.defaults$axis.hi ) )
    if ( length( calc ) < ag.defaults$min.events ) calc <- col
    t <- if ( algo == "mixture" ) {
        positive <- calc[ calc > 0 ]
        if ( length( positive ) )
            10^threshold.mixture( log10( positive ),
                as.integer( gp[[ "mixture.components" ]] %||% ag.defaults$debris.mixture.components ),
                as.character( gp[[ "mixture.cut" ]] %||% ag.defaults$debris.mixture.cut ) )
        else 0
    } else compute.threshold( calc, algo, gp )
    above <- k$grid > t
    if ( !any( above ) )
        return( falloff )
    rel <- stats::approx( k$grid, k$density, t, rule = 2 )$y / max( k$density[ above ] )
    max.density <- as.numeric( gp[[ "debris.max.density" ]] %||% ag.defaults$debris.max.density )
    if ( rel <= max.density ) t else falloff
}


#' Extent of the dense part of a distribution
#'
#' @title Density Extent
#'
#' @param x Numeric vector.
#' @param rel.density Fraction of the peak density.
#'
#' @return \code{c(lo, hi)}: the lowest and highest points where the
#'   density is at least \code{rel.density} of its peak.
#'
#' @keywords internal
kde.extent <- function( x, rel.density = ag.defaults$edge.density ) {
    x <- as.numeric( x )
    if ( length( x ) < 20L || max( x ) == min( x ) )
        return( if ( length( x ) ) range( x ) else c( 0, 0 ) )
    k <- kde.grid( x )
    keep <- which( k$density >= rel.density * max( k$density ) )
    k$grid[ c( keep[ 1L ], keep[ length( keep ) ] ) ]
}


#' Cut below a saturated pile or the top of scale
#'
#' @title Saturation Cut
#'
#' @description
#' Events above the top of scale (\code{ag.defaults$scale.top}, 1 on the
#' display scale: the instrument's top of range T) are off scale; a pile of
#' events within 0.1\% of the top of scale of the maximum on-scale value is
#' saturated.  Both are left
#' out of scatter gate calculations.
#'
#' @param values Numeric vector.
#' @param min.fraction Fraction of events at the maximum that counts as a
#'   pile.
#'
#' @return Value just below the pile, the top of scale when there are
#'   off-scale events and no pile, or \code{NULL} when there is neither.
#'
#' @keywords internal
saturation.cut <- function( values, min.fraction = 5e-4 ) {
    values <- as.numeric( values )
    top <- ag.defaults$scale.top
    off <- if ( any( values > top ) ) top else NULL
    values <- values[ values <= top ]
    if ( length( values ) == 0L ) return( off )
    edge <- max( values ) - 1e-3 * top
    if ( mean( values >= edge ) <= min.fraction ) return( off )
    edge - 1e-3 * top
}


#' Convex hull of events
#'
#' @title Convex Hull Polygon
#'
#' @param xy Two-column matrix.
#'
#' @return Closed polygon, or \code{NULL}.
#'
#' @keywords internal
convex.hull.polygon <- function( xy ) {
    h <- grDevices::chull( xy[ , 1 ], xy[ , 2 ] )
    if ( length( h ) < 3L ) return( NULL )
    unname( xy[ c( h, h[ 1 ] ), , drop = FALSE ] )
}


#' Ellipse of events as a polygon
#'
#' @title Ellipse Polygon
#'
#' @description
#' The \code{n.sd} standard-deviation ellipse of the events as an
#' \code{n.points}-vertex polygon of the same area (models saved with the
#' retired "ellipse" algorithm).
#'
#' @param xy Two-column matrix.
#' @param n.points Number of vertices.
#' @param n.sd Size in standard deviations.
#'
#' @return Closed polygon, or \code{NULL}.
#'
#' @keywords internal
ellipse.polygon <- function( xy, n.points = 10L, n.sd = 3 ) {
    e <- tryCatch( eigen( stats::cov( xy ), symmetric = TRUE ), error = function( e ) NULL )
    if ( is.null( e ) ) return( NULL )
    vals <- rev( e$values )
    vecs <- e$vectors[ , 2:1 ]
    k <- sqrt( 2 * pi / ( n.points * sin( 2 * pi / n.points ) ) )
    a <- k * n.sd * sqrt( abs( vals[ 1 ] ) )
    b <- k * n.sd * sqrt( abs( vals[ 2 ] ) )
    angle <- atan2( vecs[ 2, 1 ], vecs[ 1, 1 ] )
    t <- seq( 0, 2 * pi, length.out = n.points + 1L )[ seq_len( n.points ) ]
    xr <- a * cos( t ) * cos( angle ) - b * sin( t ) * sin( angle ) + mean( xy[ , 1 ] )
    yr <- a * cos( t ) * sin( angle ) + b * sin( t ) * cos( angle ) + mean( xy[ , 2 ] )
    cbind( c( xr, xr[ 1 ] ), c( yr, yr[ 1 ] ) )
}
