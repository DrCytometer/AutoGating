# flowjo_review.R
#
# Data-driven conversion of imported gates (shapes as drawn in FlowJo) into
# trainable gates, following Honeychrome's review of imported gates
# (ag_review).  The events are gated with the hierarchy as imported; each
# imported gate is then judged on its parent population's events.
#
#   Side of a threshold: a gate with one drawn shape is on the positive side
#   of every marker on which the shape lies wholly above the channel's raw
#   zero.  Where it reaches zero or below, its lowest corner does not tell
#   the side (a leaning gate around double positives dips below zero), so
#   the sides are those whose best pair of thresholds reproduces the events
#   in the shape, when that is at least fj.review$side.margin better than
#   the sides given at import (fj.drawn.side).  Three quadrants have to
#   agree that much better than one.
#   Threshold axes: both tail and a 2-component mixture are scored on every
#   axis by how well their thresholds reproduce the shapes as drawn (the
#   agreement below), and on an axis whose drawn edge is the lower or upper
#   of two distinct edges drawn on that channel by sibling gates (PD1+ at
#   0.39 beside gcTfh at 0.669) also a 3-component mixture cut between its
#   lower or upper two components.  Tail is the default: an axis takes a
#   mixture only when that mixture agrees at least fj.review$mixture.margin
#   better than tail (with the other axis as chosen).
#     "blend" is a candidate beside them.
#   Where the marker is expected on more than half of the parent, by the
#     population names and the table of marker_expression.R, tail is
#     no candidate where a population above can give the threshold, and
#     otherwise replaced by the algorithm that recommend.algorithm() gives.
#   1dsep gates with less than 5% of the parent below the channel's raw
#     zero and more than 40% of it drawn positive, with an anchor population
#     (viable cells) above the gate: "replicate", the threshold calculated
#     on the anchor, with the 25% rule on the anchor's share above the drawn
#     threshold (the gate's own events cannot place the threshold).
#   Markers that more than fj.review$upstream.from of the parent is drawn
#     positive for: too few negative cells are left there to find the threshold, so it is
#     "replicate" with a mixture on a population above that has negative
#     cells (at most fj.review$upstream.positive positive), at the anchor
#     population at the highest: the nearest one, unless a higher one agrees
#     at least fj.review$mixture.margin better.  Gates drawn at the same
#     place share that population where both lie below it.
#     tail or a mixture on the parent is kept only when it agrees at least
#     fj.review$mixture.margin better, or fj.review$upstream.margin where at
#     most half of the population above carries the marker.
#   Outliers below the negatives: where they put tail more than
#     fj.review$outlier.ratio times as far above the negatives' peak as
#     robust_tail, on the parent or on the population that it is gated from,
#     robust_tail is the default, and tail has to agree better by
#     fj.review$mixture.margin.
#   2dsep gates: a marker drawn positive on less than
#     fj.review$low.positive of the parent takes "tail" or "blend": too few
#     positives for a mixture.
#   CCR7 or CD62L of CD4 T cells drawn against CD45RA or CD45RO: always a
#     mixture on the memory cells, those on one side of the other threshold
#     (fj.memory.markers), whatever the agreement.
#   FOXP3 against CD127 (Tregs), CD56 against CD16 on NK cells, CD3 against
#     CD27 on B cells and CD123 against CD45: always a split boundary on the
#     first marker (ag.split.markers, fit.split.threshold), whatever the
#     agreement; for CD123 without a threshold on CD45.
#   Two or three levels: both cuts of a 3-component mixture are candidates
#     where the expression table gives the marker three or more levels in the
#     parent (fj.expected.levels: CD56 dim and bright), and one of them where
#     gates on the parent or below it draw two distinct edges on the marker.
#     A cut has to stay in place when the number of events changes.
#   Without a fit (too few events), per axis: at least 40% of the parent
#     below zero, "tail"; a parent whose 2-component fit is cleanly
#     separated (Ashman's D at least fj.review$bimodal.ashman.d), "mixture";
#     otherwise the 25% rule: "mixture" when more than 25% of the parent is
#     drawn positive, else "tail".
#   2dsep gates: when no drawn shape's edges on one axis leave out more than
#     1% of the parent's events within the shape's band on the other axis,
#     that axis separates nothing, and the gate becomes 1dsep on the other
#     axis (when neither separates, a marker is kept over scatter).  For a
#     single shape only the edge on the side of its region counts, unless
#     both edges together leave out more than fj.review$separates.both.  A
#     single shape with one leaning edge that is the separating edge of both
#     axes (a quadrant drawn under a diagonal stream) becomes 1dsep too: its
#     '-' axis is dropped and the other separates, sloped.
#   Sloped thresholds: every threshold of a gate drawn on two markers.  An
#     axis is straight where that agrees at least fj.review$straight.margin
#     better, unless a drawn shape's separating edge leans across the plot: it
#     moves at least fj.review$sloped.edge.min transformed units over the
#     middle 80% of the shape's extent on the other channel, and steadily
#     (|Spearman| at least fj.review$sloped.edge.monotone, which an ellipse's
#     rounded edge is not).  The rare-population negatives are
#     proposed when the shapes as drawn hold less than
#     fj.review$rare.positive.fraction of the parent on the positive side of
#     every leaning axis, and where they agree better than the main
#     negatives.
#   Scatter shapes: "cells" when the shape lies on the debris (its upper
#     edge on the forward-scatter axis below the density peak: the debris
#     side is kept), or when its lower edge on that axis lies below the peak
#     and leaves out more than fj.review$separates.min of the events in the
#     shape's band (a debris cut).  Cells high on the other axis (monocytes
#     on side scatter: more than fj.review$mostly.positive of the band lies
#     below the shape) are 1dsep there with "mixture".  A single shape that cuts elsewhere
#     becomes a threshold gate on the edges that leave out events (more
#     than fj.review$separates.min, the larger of an axis's two edges): on
#     both scatter axes a 2dsep gate, on one a 1dsep gate (NK cells: below a
#     side-scatter cut); its algorithms follow the threshold rules above.
#   Gates kept as drawn: where the thresholds of the converted gate lose a
#     small population, or agree little with the whole gate, the gate stays as
#     drawn (fj.lost.populations), unless it has a rule that applies
#     whatever the agreement.
#   Repeated gates: a threshold gate drawn on the same channels as a gate
#     above it, with drawn edges within fj.review$repeat.edge of that gate's,
#     only splits its parent again on thresholds that defined it; it is
#     reported (column repeats), not changed.
#
# Agreement of a candidate is the mean over the drawn populations of the
# events in both the drawn and the calculated population divided by the
# events in the larger of the two.  The agreement reported in the proposals
# is NA when, on any threshold axis, less than 2% of the parent or fewer
# than 50 events are drawn positive (nothing to agree on); it does not
# affect the choice of candidate.  At most 10,000 parent events are used
# per gate (seeded subsample).  Honeychrome's interactive split of 2dsep
# gates into 1-D gates is not part of this conversion.


fj.review <- list( centred.below.zero = 0.40, spans.zero.below = 0.05, replicate.positive = 0.40,
                   mostly.positive = 0.50, upstream.from = 0.40, upstream.positive = 0.80,
                   side.margin = 0.05, side.cuts = 40L, straight.margin = 0.10, level.gap = 2, level.mixed = 30, low.positive = 0.10, upstream.levels = 4L,
                   separates.min = 0.01, separates.both = 0.05, fit.max.events = 10000L, evidence.min.events = 50L,
                   score.min.positive = 0.02, bimodal.ashman.d = 2, mixture.margin = 0.05, upstream.margin = 0.10,
                   outlier.ratio = 3, keep.agreement = 0.5, keep.share = 0.05,
                   distinct.edge = 0.1, repeat.edge = 0.05,
                   overlap.limit = 0.5, overlap.min.events = 20L, overlap.same.as.ancestor = 0.9,
                   sloped.edge.min = 0.05, sloped.edge.monotone = 0.6, sloped.edge.rows = 25L,
                   rare.positive.fraction = 0.02 )

# 3-component mixtures are candidates on the markers of
# fj.three.level.markers and on an axis whose drawn edge is the lower or upper of two distinct edges that sibling gates draw on the
# channel (their cut is unstable between training sets otherwise).
fj.fit.candidates <- list(
    tail           = list( algorithm = "tail", params = list() ),
    robust_tail    = list( algorithm = "robust_tail", params = list() ),
    blend          = list( algorithm = "blend", params = list() ),
    mixture        = list( algorithm = "mixture",
                           params = list( mixture.components = 2L, mixture.cut = "outer" ) ),
    mixture3.lower = list( algorithm = "mixture",
                           params = list( mixture.components = 3L, mixture.cut = "lower" ) ),
    mixture3.upper = list( algorithm = "mixture",
                           params = list( mixture.components = 3L, mixture.cut = "upper" ) ),
    upstream1      = list( algorithm = "replicate", params = list() ),
    upstream2      = list( algorithm = "replicate", params = list() ),
    upstream3      = list( algorithm = "replicate", params = list() ),
    upstream4      = list( algorithm = "replicate", params = list() ),
    mixture.low    = list( algorithm = "mixture", params = list(
                           mixture.components = 2L, mixture.cut = "outer", within = "-" ) ),
    mixture.high   = list( algorithm = "mixture", params = list(
                           mixture.components = 2L, mixture.cut = "outer", within = "+" ) ) )

# Markers of CD4 T cells whose threshold is placed on the cells on one side
# of a memory marker drawn on the other axis ("-" below its threshold, "+"
# above): naive cells are nearly all CCR7+ and hide the negative ones.
fj.memory.markers <- list( CCR7 = c( CD45RA = "-", CD45RO = "+" ), CD62L = c( CD45RA = "-", CD45RO = "+" ) )

# Candidates: mixtures on populations above, nearest first, and mixtures on
# the cells on one side of the other axis's threshold.
fj.upstream.candidates <- paste0( "upstream", 1:4 )
fj.within.candidates <- c( "mixture.low", "mixture.high" )
fj.tail.candidates <- c( "robust_tail", "tail" )

fj.fit.labels <- c( tail = "tail", robust_tail = "robust_tail", blend = "blend", mixture = "mixture",
                    mixture3.lower = "3-component mixture, lower cut",
                    mixture3.upper = "3-component mixture, upper cut",
                    upstream1 = "mixture on a population above", upstream2 = "mixture on a population above",
                    upstream3 = "mixture on a population above", upstream4 = "mixture on a population above",
                    mixture.low = "mixture on the cells low on the other axis",
                    mixture.high = "mixture on the cells high on the other axis" )


#' Trainable algorithms of a gate type
#' @title Trainable Algorithms
#' @param gate.def Gate definition.
#' @return Character vector (without "imported").
#' @keywords internal
fj.trainable.algorithms <- function( gate.def ) {
    setdiff( ag.algorithms.by.type[[ gate.type.of( gate.def ) ]] %||% character( 0 ), "imported" )
}


#' Positive fraction of each axis of a threshold gate
#' @title Positive Fractions
#' @param gate.def Gate definition.
#' @param fractions Named list population -> fraction of the parent.
#' @return Named list axis -> fraction on the positive side.
#' @keywords internal
fj.positive.fractions <- function( gate.def, fractions ) {
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) )
        return( list() )
    regions <- population.regions( gate.def )
    out <- list()
    for ( axis in threshold.axes( gate.def ) ) {
        side <- vapply( regions, function( r ) {
            if ( identical( gate.def$gate.type, "1dsep" ) ) return( if ( r == "above" ) "+" else "-" )
            region.sign( r, axis ) %||% NA_character_
        }, character( 1 ) )
        f <- vapply( names( regions ), function( p ) as.numeric( fractions[[ p ]] %||% NA ), numeric( 1 ) )
        plus <- f[ side %in% "+" ]
        minus <- f[ side %in% "-" ]
        if ( length( plus ) && !anyNA( plus ) ) out[[ axis ]] <- sum( plus )
        else if ( length( minus ) && !anyNA( minus ) ) out[[ axis ]] <- 1 - sum( minus )
    }
    out
}


#' Extent of a drawn shape on a channel
#' @title Shape Extent
#' @param gate.def Gate definition with a template.
#' @param pop Population.
#' @param channel Channel.
#' @return \code{c(lo, hi)}, or \code{NULL}.
#' @keywords internal
fj.shape.extent <- function( gate.def, pop, channel ) {
    e <- gate.def$template[[ pop ]]
    chans <- e$shape.channels
    k <- match( channel, chans )
    if ( is.null( e ) || is.na( k ) ) return( NULL )
    if ( !is.null( e$range ) && k == 1L ) return( as.numeric( e$range[ 1:2 ] ) )
    b <- e$boundary
    if ( !is.matrix( b ) || ncol( b ) < k || nrow( b ) == 0L ) return( NULL )
    range( b[ , k ] )
}


#' Axis of a drawn 2dsep gate that separates nothing
#' @title Separating Axis Dropped
#' @description
#' For each axis, the largest share, over the gate's drawn shapes, of the
#' parent's events within a shape's band on the other axis that the
#' shape's edges on this axis leave out.  An axis whose share is at most
#' \code{fj.review$separates.min} separates nothing.  For a gate with one
#' shape only the side its region uses counts, unless both sides together
#' leave out more than \code{fj.review$separates.both}.  When neither axis
#' separates, a scatter axis beside a marker is dropped (a viability gate on
#' a sample with few dead cells), else the one leaving out fewer events.  An
#' axis is not judged when a shape's band holds fewer than 20 events.
#' @param gate.def 2dsep gate definition with drawn shapes.
#' @param parent Parent events.
#' @return "x", "y" or \code{NULL}.
#' @keywords internal
fj.separating.axis.dropped <- function( gate.def, parent ) {
    pops <- names( gate.def$populations )
    if ( !identical( gate.def$gate.type, "2dsep" ) || length( pops ) == 0L ||
         !is.shape.boundary( gate.def$template ) )
        return( NULL )
    if ( any( vapply( population.regions( gate.def ), function( r ) length( region.quadrants( r ) ) == 3L, logical( 1 ) ) ) &&
         length( pops ) == 1L )
        return( NULL )
    chans <- c( x = gate.def$gate.marker.x, y = gate.def$gate.marker.y )
    if ( !all( chans %in% colnames( parent ) ) ) return( NULL )
    cuts <- list( x = numeric( 0 ), y = numeric( 0 ) )
    regions <- population.regions( gate.def )
    for ( pop in pops ) {
        ext <- lapply( chans, function( ch ) fj.shape.extent( gate.def, pop, ch ) )
        if ( any( vapply( ext, is.null, logical( 1 ) ) ) ) return( NULL )
        if ( length( pops ) == 1L )
            for ( a in names( ext ) ) {
                band <- parent[ , chans[[ a ]] ]
                if ( mean( band < ext[[ a ]][ 1L ] | band > ext[[ a ]][ 2L ] ) > fj.review$separates.both ) next
                sign <- region.sign( regions[[ pop ]], a )
                if ( identical( sign, "+" ) ) ext[[ a ]][ 2L ] <- Inf
                if ( identical( sign, "-" ) ) ext[[ a ]][ 1L ] <- -Inf
            }
        inside <- lapply( c( x = "x", y = "y" ), function( a ) {
            v <- parent[ , chans[[ a ]] ]
            v >= ext[[ a ]][ 1L ] & v <= ext[[ a ]][ 2L ]
        } )
        for ( a in c( "x", "y" ) ) {
            band <- inside[[ if ( a == "x" ) "y" else "x" ]]
            cuts[[ a ]] <- c( cuts[[ a ]], if ( sum( band ) >= 20L ) 1 - mean( inside[[ a ]][ band ] ) else NA_real_ )
        }
    }
    cuts <- unlist( lapply( cuts, function( v ) if ( length( v ) && !anyNA( v ) ) max( v ) ) )
    if ( length( cuts ) != 2L ) return( NULL )
    none <- names( cuts )[ cuts <= fj.review$separates.min ]
    if ( length( none ) == 0L ) return( NULL )
    if ( length( none ) == 2L ) {
        scatter <- grepl( "^[FS]SC", chans, ignore.case = TRUE )
        if ( sum( scatter ) == 1L ) return( names( chans )[ scatter ] )
    }
    names( cuts )[ which.min( cuts ) ]
}


#' Side of its thresholds a drawn shape lies on
#'
#' @title Drawn Side
#'
#' @description
#' The region of a threshold gate with one drawn shape, decided from the
#' events where the shape reaches the raw zero of a channel or below.  Every
#' combination of sides is scored by the highest F1 that straight thresholds
#' reach against the events in the shape, with thresholds at quantiles of
#' those events or beyond all of them.  On a channel where the shape lies
#' wholly above zero only the positive side is considered.  The region
#' given at import is kept unless another scores at least
#' \code{fj.review$side.margin} higher, so a side that the events do not
#' tell stays as it is.  A region of three quadrants, the more elaborate
#' reading, is kept only when it scores that much higher than every single
#' quadrant.
#'
#' @param gate.def Imported threshold gate definition.
#' @param parent Parent events.
#' @param zeros Named numeric channel -> raw zero in display units (0 for a
#'   channel without one).
#'
#' @return The gate definition, with the region of its population.
#'
#' @keywords internal
fj.drawn.side <- function( gate.def, parent, zeros ) {
    template <- gate.def$template
    type <- gate.type.of( gate.def )
    if ( !( type %in% ag.threshold.types ) || length( template ) != 1L || length( gate.def$populations ) != 1L ||
         !is.shape.boundary( template ) )
        return( gate.def )
    pop <- names( template )
    axes <- threshold.axes( gate.def )
    chans <- vapply( stats::setNames( axes, axes ), function( a ) axis.channel( gate.def, a ), character( 1 ) )
    extent <- lapply( chans, function( ch ) fj.shape.extent( gate.def, pop, ch ) )
    if ( !all( chans %in% colnames( parent ) ) || any( vapply( extent, is.null, logical( 1 ) ) ) )
        return( gate.def )
    dips <- vapply( axes, function( a ) {
        zero <- if ( chans[[ a ]] %in% names( zeros ) ) zeros[[ chans[[ a ]] ]] else 0
        extent[[ a ]][ 1L ] <= zero
    }, logical( 1 ) )
    drawn <- population.masks( gate.def, template, parent )[[ pop ]]
    if ( !any( dips ) || sum( drawn ) < fj.review$overlap.min.events ) return( gate.def )

    probs <- seq( 0, 1, length.out = fj.review$side.cuts )
    bins <- lapply( chans, function( ch ) {
        cuts <- unique( stats::quantile( parent[ drawn, ch ], probs, names = FALSE ) )
        list( n = length( cuts ) + 1L, at = findInterval( parent[ , ch ], cuts ) + 1L )
    } )
    if ( length( bins ) == 1L ) bins$y <- list( n = 1L, at = rep( 1L, nrow( parent ) ) )
    size <- c( bins[[ 1L ]]$n, bins[[ 2L ]]$n )
    # Events below each pair of cuts, with a leading row and column of zeros.
    below <- function( keep ) {
        m <- matrix( tabulate( bins[[ 1L ]]$at[ keep ] + size[ 1L ] * ( bins[[ 2L ]]$at[ keep ] - 1L ), prod( size ) ),
                     size[ 1L ], size[ 2L ] )
        out <- matrix( 0, size[ 1L ] + 1L, size[ 2L ] + 1L )
        out[ -1L, -1L ] <- t( apply( matrix( apply( m, 2L, cumsum ), size[ 1L ] ), 1L, cumsum ) )
        out
    }
    quadrants <- function( cum ) {
        nx <- size[ 1L ] + 1L
        ny <- size[ 2L ] + 1L
        x.low <- matrix( cum[ , ny ], nx, ny )
        y.low <- matrix( cum[ nx, ], nx, ny, byrow = TRUE )
        list( `x-y-` = cum, `x+y-` = y.low - cum, `x-y+` = x.low - cum, `x+y+` = cum[ nx, ny ] - x.low - y.low + cum )
    }
    all.events <- quadrants( below( rep( TRUE, nrow( parent ) ) ) )
    in.shape <- quadrants( below( drawn ) )
    one <- identical( type, "1dsep" )
    parts <- function( region )
        if ( one ) ( if ( region == "above" ) c( "x+y-", "x+y+" ) else c( "x-y-", "x-y+" ) ) else region.quadrants( region )
    best.f1 <- function( region ) {
        q <- parts( region )
        max( 2 * Reduce( `+`, in.shape[ q ] ) / ( Reduce( `+`, all.events[ q ] ) + sum( drawn ) ) )
    }
    current <- population.regions( gate.def )[[ pop ]]
    sides <- lapply( dips, function( d ) if ( d ) c( "-", "+" ) else "+" )
    regions <- if ( one ) vapply( sides[[ 1L ]], fj.region.1d, character( 1 ), USE.NAMES = FALSE )
        else paste0( "x", rep( sides[[ 1L ]], length( sides[[ 2L ]] ) ), "y", rep( sides[[ 2L ]], each = length( sides[[ 1L ]] ) ) )
    f1 <- vapply( regions, best.f1, numeric( 1 ) )
    region <- regions[ which.max( f1 ) ]
    margin <- if ( length( parts( current ) ) == 3L ) -fj.review$side.margin else fj.review$side.margin
    if ( identical( region, current ) || max( f1 ) < best.f1( current ) + margin ) return( gate.def )
    label.pos <- Filter( function( p ) identical( p$region, region ), default.populations.for.type( type ) )
    gate.def$populations[[ pop ]]$region <- region
    if ( length( label.pos ) ) gate.def$populations[[ pop ]]$label.pos <- as.integer( label.pos[[ 1L ]]$label.pos )
    gate.def$template[[ pop ]]$region <- region
    gate.def
}


#' Separating edge of a drawn shape
#' @title Separating Edge
#' @param coords Closed polygon (n x 2 matrix).
#' @param k Column of the separation channel.
#' @param sign \code{"+"} (a population above the threshold: the lowest
#'   crossing) or \code{"-"} (the highest).
#' @return List with \code{c} (rows across the middle 80\% of the shape's
#'   extent on the other column) and \code{edge} (the edge's position at
#'   each).
#' @keywords internal
fj.separating.edge <- function( coords, k, sign ) {
    sep <- coords[ , k ]
    cond <- coords[ , 3L - k ]
    lo <- min( cond )
    hi <- max( cond )
    if ( !( hi > lo ) ) return( list( c = numeric( 0 ), edge = numeric( 0 ) ) )
    rows <- seq( lo + 0.1 * ( hi - lo ), hi - 0.1 * ( hi - lo ), length.out = fj.review$sloped.edge.rows )
    nxt <- c( seq_along( sep )[ -1L ], 1L )
    a.s <- sep
    b.s <- sep[ nxt ]
    a.c <- cond
    b.c <- cond[ nxt ]
    cs <- edges <- numeric( 0 )
    for ( r in rows ) {
        hit <- ( a.c <= r & b.c > r ) | ( b.c <= r & a.c > r )
        if ( !any( hit ) ) next
        frac <- ( r - a.c[ hit ] ) / ( b.c[ hit ] - a.c[ hit ] )
        crossings <- a.s[ hit ] + frac * ( b.s[ hit ] - a.s[ hit ] )
        cs <- c( cs, r )
        edges <- c( edges, if ( sign == "+" ) min( crossings ) else max( crossings ) )
    }
    list( c = cs, edge = edges )
}


#' Channels along which a drawn edge leans
#' @title Sloped Edge Channels
#' @param gate.def Imported threshold gate definition.
#' @return Separation channels along which a drawn shape's separating edge
#'   leans across the plot (see the file header), so that a sloped threshold
#'   fits it better than a straight one.
#' @keywords internal
fj.sloped.edge.channels <- function( gate.def ) {
    template <- gate.def$template
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) || !is.shape.boundary( template ) )
        return( character( 0 ) )
    regions <- population.regions( gate.def )
    out <- character( 0 )
    for ( axis in threshold.axes( gate.def ) ) {
        ch <- axis.channel( gate.def, axis )
        other <- condition.channel( gate.def, axis )
        if ( !has.value( ch ) || is.null( other ) ) next
        for ( p in names( template ) ) {
            e <- template[[ p ]]
            chans <- unlist( e$shape.channels )
            chans <- chans[ vapply( chans, has.value, logical( 1 ) ) ]
            if ( length( chans ) != 2L || !setequal( chans, c( ch, other ) ) ) next
            region <- regions[ p ][[ 1 ]]
            sign <- if ( identical( gate.def$gate.type, "1dsep" ) )
                switch( region %||% "", above = "+", below = "-", NULL )
            else region.sign( region, axis )
            coords <- e$boundary
            if ( is.null( sign ) || !is.matrix( coords ) || ncol( coords ) != 2L || nrow( coords ) < 3L ) next
            se <- fj.separating.edge( coords, match( ch, chans ), sign )
            if ( length( se$edge ) < 5L || diff( range( se$edge ) ) < fj.review$sloped.edge.min ) next
            rho <- suppressWarnings( stats::cor( se$c, se$edge, method = "spearman" ) )
            if ( is.finite( rho ) && abs( rho ) >= fj.review$sloped.edge.monotone ) {
                out <- c( out, ch )
                break
            }
        }
    }
    unique( out )
}


#' Axis of a quadrant whose cut is the other axis's leaning edge
#' @title Diagonal Axis Dropped
#' @description
#' A shape drawn below a diagonal stream (Spike+ cells under a stream of
#' CD57 spillover, say, drawn as x+y-) has one leaning edge, which is the
#' separating edge of both axes: the lowest crossing on x at each height and
#' the highest on y at each column trace the same line (within
#' \code{fj.review$sloped.edge.min} for at least half the points).  Such a
#' gate is one sloped separation, not two cuts: the axis whose population
#' lies below (sign "-") is dropped and the other separates, drawn against
#' it.
#' @param gate.def 2dsep gate definition drawn as one shape.
#' @return "x", "y" or \code{NULL} (also when both or neither side is "-").
#' @keywords internal
fj.diagonal.axis.dropped <- function( gate.def ) {
    template <- gate.def$template
    if ( !identical( gate.def$gate.type, "2dsep" ) || length( template ) != 1L ||
         !is.shape.boundary( template ) )
        return( NULL )
    pop <- names( template )
    e <- template[[ 1L ]]
    chx <- gate.def$gate.marker.x
    chy <- gate.def$gate.marker.y
    chans <- unlist( e$shape.channels )
    chans <- chans[ vapply( chans, has.value, logical( 1 ) ) ]
    if ( length( chans ) != 2L || !setequal( chans, c( chx, chy ) ) || identical( chx, chy ) )
        return( NULL )
    if ( !setequal( fj.sloped.edge.channels( gate.def ), c( chx, chy ) ) )
        return( NULL )
    region <- population.regions( gate.def )[ pop ][[ 1 ]]
    signs <- c( x = region.sign( region, "x" ) %||% "", y = region.sign( region, "y" ) %||% "" )
    if ( !identical( sort( unname( signs ) ), c( "+", "-" ) ) )
        return( NULL )
    coords <- e$boundary
    ex <- fj.separating.edge( coords, match( chx, chans ), signs[[ "x" ]] )
    ey <- fj.separating.edge( coords, match( chy, chans ), signs[[ "y" ]] )
    if ( length( ex$c ) < 2L || length( ey$c ) < 2L ) return( NULL )
    inside <- ey$edge >= min( ex$c ) & ey$edge <= max( ex$c )
    if ( sum( inside ) < 2L ) return( NULL )
    o <- order( ex$c )
    gap <- abs( stats::approx( ex$c[ o ], ex$edge[ o ], xout = ey$edge[ inside ], rule = 2,
                               ties = mean )$y - ey$c[ inside ] )
    if ( mean( gap <= fj.review$sloped.edge.min ) < 0.5 ) return( NULL )
    if ( signs[[ "x" ]] == "-" ) "x" else "y"
}


#' A 2dsep gate as a 1dsep gate on its other axis
#' @title Without Axis
#' @param gate.def 2dsep gate definition.
#' @param axis Axis dropped.
#' @return 1dsep gate definition drawn against the dropped channel; stops
#'   when two populations share a side, or one spans both.
#' @keywords internal
fj.without.axis <- function( gate.def, axis ) {
    keep <- if ( axis == "x" ) "y" else "x"
    sep <- axis.channel( gate.def, keep )
    view <- axis.channel( gate.def, axis )
    pops <- gate.def$populations
    regions <- population.regions( gate.def )
    sides <- character( 0 )
    for ( p in names( pops ) ) {
        r <- regions[[ p ]]
        sign <- if ( r == "above" ) "+" else if ( r == "below" ) "-" else region.sign( r, keep )
        if ( is.null( sign ) )
            stop( sprintf( "'%s' lies on both sides of %s.", p, sep ) )
        if ( sign %in% sides )
            stop( sprintf( "'%s' and '%s' are on the same side of %s.", names( sides )[ sides == sign ], p, sep ) )
        sides[ p ] <- sign
        pops[[ p ]]$region <- if ( sign == "+" ) "above" else "below"
        pops[[ p ]]$label.pos <- if ( sign == "+" ) 2L else 1L
    }
    out <- gate.def
    out$gate.type <- "1dsep"
    out$gate.marker.x <- sep
    out$gate.marker.y <- view
    out$sep.axis <- keep
    out$populations <- pops
    gp <- gate.def$gate.param %||% list()
    new <- gp[ !( grepl( "\\.[xy]$", names( gp ) ) | names( gp ) == "algorithm" ) ]
    for ( key in c( "tail.fraction", "mixture.components", "axis.lo", "axis.hi", "threshold.factor",
                    "boundary.shape" ) )
        if ( !is.null( gp[[ paste0( key, ".", keep ) ]] ) ) new[[ key ]] <- gp[[ paste0( key, ".", keep ) ]]
    if ( is.list( gp[[ paste0( "replicate.", keep ) ]] ) ) new$replicate.x <- gp[[ paste0( "replicate.", keep ) ]]
    out$gate.param <- json.object( new )
    if ( has.value( gp[[ paste0( "algorithm.", keep ) ]] ) && !identical( out$algorithm, "imported" ) )
        out$algorithm <- gp[[ paste0( "algorithm.", keep ) ]]
    out
}


#' Default reference population of a gate
#' @title Default Reference
#' @param gate.defs Gate definitions.
#' @param gate.def Gate definition.
#' @param anchor Anchor population key, or \code{NULL}.
#' @return The anchor when it lies above the population the gate is drawn
#'   on, else \code{NULL}.
#' @keywords internal
fj.default.reference <- function( gate.defs, gate.def, anchor ) {
    if ( is.null( anchor ) ) return( NULL )
    by.name <- gates.by.name( gate.defs )
    g <- by.name[[ gate.def$parent.gate %||% "" ]]
    seen <- character( 0 )
    while ( !is.null( g ) && !( g$gate.name %in% seen ) && has.value( g$parent.gate ) ) {
        seen <- c( seen, g$gate.name )
        if ( identical( population.key( g$parent.gate, g$parent.popul %||% "root" ), anchor ) )
            return( anchor )
        g <- by.name[[ g$parent.gate ]]
    }
    NULL
}


#' Drawn threshold of a 1dsep gate
#' @title Drawn Threshold
#' @param gate.def 1dsep gate definition with a template.
#' @return Lower edge of the shapes on the positive side, else upper edge of
#'   those on the negative side, or \code{NULL}.
#' @keywords internal
fj.drawn.threshold <- function( gate.def ) {
    ch <- gate.def$gate.marker.x
    regions <- population.regions( gate.def )
    above <- lapply( names( regions )[ regions == "above" ], fj.shape.extent, gate.def = gate.def, channel = ch )
    below <- lapply( names( regions )[ regions == "below" ], fj.shape.extent, gate.def = gate.def, channel = ch )
    if ( length( above ) && !any( vapply( above, is.null, logical( 1 ) ) ) )
        return( min( vapply( above, `[`, numeric( 1 ), 1L ) ) )
    if ( length( below ) && !any( vapply( below, is.null, logical( 1 ) ) ) )
        return( max( vapply( below, `[`, numeric( 1 ), 2L ) ) )
    NULL
}


#' Give one axis a fit candidate
#' @title Apply Candidate
#' @param d Gate definition.
#' @param axis "x" or "y".
#' @param label Name in \code{fj.fit.candidates}.
#' @return Gate definition.
#' @keywords internal
fj.apply.candidate <- function( d, axis, label ) {
    cand <- fj.fit.candidates[[ label ]]
    gp <- d$gate.param %||% list()
    suffix <- if ( identical( d$gate.type, "2dsep" ) ) paste0( ".", axis ) else ""
    if ( nzchar( suffix ) ) gp[[ paste0( "algorithm", suffix ) ]] <- cand$algorithm
    else d$algorithm <- cand$algorithm
    for ( key in c( "mixture.components", "mixture.cut", "within" ) ) gp[[ paste0( key, suffix ) ]] <- NULL
    for ( key in names( cand$params ) ) gp[[ paste0( key, suffix ) ]] <- cand$params[[ key ]]
    d$gate.param <- gp
    d
}


#' Agreement of calculated with drawn populations
#' @title Agreement
#' @param drawn,calculated Named lists population -> logical mask.
#' @return Mean over drawn populations of |both| / max(|drawn|, |calculated|).
#' @keywords internal
fj.agreement <- function( drawn, calculated ) {
    if ( length( drawn ) == 0L ) return( NULL )
    mean( vapply( names( drawn ), function( p ) {
        d <- drawn[[ p ]]
        c <- calculated[[ p ]]
        if ( is.null( c ) ) return( 0 )
        m <- max( sum( d ), sum( c ) )
        if ( m ) sum( c & d ) / m else 1
    }, numeric( 1 ) ) )
}


#' Cut of a boundary entry on one axis
#' @title Cut of an Entry
#' @param axis "x" or "y".
#' @param entry Boundary entry of a threshold gate.
#' @return List with threshold and, for a sloped threshold, curve (its knots).
#' @keywords internal
fj.cut.of <- function( axis, entry )
    list( threshold = as.numeric( entry[[ paste0( "threshold.", axis ) ]] %||% NA ),
          curve = entry[[ paste0( "curve.", axis ) ]] )


#' Fix the threshold of one axis
#' @title Fixed Cut
#' @param gp Gate parameters.
#' @param axis "x" or "y".
#' @param cut Result of \code{fj.cut.of}.
#' @return Gate parameters.
#' @keywords internal
fj.fixed.cut <- function( gp, axis, cut ) {
    gp[[ paste0( "fixed.threshold.", axis ) ]] <- cut$threshold
    gp[[ paste0( "fixed.curve.", axis ) ]] <- cut$curve
    gp
}


#' Agreement of each candidate combination with the shapes as drawn
#' @title Fit Scores
#' @param definition Gate definition.
#' @param parent Parent events.
#' @param drawn Drawn masks.
#' @param ctx Calculation context.
#' @param candidates Named list axis -> candidate labels (\code{NA}: the
#'   axis keeps its algorithm).
#' @param given Named list axis -> cuts already known (\code{fj.cut.of}),
#'   named by candidate label.
#' @return Named numeric vector, names the per-axis labels joined with "|".
#' @keywords internal
fj.fit.scores <- function( definition, parent, drawn, ctx, candidates, given = list() ) {
    axes <- names( candidates )
    labels <- sort( unique( stats::na.omit( unlist( candidates ) ) ), method = "radix" )
    labels <- setdiff( labels, c( fj.upstream.candidates, fj.within.candidates ) )
    thresholds <- list()
    for ( label in if ( length( labels ) ) labels else NA_character_ ) {
        d <- definition
        if ( identical( d$gate.type, "2dsep" ) ) d$algorithm <- "tail"
        for ( a in axes )
            if ( !is.na( label ) && label %in% candidates[[ a ]] ) d <- fj.apply.candidate( d, a, label )
        b <- tryCatch( calculate.gate( parent, d, ctx ), error = function( e ) list() )
        if ( length( b ) )
            thresholds[[ if ( is.na( label ) ) ".keep" else label ]] <-
                lapply( stats::setNames( axes, axes ), fj.cut.of, entry = b[[ 1L ]] )
    }
    if ( length( thresholds ) == 0L ) return( numeric( 0 ) )
    any.t <- thresholds[[ 1L ]]
    for ( label in unique( unlist( lapply( given, names ) ) ) )
        thresholds[[ label ]] <- lapply( stats::setNames( axes, axes ), function( a )
            if ( label %in% names( given[[ a ]] ) ) given[[ a ]][[ label ]] else list( threshold = NA_real_ ) )
    one.side <- list()
    threshold.within <- function( k, label, other ) {
        id <- paste( k, label, paste( signif( c( other$threshold, other$curve ), 12 ), collapse = " " ) )
        if ( is.null( one.side[[ id ]] ) ) {
            v <- parent[ , axis.channel( definition, axes[ 3L - k ] ) ]
            along <- parent[ , axis.channel( definition, axes[ k ] ) ]
            above <- v >= threshold.function( other$curve, other$threshold )( along )
            side <- if ( endsWith( label, "high" ) ) above else !above
            t <- list( threshold = NA_real_ )
            if ( sum( side ) >= fj.review$evidence.min.events ) {
                d <- fj.apply.candidate( definition, axes[ k ], label )
                d$algorithm <- "tail"
                d$gate.param[[ paste0( "within.", axes[ k ] ) ]] <- NULL
                d$gate.param <- fj.fixed.cut( d$gate.param, axes[ 3L - k ], other )
                b <- tryCatch( calculate.gate( parent[ side, , drop = FALSE ], d, ctx ), error = function( e ) list() )
                if ( length( b ) ) t <- fj.cut.of( axes[ k ], b[[ 1L ]] )
            }
            one.side[[ id ]] <<- t
        }
        one.side[[ id ]]
    }
    combos <- expand.grid( rev( lapply( candidates, function( v ) v ) ), stringsAsFactors = FALSE )
    combos <- combos[ , rev( seq_along( axes ) ), drop = FALSE ]
    out <- numeric( 0 )
    for ( r in seq_len( nrow( combos ) ) ) {
        combo <- unlist( combos[ r, ] )
        within <- combo %in% fj.within.candidates
        if ( sum( within ) > 1L || any( !is.na( combo ) & !within & !( combo %in% names( thresholds ) ) ) ) next
        d <- definition
        d$algorithm <- "tail"
        gp <- d$gate.param %||% list()
        ok <- TRUE
        cuts <- list()
        for ( k in order( within ) ) {
            cuts[[ axes[ k ] ]] <- if ( within[ k ] ) threshold.within( k, combo[ k ], cuts[[ axes[ 3L - k ] ]] )
                 else ( if ( is.na( combo[ k ] ) ) any.t else thresholds[[ combo[ k ] ]] )[[ axes[ k ] ]]
            if ( is.na( cuts[[ axes[ k ] ]]$threshold ) ) { ok <- FALSE; break }
            gp <- fj.fixed.cut( gp, axes[ k ], cuts[[ axes[ k ] ]] )
        }
        if ( !ok ) next
        d$gate.param <- gp
        masks <- tryCatch( {
            b <- calculate.gate( parent, d, ctx )
            if ( length( b ) ) population.masks( d, b, parent ) else list()
        }, error = function( e ) list() )
        if ( length( masks ) )
            out[ paste( ifelse( is.na( combo ), "", combo ), collapse = "|" ) ] <- fj.agreement( drawn, masks )
    }
    out
}


#' Agreement of each candidate combination, sloped or straight
#' @title Shape Scores
#' @inheritParams fj.fit.scores
#' @return As \code{fj.fit.scores}: for each combination the score of the
#'   thresholds with the definition's slopes, or without them where that is at
#'   least \code{fj.review$straight.margin} better.  An axis
#'   whose drawn edge leans (\code{fj.sloped.edge.channels}) keeps its slope.
#' @keywords internal
fj.shape.scores <- function( definition, parent, drawn, ctx, candidates, given = list() ) {
    sloped <- fj.fit.scores( definition, parent, drawn, ctx, candidates, given )
    axes <- threshold.axes( definition )
    keys <- vapply( stats::setNames( axes, axes ), function( a ) boundary.shape.key( definition, a ), character( 1 ) )
    keys <- keys[ !( vapply( names( keys ), axis.channel, character( 1 ), gate.def = definition ) %in%
                     fj.sloped.edge.channels( definition ) ) ]
    if ( !( "sloped" %in% unlist( definition$gate.param[ keys ] ) ) ) return( sloped )
    definition$gate.param[ keys ] <- "straight"
    straight <- fj.fit.scores( definition, parent, drawn, ctx, candidates,
                               Map( function( g, a ) if ( a %in% names( keys ) ) lapply( g, function( u ) list( threshold = u$straight ) ) else g,
                                    given, names( given ) ) )
    labels <- union( names( sloped ), names( straight ) )
    better <- is.na( sloped[ labels ] ) | ( !is.na( straight[ labels ] ) &
                                            straight[ labels ] >= sloped[ labels ] + fj.review$straight.margin )
    stats::setNames( ifelse( better, straight[ labels ], sloped[ labels ] ), labels )
}


#' Drawn edge of a threshold gate on one channel
#' @title Channel Edge
#' @param gate.def Threshold gate definition with drawn shapes.
#' @param channel Channel.
#' @return Median over the populations wholly on one side of the channel's
#'   threshold of their drawn edge (lower edge on the positive side, upper
#'   edge on the negative side), or \code{NULL}.
#' @keywords internal
fj.channel.edge <- function( gate.def, channel ) {
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) || !is.shape.boundary( gate.def$template ) )
        return( NULL )
    axes <- Filter( function( a ) identical( axis.channel( gate.def, a ), channel ), threshold.axes( gate.def ) )
    if ( length( axes ) == 0L ) return( NULL )
    regions <- population.regions( gate.def )
    vals <- numeric( 0 )
    for ( p in names( regions ) ) {
        r <- regions[[ p ]]
        sign <- if ( identical( gate.def$gate.type, "1dsep" ) ) { if ( r == "above" ) "+" else "-" }
                else region.sign( r, axes[[ 1L ]] )
        e <- fj.shape.extent( gate.def, p, channel )
        if ( is.null( sign ) || is.null( e ) ) next
        vals <- c( vals, if ( sign == "+" ) e[ 1L ] else e[ 2L ] )
    }
    if ( length( vals ) ) stats::median( vals ) else NULL
}


#' Axes offered a 3-component mixture
#' @title Three-component Cuts
#' @description
#' The drawn edges that the imported threshold gates on the same population
#' or on one below it (the gate included) draw on each of the gate's channels fall
#' into clusters at least \code{fj.review$distinct.edge} apart.  With two or
#' more, a gate whose edge lies in the lowest cluster is offered the lower
#' cut of a 3-component mixture, in the highest the upper cut.
#' @param gate.def Imported threshold gate definition.
#' @param gate.defs All gate definitions.
#' @return Named list channel -> "lower" or "upper".
#' @keywords internal
fj.three.component.cuts <- function( gate.def, gate.defs ) {
    out <- list()
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) ) return( out )
    line.of <- function( g ) names( parent.line( g, gate.defs, character( 0 ) ) )
    on <- line.of( gate.def )[ 1L ]
    on.or.below <- function( g ) identical( g$algorithm, "imported" ) &&
        ( is.na( on ) || on %in% line.of( g ) )
    sibs <- Filter( on.or.below, gate.defs )
    for ( axis in threshold.axes( gate.def ) ) {
        ch <- axis.channel( gate.def, axis )
        own <- fj.channel.edge( gate.def, ch )
        if ( is.null( own ) ) next
        edges <- sort( unlist( lapply( sibs, fj.channel.edge, channel = ch ) ) )
        if ( length( edges ) < 2L ) next
        cluster <- c( 0L, cumsum( diff( edges ) >= fj.review$distinct.edge ) )
        if ( max( cluster ) == 0L ) next
        k <- cluster[ which.min( abs( edges - own ) ) ]
        if ( k == 0L ) out[[ ch ]] <- "lower"
        else if ( k == max( cluster ) ) out[[ ch ]] <- "upper"
    }
    out
}


#' Gate above that a threshold gate repeats
#' @title Repeated Ancestor
#' @param gate.def Threshold gate definition with drawn shapes.
#' @param gate.defs All gate definitions.
#' @return Name of the closest gate above it drawn on the same threshold
#'   channels with drawn edges within \code{fj.review$repeat.edge} of its
#'   own on every channel, or \code{NULL}.
#' @keywords internal
fj.repeated.ancestor <- function( gate.def, gate.defs ) {
    channels.of <- function( g ) vapply( threshold.axes( g ), function( a ) axis.channel( g, a ), character( 1 ) )
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) || !is.shape.boundary( gate.def$template ) )
        return( NULL )
    chans <- channels.of( gate.def )
    by.name <- gates.by.name( gate.defs )
    g <- by.name[[ gate.def$parent.gate %||% "" ]]
    seen <- character( 0 )
    while ( !is.null( g ) && !( g$gate.name %in% seen ) ) {
        seen <- c( seen, g$gate.name )
        if ( gate.type.of( g ) %in% ag.threshold.types && is.shape.boundary( g$template ) ) {
            other <- channels.of( g )
            if ( length( other ) == length( chans ) && setequal( other, chans ) ) {
                same <- vapply( chans, function( ch ) {
                    a <- fj.channel.edge( gate.def, ch )
                    b <- fj.channel.edge( g, ch )
                    !is.null( a ) && !is.null( b ) && abs( a - b ) <= fj.review$repeat.edge
                }, logical( 1 ) )
                if ( all( same ) ) return( g$gate.name )
            }
        }
        g <- if ( has.value( g$parent.gate ) ) by.name[[ g$parent.gate ]] else NULL
    }
    NULL
}


#' A single scatter shape as a threshold gate
#' @title Scatter Threshold
#' @description
#' For each scatter axis, the shares of the parent's events within the
#' shape's band on the other axis that its lower and upper edges leave out.
#' The shape stays a cell gate (\code{NULL}) when its lower edge on the
#' debris axis lies below the density peak there and leaves out more than
#' \code{fj.review$separates.min} (a debris cut), unless its lower edge on
#' the other axis leaves out more, and more than
#' \code{fj.review$mostly.positive}: the cells high there (monocytes on side
#' scatter) take a threshold on that axis.  Otherwise each axis takes
#' the side of its edge leaving out more, when that is more than
#' \code{fj.review$separates.min}: both axes make a 2dsep gate, one a 1dsep
#' gate drawn against the other.
#' @param gate.def Free gate definition with one drawn shape.
#' @param parent Parent events.
#' @param d Debris axis (1 or 2).
#' @param peak Density peak on the debris axis.
#' @return Threshold gate definition (still "imported", proposal rule
#'   "fraction"), or \code{NULL}.
#' @keywords internal
fj.scatter.threshold <- function( gate.def, parent, d, peak ) {
    if ( length( gate.def$template ) != 1L ) return( NULL )
    pop <- names( gate.def$template )
    chans <- shape.channels( gate.def )
    b <- gate.def$template[[ 1L ]]$boundary
    ext <- list( range( b[ , 1L ] ), range( b[ , 2L ] ) )
    cut <- matrix( 0, 2L, 2L )
    for ( k in 1:2 ) {
        o <- 3L - k
        band <- parent[ , chans[ o ] ] >= ext[[ o ]][ 1L ] & parent[ , chans[ o ] ] <= ext[[ o ]][ 2L ]
        if ( sum( band ) < 20L ) return( NULL )
        v <- parent[ band, chans[ k ] ]
        cut[ k, ] <- c( mean( v < ext[[ k ]][ 1L ] ), mean( v > ext[[ k ]][ 2L ] ) )
    }
    debris <- ext[[ d ]][ 1L ] < peak && cut[ d, 1L ] > fj.review$separates.min
    if ( debris && cut[ 3L - d, 1L ] <= max( fj.review$mostly.positive, cut[ d, 1L ] ) ) return( NULL )
    signs <- vapply( 1:2, function( k ) {
        if ( max( cut[ k, ] ) <= fj.review$separates.min ) NA_character_
        else if ( cut[ k, 1L ] >= cut[ k, 2L ] ) "+" else "-"
    }, character( 1 ) )
    if ( debris ) signs[ d ] <- NA_character_
    if ( all( is.na( signs ) ) ) return( NULL )
    out <- gate.def
    if ( anyNA( signs ) ) {
        k <- which( !is.na( signs ) )
        out$gate.type <- "1dsep"
        out$gate.marker.x <- chans[ k ]
        out[ "gate.marker.y" ] <- list( chans[ 3L - k ] )
        out$sep.axis <- c( "x", "y" )[ k ]
        region <- fj.region.1d( signs[ k ] )
    } else {
        out$gate.type <- "2dsep"
        out$gate.marker.x <- chans[ 1L ]
        out[ "gate.marker.y" ] <- list( chans[ 2L ] )
        out$sep.axis <- "x"
        region <- paste0( "x", signs[ 1L ], "y", signs[ 2L ] )
    }
    defaults <- default.populations.for.type( out$gate.type )
    pos <- stats::setNames( vapply( defaults, `[[`, numeric( 1 ), "label.pos" ),
                            vapply( defaults, `[[`, character( 1 ), "region" ) )
    out$populations[[ pop ]]$region <- region
    out$populations[[ pop ]]$label.pos <- if ( region %in% names( pos ) ) as.integer( pos[[ region ]] ) else 1L
    out$template[[ pop ]]$region <- region
    gp <- gate.def$gate.param %||% list()
    out$gate.param <- json.object( gp[ setdiff( names( gp ), c( "debris.axis", "cell.side" ) ) ] )
    out$algorithm <- "imported"
    out$proposed.algorithm <- "mixture"
    out$proposal.rule <- "fraction"
    out$above.debris <- debris
    out
}


#' Per-axis labels of fit score names
#' @title Combination Parts
#' @param keys Names of fit scores (per-axis labels joined with "|"; ""
#'   for an axis kept as it is).
#' @return List of character vectors, one label per axis.
#' @keywords internal
fj.combo.parts <- function( keys ) {
    n <- max( lengths( regmatches( keys, gregexpr( "|", keys, fixed = TRUE ) ) ) ) + 1L
    lapply( strsplit( keys, "|", fixed = TRUE ), function( v ) c( v, rep( "", n - length( v ) ) ) )
}


#' Three-component cuts that do not depend on the events drawn
#'
#' @title Stable Three Component Cuts
#'
#' @description
#' The third component of a mixture can settle on a different part of a
#' marker's distribution when the number of events changes.  A cut is kept
#' only when the fitted sample and all events of the parent (half of the
#' sample when it holds them all) place it within
#' \code{fj.review$distinct.edge} of each other.
#'
#' @param cut Cuts to check: "lower", "upper" or both.
#' @param sample,all Values of the sampled and of all parent events.
#'
#' @return The cuts that stay in place.
#'
#' @keywords internal
fj.stable.three.component.cuts <- function( cut, sample, all ) {
    if ( length( all ) <= length( sample ) ) all <- sample[ seq( 1L, length( sample ), by = 2L ) ]
    lo <- default.axis.lo( "mixture" )
    at <- function( v, k ) tryCatch( threshold.mixture( crop.to.region( v, lo, 1 ), 3L, k ), error = function( e ) NA_real_ )
    Filter( function( k ) isTRUE( abs( at( sample, k ) - at( all, k ) ) < fj.review$distinct.edge ), cut )
}


#' Whether outliers below the negatives displace the tail threshold
#' @title Outlying Negatives
#' @param values List of numeric vectors, one per population.
#' @return TRUE when, in any of them, \code{threshold.tail} lies more than
#'   \code{fj.review$outlier.ratio} times as far above the negatives' peak as
#'   \code{threshold.robust.tail}.
#' @keywords internal
fj.outlying.negatives <- function( values ) {
    any( vapply( values, function( x ) {
        if ( length( x ) < ag.defaults$min.events ) return( FALSE )
        peak <- negative.peak( x )
        threshold.tail( x ) - peak > fj.review$outlier.ratio * ( threshold.robust.tail( x ) - peak )
    }, logical( 1 ) ) )
}


#' Candidate combination chosen from the fit scores
#' @title Pick Fit
#' @description
#' The best-scoring combination, then, axis by axis, the default (the
#' threshold from the population above where that is a candidate, else tail or
#' robust_tail) unless the other candidate agrees better by at least
#' \code{fj.review$upstream.margin} or \code{fj.review$mixture.margin}.
#' @param fit Fit scores (\code{fj.fit.scores}).
#' @param clear List, one entry per axis: labels of the populations above of
#'   which at most half carry the marker; they take the larger margin.
#' @return Per-axis labels of the chosen combination, or \code{NULL}.
#' @keywords internal
fj.pick.fit <- function( fit, clear = list() ) {
    if ( length( fit ) == 0L ) return( NULL )
    keys <- fj.combo.parts( names( fit ) )
    find <- function( v ) which( vapply( keys, identical, logical( 1 ), v ) )
    best <- keys[[ which.max( fit ) ]]
    for ( k in seq_along( best ) ) {
        labels <- unique( vapply( keys, `[`, character( 1 ), k ) )
        above <- intersect( fj.upstream.candidates, labels )
        default <- if ( length( above ) ) above else intersect( fj.tail.candidates, labels )[ 1L ]
        simpler <- if ( best[ k ] %in% default ) default[ seq_len( match( best[ k ], default ) - 1L ) ] else default
        simpler <- simpler[ !is.na( simpler ) ]
        if ( !nzchar( best[ k ] ) || length( simpler ) == 0L ) next
        for ( l in simpler ) {
            i <- find( replace( best, k, l ) )
            margin <- if ( l %in% unlist( clear[ k ] ) && !( best[ k ] %in% above ) ) fj.review$upstream.margin
                      else fj.review$mixture.margin
            if ( length( i ) && fit[[ i ]] > fit[[ find( best ) ]] - margin ) {
                best[ k ] <- l
                break
            }
        }
    }
    best
}


#' Agreement of tail and of the best mixture on each axis
#' @title Axis Agreements
#' @param fit Fit scores (\code{fj.fit.scores}).
#' @param chosen Chosen per-axis labels (\code{fj.pick.fit}).
#' @return List, one entry per axis (\code{NULL} for an axis kept as it is):
#'   tail and mixture (the agreement with the default tail and with the
#'   best-scoring other candidate on that axis, the other axis as chosen),
#'   tail.label (tail or robust_tail) and label (that other candidate).
#' @keywords internal
fj.axis.agreements <- function( fit, chosen ) {
    out <- list()
    if ( is.null( chosen ) ) return( out )
    keys <- fj.combo.parts( names( fit ) )
    for ( k in seq_along( chosen ) ) {
        if ( !nzchar( chosen[ k ] ) ) next
        same <- vapply( keys, function( v ) all( v[ -k ] == chosen[ -k ] ), logical( 1 ) )
        lab <- vapply( keys, `[`, character( 1 ), k )
        default <- c( intersect( fj.tail.candidates, lab ), "tail" )[ 1L ]
        tail <- fit[ same & lab == default ]
        mix <- same & lab != default & nzchar( lab )
        best <- if ( any( mix ) ) which( mix )[ which.max( fit[ mix ] ) ] else NA_integer_
        out[[ k ]] <- list( tail = if ( length( tail ) ) unname( tail[ 1L ] ) else NA_real_,
                            tail.label = default,
                            mixture = if ( is.na( best ) ) NA_real_ else unname( fit[ best ] ),
                            label = if ( is.na( best ) ) NA_character_ else lab[ best ] )
    }
    out
}


#' Scatter channels
#' @title Is Scatter
#' @param channel Channel name.
#' @return Logical.
#' @keywords internal
fj.is.scatter <- function( channel ) grepl( "^[FS]SC", channel, ignore.case = TRUE )


#' Population above a gate to find a threshold on
#'
#' @title Upstream Reference
#'
#' @description
#' When more than \code{fj.review$mostly.positive} of a gate's parent lies on
#' the positive side of the drawn edge, the parent has too few negative cells
#' to place the threshold.  Populations above it have more, and the threshold
#' is a mixture's there.
#'
#' @param gate.def Imported threshold gate.
#' @param axis "x" or "y".
#' @param gate.defs,data,result,anchor,ctx As in
#'   \code{fj.conversion.evidence}.
#' @param shared List of references chosen so far (channel, edge, population),
#'   used first for a gate drawn at the same place below the same population.
#'
#' @return \code{NULL}, or a list, nearest population first, named as the
#'   candidates of \code{fj.fit.candidates}, of lists with channel, edge,
#'   population, share and share.above (positive fraction of the parent and
#'   of that population), threshold, curve and straight (the threshold
#'   without a slope).
#'
#' @keywords internal
fj.upstream.reference <- function( gate.def, axis, gate.defs, data, result, anchor, ctx, shared = list() ) {
    channel <- axis.channel( gate.def, axis )
    edge <- fj.channel.edge( gate.def, channel )
    if ( is.null( edge ) || !( channel %in% colnames( data ) ) || fj.is.scatter( channel ) ) return( NULL )
    share <- mean( data[ result$parent.events[[ gate.def$gate.name ]], channel ] >= edge )
    if ( share <= fj.review$upstream.from ) return( NULL )
    by.name <- gates.by.name( gate.defs )
    above <- character( 0 )
    g <- by.name[[ gate.def$parent.gate %||% "" ]]
    if ( identical( population.key( gate.def$parent.gate %||% "", gate.def$parent.popul %||% "root" ), anchor ) )
        return( NULL )
    while ( !is.null( g ) && has.value( g$parent.gate ) ) {
        key <- population.key( g$parent.gate, g$parent.popul %||% "root" )
        if ( key %in% above ) break
        above <- c( above, key )
        if ( identical( key, anchor ) ) break
        g <- by.name[[ g$parent.gate ]]
    }
    events.of <- function( key ) {
        k <- parse.population.key( key )
        result$events[[ k[ 1L ] ]][[ k[ 2L ] ]]
    }
    shares <- vapply( above, function( key ) {
        i <- events.of( key )
        if ( length( i ) < fj.review$evidence.min.events ) 1 else mean( data[ i, channel ] >= edge )
    }, numeric( 1 ) )
    fits <- above[ shares <= fj.review$upstream.positive & shares < share ]
    if ( length( fits ) == 0L ) return( NULL )
    same <- Filter( function( s ) identical( s$channel, channel ) && s$population %in% fits &&
                        abs( s$edge - edge ) <= fj.review$repeat.edge, shared )
    if ( length( same ) ) fits <- unique( c( same[[ 1L ]]$population, fits ) )
    out <- list()
    for ( population in fits ) {
        if ( length( out ) == fj.review$upstream.levels ) break
        d <- gate.def
        d$gate.param[[ paste0( "replicate.", axis ) ]] <- list( population = population, algorithm = "mixture" )
        if ( identical( d$gate.type, "2dsep" ) ) {
            d$algorithm <- d$gate.param$algorithm.x <- d$gate.param$algorithm.y <- "tail"
            d$gate.param[[ paste0( "algorithm.", axis ) ]] <- "replicate"
        } else d$algorithm <- "replicate"
        found <- resolve.replicates( d, data, result, by.name, ctx )$gate.def$gate.param
        t <- found[[ paste0( "fixed.threshold.", axis ) ]]
        d$gate.param[[ boundary.shape.key( d, axis ) ]] <- "straight"
        straight <- resolve.replicates( d, data, result, by.name, ctx )$gate.def$gate.param[[ paste0( "fixed.threshold.", axis ) ]]
        if ( is.null( t ) || !is.finite( t ) ) next
        out[[ fj.upstream.candidates[ length( out ) + 1L ] ]] <- list(
            channel = channel, edge = edge, population = population, share = share,
            share.above = shares[[ match( population, above ) ]], threshold = as.numeric( t ),
            curve = found[[ paste0( "fixed.curve.", axis ) ]], straight = straight )
    }
    if ( length( out ) ) out
}


#' Cell type of a gate's parent
#' @title Nearest Type
#' @param gate.def Gate definition.
#' @param gate.defs All gate definitions.
#' @param types Named character vector, population key to cell type.
#' @return List with parent (cell type of the parent population, \code{NA}
#'   when not recognised) and near (that of the nearest recognised population
#'   from the parent upwards, or \code{NA}).
#' @keywords internal
fj.nearest.type <- function( gate.def, gate.defs, types ) {
    line <- unname( parent.line( gate.def, gate.defs, types ) )
    list( parent = line[ 1L ], near = line[ !is.na( line ) ][ 1L ] )
}


#' Cell type that decides on a split boundary
#' @title Split Type
#' @param gate.def Gate definition.
#' @param parent.type Result of \code{fj.nearest.type}.
#' @param types Named character vector, population key to cell type.
#' @return "NK" when the parent is not recognised and the gate divides it into
#'   CD56bright and CD56dim NK cells, else the nearest recognised type.
#' @keywords internal
fj.split.type <- function( gate.def, parent.type, types ) {
    daughters <- types[ population.key( gate.def$gate.name, names( gate.def$populations ) ) ]
    if ( is.na( parent.type$parent ) && all( c( "CD56bright NK", "CD56dim NK" ) %in% daughters ) ) "NK"
    else parent.type$near
}


#' Levels of a marker expected on a population
#'
#' @title Expected Levels
#'
#' @description
#' Number of brightness levels that the expression table gives for a marker
#' among the cell types a population divides into: levels at least
#' \code{fj.review$level.gap} apart count separately, so CD56 has three on
#' leukocytes (negative, CD56dim and CD56bright NK) and two on T cells.  Cell
#' types that are themselves mixed for the marker (between
#' \code{fj.review$level.mixed} and 100 minus that percent positive) are left
#' out.  A population that carries the marker itself has lost most of its
#' negative cells, but not all, so the population above it counts.  Without a
#' recognised population it is all leukocytes.
#'
#' @param type Result of \code{fj.nearest.type}.
#' @param antigen Marker.
#' @param table Expression table.
#' @param db Gating rows of the cell type database.
#'
#' @return Integer; 2 when the table does not say.
#'
#' @keywords internal
fj.expected.levels <- function( type, antigen, table, db ) {
    type <- type$near
    if ( is.null( table ) || is.null( db ) ) return( 2L )
    if ( is.na( type ) || !( type %in% rownames( db ) ) ) type <- "Leukocyte"
    own <- expression.entry( table, type, antigen )
    while ( !is.null( own ) && own$percent_positive > fj.review$mostly.positive * 100 && nzchar( db[ type, "gate_parent" ] ) ) {
        repeat {
            type <- db[ type, "gate_parent" ]
            own <- expression.entry( table, type, antigen )
            # Some steps of the hierarchy are no cell types of the table.
            if ( type %in% table$cell_type || !nzchar( db[ type, "gate_parent" ] ) ) break
        }
    }
    inside <- function( t ) type %in% database.line( t, db )
    leaves <- setdiff( db$cell_type, db$gate_parent )
    level <- unlist( lapply( Filter( inside, leaves ), function( t ) {
        e <- expression.entry( table, t, antigen )
        mixed <- fj.review$level.mixed
        if ( !is.null( e ) && ( e$percent_positive <= mixed || e$percent_positive >= 100 - mixed ) ) e$level
    } ) )
    if ( length( level ) < 2L ) return( 2L )
    max( 2L, 1L + sum( diff( sort( level ) ) >= fj.review$level.gap ) )
}


#' Sloped thresholds on gates with two markers
#' @title Sloped Definition
#' @param definition Gate definition.
#' @param type Cell type of the parent, or of the nearest recognised population.
#' @return The definition with the shape "sloped" on every threshold axis
#'   drawn against another marker, where no shape is set
#'   (\code{\link{give.slopes}}); a gate in \code{ag.split.markers} gets a
#'   split boundary.
#' @keywords internal
fj.sloped.definition <- function( definition, type = NA_character_ ) {
    rule <- find.split.rule( definition, type )
    if ( !is.null( rule ) ) return( give.split.boundary( definition, rule ) )
    give.slopes( definition )
}


#' Evidence on converting one imported gate
#'
#' @title Conversion Evidence
#'
#' @param gate.def Imported gate definition.
#' @param gate.defs All gate definitions.
#' @param data Event matrix the hierarchy was gated on.
#' @param result Gating result of the hierarchy as imported.
#' @param zeros Named numeric channel -> raw zero in display units.
#' @param anchor Anchor population key, or \code{NULL}.
#' @param ctx Calculation context.
#' @param seed Seed of the parent subsample.
#' @param shared References already chosen for other gates
#'   (\code{fj.upstream.reference}).
#' @param types Cell types of the populations
#'   (\code{\link{population.cell.types}}).
#' @param table Expression table (\code{\link{marker.expression}}).
#' @param db Gating rows of the cell type database.
#'
#' @return Empty list when the gate has no drawn shape or too few parent
#'   events; else a list with definition (the gate, as 1dsep when an axis
#'   separates nothing, or a single scatter shape as a threshold gate),
#'   drop.axis, scatter.threshold, repeats (\code{fj.repeated.ancestor}),
#'   n, positive, below.zero, bimodal, fit, reference, reference.positive
#'   and, for a scatter shape kept as a cell gate, cell.side.
#'
#' @keywords internal
fj.conversion.evidence <- function( gate.def, gate.defs, data, result, zeros, anchor, ctx,
                                    seed = 42L, shared = list(), types = character( 0 ), table = NULL, db = NULL ) {
    name <- gate.def$gate.name
    idx <- result$parent.events[[ name ]]
    if ( is.null( idx ) || !is.shape.boundary( gate.def$template ) ||
         length( idx ) < fj.review$evidence.min.events )
        return( list() )
    n <- length( idx )
    all.events <- idx
    if ( n > fj.review$fit.max.events )
        idx <- sort( idx[ seeded.call( seed, function() sample.int( n, fj.review$fit.max.events ) ) ] )
    if ( !all( shape.channels( gate.def ) %in% colnames( data ) ) )
        return( list() )
    parent <- data[ idx, , drop = FALSE ]
    drawn <- population.masks( gate.def, gate.def$template, parent )
    ev <- list( definition = gate.def, drop.axis = NULL, n = n,
                repeats = fj.repeated.ancestor( gate.def, gate.defs ) )
    gp <- gate.def$gate.param %||% list()
    if ( identical( gate.def$gate.type, "free" ) ) {
        chans <- shape.channels( gate.def )
        if ( length( chans ) != 2L || length( drawn ) == 0L )
            return( ev )
        d <- if ( identical( gp$debris.axis, "y" ) ) 2L else 1L
        peak <- kde.mode( parent[ , chans[ d ] ] )
        upper <- max( vapply( gate.def$template, function( e ) max( e$boundary[ , d ] ), numeric( 1 ) ) )
        if ( upper < peak ) {
            ev$cell.side <- "debris"
            return( ev )
        }
        scatter <- fj.scatter.threshold( gate.def, parent, d, peak )
        if ( is.null( scatter ) ) {
            ev$cell.side <- "cells"
            return( ev )
        }
        gate.def <- scatter
        ev$scatter.threshold <- TRUE
        ev$above.debris <- isTRUE( gate.def$above.debris )
        gate.def$above.debris <- NULL
        ev$definition <- gate.def
    }
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) )
        return( ev )
    definition <- gate.def
    drop <- fj.separating.axis.dropped( gate.def, parent )
    if ( is.null( drop ) ) drop <- fj.diagonal.axis.dropped( gate.def )
    parent.type <- fj.nearest.type( gate.def, gate.defs, types )
    split.type <- fj.split.type( gate.def, parent.type, types )
    rule <- find.split.rule( gate.def, split.type )
    if ( isTRUE( rule$alone ) && identical( gate.def$gate.type, "2dsep" ) ) drop <- setdiff( c( "x", "y" ), rule$axis )
    if ( !is.null( drop ) ) {
        d <- tryCatch( fj.without.axis( gate.def, drop ), error = function( e ) NULL )
        if ( !is.null( d ) ) {
            definition <- d
            ev$drop.axis <- drop
        }
    }
    definition <- fj.sloped.definition( definition, split.type )
    ev$split <- find.split.rule( definition, split.type )
    ev$definition <- definition
    ev$positive <- fj.positive.fractions( definition, lapply( drawn, mean ) )
    below <- list()
    bimodal <- list()
    for ( axis in threshold.axes( definition ) ) {
        ch <- axis.channel( definition, axis )
        if ( !( ch %in% colnames( parent ) ) ) next
        if ( ch %in% names( zeros ) )
            below[[ axis ]] <- mean( parent[ , ch ] < zeros[[ ch ]] )
        bimodal[[ axis ]] <- bimodality.ashman.d( parent[ , ch ], seed = seed ) >= fj.review$bimodal.ashman.d
    }
    ev$below.zero <- below
    ev$bimodal <- bimodal
    for ( axis in threshold.axes( definition ) ) {
        up <- fj.upstream.reference( definition, axis, gate.defs, data, result, anchor, ctx, shared )
        if ( !is.null( up ) ) ev$upstream[[ axis ]] <- up
    }
    given <- lapply( ev$upstream %||% list(), function( u ) lapply( u, `[`, c( "threshold", "curve", "straight" ) ) )
    three <- fj.three.component.cuts( gate.def, gate.defs )
    two <- identical( definition$gate.type, "2dsep" )
    above <- result$parent.events[[ gate.def$parent.gate %||% "" ]]
    line <- if ( length( gate.defs ) ) parent.line( definition, gate.defs, types )
    candidates.of <- function( axis ) {
        ch <- axis.channel( definition, axis )
        tail <- if ( fj.is.scatter( ch ) || !fj.outlying.negatives( list( data[ all.events, ch ], data[ above, ch ] ) ) )
            "tail" else fj.tail.candidates
        cut <- if ( fj.expected.levels( parent.type, ch, table, db ) > 2L ) c( "lower", "upper" ) else three[[ ch ]]
        if ( !is.null( cut ) ) cut <- fj.stable.three.component.cuts( cut, parent[ , ch ], data[ all.events, ch ] )
        edge <- fj.channel.edge( definition, ch )
        rare <- two && !fj.is.scatter( ch ) && !is.null( edge ) && mean( parent[ , ch ] >= edge ) < fj.review$low.positive
        if ( rare ) return( c( tail, "blend", if ( length( cut ) ) paste0( "mixture3.", cut ) ) )
        side <- if ( two && identical( parent.type$near, "CD4" ) )
            fj.memory.markers[[ ch ]][ definition[[ paste0( "gate.marker.", setdiff( c( "x", "y" ), axis ) ) ]] ]
        if ( isTRUE( nzchar( side ) ) ) return( if ( side == "-" ) "mixture.low" else "mixture.high" )
        entry <- Filter( Negate( is.null ), lapply( line[ !is.na( line ) ], expression.entry, table = table, antigen = ch ) )
        mostly <- length( entry ) && entry[[ 1L ]]$percent_positive > ag.expression$majority
        c( if ( !mostly || is.null( given[[ axis ]] ) ) tail, "blend", "mixture", if ( length( cut ) ) paste0( "mixture3.", cut ),
           names( given[[ axis ]] ) )
    }
    dgp <- definition$gate.param %||% list()
    if ( identical( definition$gate.type, "2dsep" ) ) {
        cands <- lapply( c( x = "x", y = "y" ), function( a )
            if ( has.value( dgp[[ paste0( "algorithm.", a ) ]] ) ) NA_character_ else candidates.of( a ) )
        if ( !( "replicate" %in% c( dgp$algorithm.x, dgp$algorithm.y ) ) )
            ev$fit <- fj.shape.scores( definition, parent, drawn, ctx, cands, given )
    } else {
        ev$fit <- fj.shape.scores( definition, parent, drawn, ctx, list( x = if ( isTRUE( ev$above.debris ) ) "mixture" else candidates.of( "x" ) ), given )
        ref <- fj.default.reference( gate.defs, definition, anchor )
        thr <- fj.drawn.threshold( definition )
        ch <- definition$gate.marker.x
        if ( !is.null( ref ) && !is.null( thr ) && ch %in% colnames( data ) ) {
            key <- parse.population.key( ref )
            ridx <- result$events[[ key[ 1L ] ]][[ key[ 2L ] ]]
            if ( length( ridx ) >= fj.review$evidence.min.events ) {
                ev$reference <- ref
                ev$reference.positive <- mean( data[ ridx, ch ] >= thr )
            }
        }
    }
    ev
}


#' Algorithms the evidence proposes per axis
#' @title Evidence Axes
#' @param ev Conversion evidence.
#' @return Named list axis -> list(algorithm, reason, params, and, for an
#'   axis decided by the fit, agreement.tail, agreement.mixture).
#' @keywords internal
fj.evidence.axes <- function( ev ) {
    d <- ev$definition
    if ( is.null( d ) || !( gate.type.of( d ) %in% ag.threshold.types ) )
        return( list() )
    pos <- ev$positive %||% list()
    fit <- ev$fit %||% numeric( 0 )
    axes <- if ( identical( d$gate.type, "2dsep" ) ) c( "x", "y" ) else "x"
    by.rule <- function( axis ) {
        b0 <- ev$below.zero[[ axis ]]
        if ( !is.null( b0 ) && b0 >= fj.review$centred.below.zero )
            return( list( algorithm = "tail", params = list(),
                          reason = sprintf( "%.0f%% of the parent below zero (centred on zero)", 100 * b0 ) ) )
        f <- pos[[ axis ]]
        if ( is.null( f ) ) return( NULL )
        if ( isTRUE( ev$bimodal[[ axis ]] ) )
            return( list( algorithm = "mixture", params = list(),
                          reason = sprintf( "%.1f%% of the parent drawn positive; two separated populations",
                                            100 * f ) ) )
        list( algorithm = fj.histogram.algorithm( f ),
              reason = sprintf( "%.1f%% of the parent drawn positive", 100 * f ), params = list() )
    }
    if ( identical( d$gate.type, "1dsep" ) ) {
        b0 <- ev$below.zero$x
        f <- pos$x
        if ( !is.null( b0 ) && b0 < fj.review$spans.zero.below && !is.null( f ) &&
             f > fj.review$replicate.positive && !is.null( ev$reference ) )
            return( list( x = list( algorithm = "replicate", params = list(), reason = sprintf(
                "%.0f%% of the parent drawn positive and %.1f%% below zero: its own events cannot place the threshold",
                100 * f, 100 * b0 ) ) ) )
    }
    chosen <- fj.pick.fit( fit, lapply( axes, function( a ) names( Filter(
        function( u ) u$share.above <= fj.review$mostly.positive, ev$upstream[[ a ]] ) ) ) )
    out <- list()
    if ( !is.null( chosen ) ) {
        agree <- fj.axis.agreements( fit, chosen )
        for ( k in seq_along( axes ) ) {
            label <- chosen[ k ]
            if ( is.na( label ) || !nzchar( label ) ) next
            a <- agree[[ k ]]
            cand <- fj.fit.candidates[[ label ]]
            mix <- if ( is.na( a$label ) ) "mixture" else a$label
            out[[ axes[ k ] ]] <- list(
                algorithm = cand$algorithm, params = cand$params, source = label,
                agreement.tail = a$tail, agreement.mixture = a$mixture,
                reason = if ( label %in% fj.upstream.candidates ) with( ev$upstream[[ axes[ k ] ]][[ label ]], sprintf(
                    "%.0f%% of the parent is on the positive side; mixture on '%s', where %.0f%% is",
                    100 * share, population, 100 * share.above ) )
                else sprintf( "agreement with the shapes as drawn: %s %.2f, %s %.2f; %s",
                                  a$tail.label, a$tail, fj.fit.labels[[ mix ]], a$mixture,
                                  if ( label == a$tail.label ) sprintf( "%s unless another agrees %.2f better",
                                                                                                label, fj.review$mixture.margin )
                                  else sprintf( "best fit: %s", fj.fit.labels[[ label ]] ) ) )
        }
        return( out )
    }
    for ( a in axes ) { r <- by.rule( a ); if ( !is.null( r ) ) out[[ a ]] <- r }
    out
}


#' Algorithm an imported gate converts to
#' @title Convert Target
#' @param gate.def Imported gate definition.
#' @param ev Conversion evidence.
#' @return List with algorithm and reason.
#' @keywords internal
fj.convert.target <- function( gate.def, ev ) {
    if ( isTRUE( ev$scatter.threshold ) ) gate.def <- ev$definition
    allowed <- fj.trainable.algorithms( gate.def )
    if ( length( ev ) && isTRUE( gate.def$proposal.rule %in% c( "histogram", "fraction" ) ) ) {
        r <- fj.evidence.axes( ev )$x
        if ( !is.null( r ) && r$algorithm %in% allowed ) return( r[ c( "algorithm", "reason" ) ] )
    }
    if ( isTRUE( gate.def$proposed.algorithm %in% allowed ) )
        return( list( algorithm = gate.def$proposed.algorithm, reason = "proposed at import" ) )
    type <- gate.type.of( gate.def )
    algo <- if ( type %in% ag.threshold.types ) "tail" else if ( type == "singlets" ) "singlets"
            else if ( "cells" %in% allowed ) "cells" else allowed[ 1L ]
    list( algorithm = algo, reason = "default" )
}


#' Trainable gate an imported gate converts to
#' @title Proposed Definition
#' @param gate.def Imported gate definition.
#' @param ev Conversion evidence.
#' @return List with definition and reasons (named character, per axis).
#' @keywords internal
fj.proposed.definition <- function( gate.def, ev ) {
    if ( isTRUE( ev$scatter.threshold ) ) gate.def <- ev$definition
    base <- if ( length( ev ) ) ev$definition %||% gate.def else gate.def
    ruled <- if ( length( ev ) && isTRUE( gate.def$proposal.rule %in% c( "histogram", "fraction" ) ) )
        fj.evidence.axes( ev ) else list()
    target <- fj.convert.target( gate.def, ev )
    reasons <- c( x = target$reason )
    out <- base
    out$algorithm <- target$algorithm
    gp <- out$gate.param %||% list()
    if ( gate.type.of( base ) %in% ag.threshold.types ) {
        axes <- list( x = target$algorithm )
        if ( identical( base$gate.type, "2dsep" ) ) {
            y <- gate.def$gate.param$algorithm.y %||% ruled$y$algorithm %||% target$algorithm
            axes$y <- if ( y %in% fj.trainable.algorithms( base ) ) y else target$algorithm
            reasons[ "y" ] <- ruled$y$reason %||% reasons[[ "x" ]]
            for ( a in names( axes ) )
                if ( is.null( gp[[ paste0( "algorithm.", a ) ]] ) ) gp[[ paste0( "algorithm.", a ) ]] <- axes[[ a ]]
        }
        suffix <- function( a ) if ( identical( base$gate.type, "2dsep" ) ) paste0( ".", a ) else ""
        for ( a in names( axes ) ) {
            r <- ruled[[ a ]]
            if ( !is.null( r ) && identical( r$algorithm, axes[[ a ]] ) )
                for ( k in names( r$params ) )
                    if ( is.null( gp[[ paste0( k, suffix( a ) ) ]] ) ) gp[[ paste0( k, suffix( a ) ) ]] <- r$params[[ k ]]
            key <- paste0( "replicate.", a )
            if ( identical( axes[[ a ]], "replicate" ) && !is.list( gp[[ key ]] ) && !is.null( ev$reference ) )
                gp[[ key ]] <- list( population = ev$reference,
                                     algorithm = fj.histogram.algorithm( ev$reference.positive ),
                                     default = TRUE )
            if ( isTRUE( r$source %in% fj.upstream.candidates ) )
                gp[[ key ]] <- list( population = ev$upstream[[ a ]][[ r$source ]]$population, algorithm = "mixture" )
        }
    }
    if ( !is.null( ev$split ) && identical( gp$slope.negatives, "split" ) ) {
        out$algorithm <- if ( identical( base$gate.type, "2dsep" ) ) gp$algorithm.x else ev$split$algorithm
        reasons[[ if ( length( reasons ) == 2L ) ev$split$axis else "x" ]] <- sprintf(
            "%s on the cells negative for the other marker, robust tail on the positive ones, joined by a slope",
            ev$split$algorithm )
        if ( length( reasons ) == 2L && !is.null( ev$split$other ) )
            reasons[[ setdiff( c( "x", "y" ), ev$split$axis ) ]] <- "splits the cells for the sloped threshold"
    }
    if ( !is.null( ev$cell.side ) && identical( base$gate.type, "free" ) && is.null( gp$cell.side ) )
        gp$cell.side <- ev$cell.side
    if ( gate.type.of( base ) %in% ag.threshold.types ) {
        leaning <- fj.sloped.edge.channels( gate.def )
        for ( a in threshold.axes( base ) ) {
            key <- boundary.shape.key( base, a )
            if ( axis.channel( base, a ) %in% leaning && !is.null( condition.channel( base, a ) ) &&
                 is.null( gp[[ key ]] ) )
                gp[[ key ]] <- "sloped"
        }
        out$gate.param <- gp
        sloped <- Filter( function( a ) axis.channel( base, a ) %in% leaning, sloped.axes( out ) )
        shares <- lapply( sloped, function( a ) ev$positive[[ a ]] )
        if ( length( sloped ) && !any( vapply( shares, is.null, logical( 1 ) ) ) &&
             max( unlist( shares ) ) < fj.review$rare.positive.fraction && is.null( gp$slope.negatives ) ) {
            gp$slope.negatives <- "rare"
            for ( a in setdiff( sloped.axes( out ), sloped ) ) gp[[ boundary.shape.key( base, a ) ]] <- NULL
        }
    }
    out$gate.param <- json.object( gp )
    list( definition = out, reasons = reasons )
}


#' Populations defined twice in a hierarchy
#'
#' @title Overlapping Populations
#'
#' @description
#' Pairs of populations that gates are drawn on and that hold largely the
#' same events (intersection over union at least \code{limit}) although
#' neither lies below the other, as Honeychrome reports them.  A population
#' sharing at least 90\% of its events with a population above it is
#' represented by that one.  Populations of one gate, and populations with
#' fewer than \code{min.events} events, are not compared.
#'
#' @param gate.defs Gate definitions.
#' @param result Gating result.
#' @param n Number of events gated.
#' @param limit Smallest share reported.
#' @param min.events Smallest population compared.
#'
#' @return \code{data.frame} with population.a, population.b and share.
#'
#' @keywords internal
fj.overlapping.populations <- function( gate.defs, result, n, limit = fj.review$overlap.limit,
                                        min.events = fj.review$overlap.min.events ) {
    by.name <- gates.by.name( gate.defs )
    ancestors <- function( g ) {
        out <- character( 0 )
        seen <- character( 0 )
        while ( !is.null( g ) && has.value( g$parent.gate ) && !( g$parent.gate %in% seen ) &&
                g$parent.gate %in% names( by.name ) ) {
            seen <- c( seen, g$gate.name )
            out <- c( out, population.key( g$parent.gate, g$parent.popul ) )
            g <- by.name[[ g$parent.gate ]]
        }
        out
    }
    parents <- unique( unlist( lapply( gate.defs, function( g )
        if ( has.value( g$parent.gate ) ) population.key( g$parent.gate, g$parent.popul ) ) ) )
    keys <- character( 0 )
    idx <- list()
    for ( k in parents ) {
        kk <- parse.population.key( k )
        e <- result$events[[ kk[ 1L ] ]][[ kk[ 2L ] ]]
        if ( length( e ) >= min.events ) {
            keys <- c( keys, k )
            idx[[ k ]] <- e
        }
    }
    empty <- data.frame( population.a = character( 0 ), population.b = character( 0 ),
                         share = numeric( 0 ), stringsAsFactors = FALSE )
    if ( length( keys ) < 2L ) return( empty )
    m <- matrix( 0, n, length( keys ) )
    for ( j in seq_along( keys ) ) m[ idx[[ j ]], j ] <- 1
    inter <- crossprod( m )
    sizes <- diag( inter )
    union <- outer( sizes, sizes, `+` ) - inter
    share <- ifelse( union > 0, inter / union, 0 )
    dimnames( share ) <- list( keys, keys )
    anc <- lapply( keys, function( k ) ancestors( by.name[[ parse.population.key( k )[ 1L ] ]] ) )
    names( anc ) <- keys
    distinct <- vapply( keys, function( k ) {
        a <- intersect( anc[[ k ]], keys )
        !any( share[ k, a ] >= fj.review$overlap.same.as.ancestor )
    }, logical( 1 ) )
    out <- list()
    for ( i in seq_along( keys ) ) for ( j in seq_along( keys ) ) {
        if ( j <= i || !distinct[ i ] || !distinct[ j ] || share[ i, j ] < limit ) next
        a <- keys[ i ]; b <- keys[ j ]
        if ( parse.population.key( a )[ 1L ] == parse.population.key( b )[ 1L ] ||
             a %in% anc[[ b ]] || b %in% anc[[ a ]] ) next
        out[[ length( out ) + 1L ]] <- data.frame( population.a = a, population.b = b,
                                                   share = share[ i, j ], stringsAsFactors = FALSE )
    }
    if ( length( out ) == 0L ) return( empty )
    out <- do.call( rbind, out )
    out[ order( -out$share ), , drop = FALSE ]
}


#' Slopes that follow the drawn gate
#'
#' @title Better Slope
#'
#' @description
#' A sloped threshold is traced along the negatives' own edge, which need not
#' lie where the drawn edge does.  The proposal is calculated with and
#' without the slope of each axis; a straight threshold is kept where it
#' agrees with the drawn shapes at least \code{fj.review$straight.margin}
#' better, unless the drawn edge leans (\code{fj.sloped.edge.channels}).
#' Slopes traced for rare populations stay only where they agree better than
#' slopes traced along the main negatives.  A boundary with \code{slope.negatives = "split"}
#' is kept.
#'
#' @param proposed Proposed definition.
#' @param gate.def Gate as drawn.
#' @param data,result,by.name,ctx As in \code{resolve.replicates}.
#'
#' @return The definition, with the slopes that agree best.
#'
#' @keywords internal
fj.better.slope <- function( proposed, gate.def, data, result, by.name, ctx ) {
    leaning <- fj.sloped.edge.channels( gate.def )
    axes <- Filter( function( a ) !( axis.channel( proposed, a ) %in% leaning ), sloped.axes( proposed ) )
    rare <- identical( proposed$gate.param$slope.negatives, "rare" )
    if ( identical( proposed$gate.param$slope.negatives, "split" ) ) return( proposed )
    if ( ( length( axes ) == 0L && !rare ) || !is.shape.boundary( gate.def$template ) ) return( proposed )
    straighten <- function( which ) {
        d <- proposed
        for ( a in which ) d$gate.param[[ boundary.shape.key( proposed, a ) ]] <- NULL
        if ( setequal( which, sloped.axes( proposed ) ) ) d$gate.param$slope.negatives <- NULL
        d$gate.param <- json.object( d$gate.param )
        d
    }
    parent <- data[ result$parent.events[[ gate.def$gate.name ]], , drop = FALSE ]
    drawn <- population.masks( gate.def, gate.def$template, parent )
    agreement <- function( d ) tryCatch( {
        d <- resolve.replicates( d, data, result, by.name, ctx )$gate.def
        fj.agreement( drawn, population.masks( d, calculate.gate( parent, d, ctx ), parent ) )
    }, error = function( e ) NA_real_ )
    if ( rare ) {
        main <- proposed
        main$gate.param$slope.negatives <- NULL
        if ( isTRUE( agreement( main ) >= agreement( proposed ) ) ) proposed <- main
    }
    if ( length( axes ) == 0L ) return( proposed )
    others <- lapply( unique( c( as.list( axes ), list( axes ) ) ), straighten )
    scores <- vapply( others, agreement, numeric( 1 ) )
    best <- which.max( scores )
    if ( length( best ) && isTRUE( scores[ best ] >= agreement( proposed ) + fj.review$straight.margin ) ) others[[ best ]] else proposed
}


#' Populations that a converted gate does not reproduce
#'
#' @title Lost Populations
#'
#' @description
#' The converted gate is calculated on the events of its parent and compared
#' with the shapes as drawn.  A population is lost when fewer than
#' \code{fj.review$keep.agreement} of the events in the larger of the two are
#' in both, and the others number more than \code{fj.review$evidence.min.events}.
#' Only small populations count (at most \code{fj.review$keep.share} of the
#' parent), or all of them where the gate as a whole agrees that little.
#' A nearly empty gate is the usual case: its threshold then falls among the
#' cells beside it, which are missing from the gates below.
#'
#' @param converted Converted definition.
#' @param gate.def Gate as drawn.
#' @param data,result,by.name,ctx As in \code{resolve.replicates}.
#'
#' @return Character vector of population names.
#'
#' @keywords internal
fj.lost.populations <- function( converted, gate.def, data, result, by.name, ctx ) {
    idx <- result$parent.events[[ gate.def$gate.name ]]
    if ( length( idx ) < fj.review$evidence.min.events || !is.shape.boundary( gate.def$template ) ||
         !( gate.type.of( converted ) %in% ag.threshold.types ) )
        return( character( 0 ) )
    parent <- data[ idx, , drop = FALSE ]
    drawn <- population.masks( gate.def, gate.def$template, parent )
    calculated <- tryCatch( {
        d <- resolve.replicates( converted, data, result, by.name, ctx )$gate.def
        population.masks( d, calculate.gate( parent, d, ctx ), parent )
    }, error = function( e ) NULL )
    if ( is.null( calculated ) ) return( character( 0 ) )
    poor <- isTRUE( fj.agreement( drawn, calculated ) < fj.review$keep.agreement )
    names( Filter( isTRUE, lapply( stats::setNames( nm = names( drawn ) ), function( p ) {
        both <- sum( drawn[[ p ]] & calculated[[ p ]] )
        larger <- max( sum( drawn[[ p ]] ), sum( calculated[[ p ]] ) )
        ( poor || mean( drawn[[ p ]] ) <= fj.review$keep.share ) &&
            both < fj.review$keep.agreement * larger && larger - both > fj.review$evidence.min.events
    } ) ) )
}


#' Convert imported gates into trainable gates
#'
#' @title Convert Imported Gates
#'
#' @description
#' Gates the events with the hierarchy as imported (shapes as drawn), then
#' turns each imported gate into the trainable gate the events support
#' (rules in the file header of \code{flowjo_review.R}).  The shapes as
#' drawn stay in \code{template}.  Run it on the events the model will be
#' trained on (e.g. the gate-calculation samples).
#'
#' @param gate.defs Gate definitions (e.g. from
#'   \code{\link{import.flowjo.workspace}}).
#' @param data Event matrix (display units), columns named by channel.
#' @param transforms Named list channel -> transform parameters of
#'   \code{data}.
#' @param panel Optional panel, for the viability lookup of the anchor
#'   population.
#' @param gates Names of the gates to convert; default every imported gate.
#' @param species Species of the cell types, "human" or "mouse", for the
#'   expected marker expression (\code{\link{marker.expression}}).
#' @param tail.fraction Tail fraction of the model the gates are for
#'   (\code{\link{set.tail.fraction}}); \code{NULL} is the default.
#' @param keep.as.drawn Leave a gate as drawn when its calculated thresholds
#'   lose one of its populations (\code{\link{fj.lost.populations}}), often a
#'   nearly empty one.  Such a gate does not follow a shift between batches; a
#'   message names it, and its reason in the proposals says so.  \code{FALSE}
#'   converts every gate.
#'
#' @return List with gate.definitions (converted), proposals (one row per
#'   converted gate: type before and after, algorithm per axis, reason,
#'   share below zero, share drawn positive, best agreement and, per axis,
#'   the agreement with tail and with the best mixture (NA when less than
#'   2\% of the parent or fewer than 50 events are drawn positive on an
#'   axis), and repeats, the gate above it whose thresholds it repeats) and
#'   overlaps
#'   (see \code{fj.overlapping.populations}, on the hierarchy as imported).
#'
#' @export
convert.imported.gates <- function( gate.defs, data, transforms = list(), panel = NULL,
                                    gates = NULL, species = "human", tail.fraction = NULL,
                                    keep.as.drawn = TRUE ) {
    imported <- vapply( gate.defs, function( g ) identical( g$algorithm, "imported" ), logical( 1 ) )
    names.all <- vapply( gate.defs, `[[`, character( 1 ), "gate.name" )
    todo <- names.all[ imported & ( if ( is.null( gates ) ) TRUE else names.all %in% gates ) ]
    result <- train.boundaries( gate.defs, data, transforms = transforms, tail.fraction = tail.fraction )
    zeros <- vapply( transforms[ lengths( transforms ) > 0L ],
                     function( p ) make.transform( p )$forward( 0 ), numeric( 1 ) )
    anchor <- anchor.population( gate.defs, panel )
    ctx <- gate.context( transforms = transforms, tail.fraction = tail.fraction )
    table <- marker.expression( species = species )
    types <- population.cell.types( gate.defs, table = table, species = species )
    db <- gating.database( species )
    gate.defs <- lapply( gate.defs, function( g ) {
        idx <- result$parent.events[[ g$gate.name ]]
        if ( !( g$gate.name %in% todo ) || length( idx ) < fj.review$evidence.min.events ) return( g )
        if ( length( idx ) > fj.review$fit.max.events )
            idx <- idx[ seeded.call( 42L, function() sample.int( length( idx ), fj.review$fit.max.events ) ) ]
        fj.drawn.side( g, data[ idx, , drop = FALSE ], zeros )
    } )
    rows <- list()
    kept <- character( 0 )
    shared <- list()
    out <- gate.defs
    for ( g in ordered.gate.defs( gate.defs ) ) {
        if ( !( g$gate.name %in% todo ) ) next
        ev <- tryCatch( fj.conversion.evidence( g, gate.defs, data, result, zeros, anchor, ctx, shared = shared,
                                                types = types, table = table, db = db ),
                        error = function( e ) list() )
        axes <- fj.evidence.axes( ev )
        for ( a in names( axes ) )
            if ( isTRUE( axes[[ a ]]$source %in% fj.upstream.candidates ) )
                shared <- c( shared, list( ev$upstream[[ a ]][[ axes[[ a ]]$source ]] ) )
        prop <- fj.proposed.definition( g, ev )
        prop$definition <- fj.better.slope( prop$definition, g, data, result, gates.by.name( out ), ctx )
        expected <- avoid.tail.on.positives( prop$definition, gate.defs, list(), types, table )
        prop$reasons[ names( expected$reason ) ] <- expected$reason
        d <- expected$gate.def
        i <- match( g$gate.name, names.all )
        by.choice <- !is.null( ev$split ) || any( vapply( axes, function( a ) isTRUE( a$source %in% fj.within.candidates ), logical( 1 ) ) )
        lost <- if ( keep.as.drawn && !by.choice ) fj.lost.populations( d, g, data, result, gates.by.name( out ), ctx )
        if ( length( lost ) ) {
            kept <- c( kept, g$gate.name )
            d <- g
            prop$reasons[] <- sprintf( "kept as drawn: calculated thresholds do not reproduce '%s'", paste( lost, collapse = "', '" ) )
        }
        for ( key in c( "gate.type", "gate.marker.x", "gate.marker.y", "sep.axis", "populations",
                        "gate.param", "algorithm", if ( isTRUE( ev$scatter.threshold ) && length( lost ) == 0L ) "template" ) )
            out[[ i ]][ key ] <- list( d[[ key ]] )
        axis.alg <- if ( identical( d$gate.type, "2dsep" ) )
            c( d$gate.param$algorithm.x %||% d$algorithm, d$gate.param$algorithm.y %||% d$algorithm )
            else c( d$algorithm, NA_character_ )
        num <- function( v ) if ( is.null( v ) ) NA_real_ else as.numeric( v )
        pos <- unlist( ev$positive %||% list() )
        scored <- length( ev$fit ) > 0L && length( pos ) > 0L &&
            all( pos >= fj.review$score.min.positive & pos * ev$n >= fj.review$evidence.min.events )
        by.axis <- if ( length( ev ) ) fj.evidence.axes( ev ) else list()
        agree <- function( a, k ) if ( scored ) num( by.axis[[ a ]][[ k ]] ) else NA_real_
        rows[[ length( rows ) + 1L ]] <- data.frame(
            gate = g$gate.name, imported.type = g$gate.type, type = d$gate.type,
            algorithm.x = axis.alg[ 1L ], algorithm.y = axis.alg[ 2L ],
            reason.x = prop$reasons[[ "x" ]],
            reason.y = if ( "y" %in% names( prop$reasons ) ) prop$reasons[[ "y" ]] else NA_character_,
            dropped.axis = if ( length( lost ) ) NA_character_ else ev$drop.axis %||% NA_character_, n.parent = num( ev$n ),
            below.zero.x = num( ev$below.zero$x ), below.zero.y = num( ev$below.zero$y ),
            positive.x = num( ev$positive$x ), positive.y = num( ev$positive$y ),
            agreement = if ( scored ) max( ev$fit ) else NA_real_,
            agreement.tail.x = agree( "x", "agreement.tail" ),
            agreement.mixture.x = agree( "x", "agreement.mixture" ),
            agreement.tail.y = agree( "y", "agreement.tail" ),
            agreement.mixture.y = agree( "y", "agreement.mixture" ),
            repeats = ev$repeats %||% NA_character_,
            stringsAsFactors = FALSE )
    }
    if ( length( kept ) )
        message( sprintf( "Kept as drawn, because calculated thresholds do not reproduce them: %s.", paste( kept, collapse = ", " ) ) )
    list( gate.definitions = out,
          proposals = if ( length( rows ) ) do.call( rbind, rows ) else data.frame(),
          overlaps = fj.overlapping.populations( gate.defs, result, nrow( data ) ) )
}


#' Import the gates of a FlowJo workspace
#'
#' @title Import FlowJo Workspace
#'
#' @description
#' Reads a FlowJo workspace or template, matches the parameters its gates
#' use to the panel (\code{align.flowjo.parameters}) and converts the gates
#' into gate definitions whose shapes as drawn are applied as they are
#' (algorithm "imported"), in the transforms of the data.  Convert them to
#' trainable gates with \code{\link{convert.imported.gates}}, then train
#' with \code{\link{define.gates}}.  Gates on time are skipped (the gates
#' below them start from their parent).  Choices, dropped populations and
#' skipped gates are reported with \code{message()}; the import stops when
#' no gate is left.
#'
#' @param path Workspace path.
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}
#'   (panel and transforms).
#' @param ap Autogating parameter object (singlet scatter pair).
#' @param source Name of the group or sample to import; default the group
#'   with the most populations, else the sample with the most.
#' @param mapping Optional named character vector FlowJo parameter ->
#'   antigen overriding the proposed match (\code{NA} drops a parameter).
#' @param merge.siblings Merge sibling gates drawn on the same channels.
#'
#' @return List with gate.definitions, mapping (\code{data.frame} of the
#'   proposed and final matches), dropped (messages about dropped
#'   populations and skipped gates), notes (gate ->
#'   character) and populations (FlowJo population -> "gate/pop").
#'
#' @seealso \code{\link{read.flowjo.workspace}},
#'   \code{\link{convert.imported.gates}}
#'
#' @export
import.flowjo.workspace <- function( path, fcs.setup, ap, source = NULL, mapping = NULL,
                                     merge.siblings = TRUE ) {
    ws <- read.flowjo.workspace( path )
    src <- if ( is.null( source ) ) fj.default.source( ws ) else
        Filter( function( s ) identical( s$name, source ), ws$sources )[ 1L ][[ 1L ]]
    if ( is.null( src ) )
        stop( sprintf( "No gating source%s in '%s'.",
                       if ( is.null( source ) ) "" else sprintf( " named '%s'", source ), path ) )
    transforms <- fcs.setup$ap$transform.params
    exp <- fj.experiment( fcs.setup$fcs.panel, transforms[ lengths( transforms ) > 0L ],
                          ap$singlet.scatter.parameter )
    params <- fj.gated.parameters( src )
    proposal <- align.flowjo.parameters( params, src$labels, exp, ws$affixes )
    final <- stats::setNames( proposal$channel, proposal$parameter )
    if ( length( mapping ) )
        final[ intersect( names( mapping ), names( final ) ) ] <- mapping[ intersect( names( mapping ), names( final ) ) ]
    proposal$final <- unname( final[ proposal$parameter ] )
    uncertain <- proposal[ !is.na( proposal$final ) & !( proposal$method %in% c( "name", "fluorophore" ) ) &
                           !( proposal$parameter %in% names( mapping ) ), , drop = FALSE ]
    for ( i in seq_len( nrow( uncertain ) ) )
        message( sprintf( "Check: %s -> %s (%s). %s", uncertain$parameter[ i ], uncertain$final[ i ],
                          uncertain$method[ i ], uncertain$note[ i ] ) )
    res <- fj.build.gate.definitions( src, final, exp, merge.siblings = merge.siblings,
                                      workspace.name = basename( path ) )
    dropped <- fj.plan.messages( res$plan )
    if ( length( res$gate.definitions ) == 0L )
        stop( paste( c( sprintf( "No gates could be imported from %s.", basename( path ) ), dropped ),
                     collapse = "\n" ) )
    for ( msg in dropped ) message( msg )
    message( sprintf( "%d gate(s) imported from %s.", length( res$gate.definitions ), basename( path ) ) )
    list( gate.definitions = res$gate.definitions, mapping = proposal, dropped = dropped,
          notes = res$notes, populations = res$populations )
}
