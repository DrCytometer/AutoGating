# population_shape.R
#
# Whether a population is mostly positive, in two parts or nearly negative for a
# marker, read from the cells themselves.
#
# The expected expression of a marker chooses how a threshold is calculated
# (marker_expression.R), but a stain can be weak, cells can be activated, and for
# many markers there is no expectation.  Each threshold needs something different
# from the cells: a mixture needs two groups of cells, a tail needs a negative
# peak, and where most cells are positive neither is found on the population
# itself.  A mixture fitted to nearly negative cells puts both of its components
# on the one negative peak, and its threshold then divides the negative cells.
#
# Four measures, all on the transformed scale, tell the cases apart:
#   shift    distance of the population's lowest main peak from that of the anchor
#            (the cells left by the last clean-up gate), in spreads of the anchor's
#            negative cells
#   height   distance of the same peak from zero, in the usual spread of negative
#            cells: the median, over the markers of the model, of the spread below
#            the anchor's peak.  It is used where the scale extends below zero.
#   mirrored negative cells lie symmetrically about their peak, so the cells below
#            the mirror image of a cut are as many as the negative cells above the
#            cut.  This is their number as a share of all cells above the cut
#            between two mixture components.
#   dip      lowest density between the peak and a further one above it
#
# In this order:
#   positive  shift of 3 or more: the threshold is the robust tail of the anchor,
#             or that of negative cells of usual spread centred on zero where this is
#             lower, since the anchor can be positive as well (sorted or expanded
#             T cells).  A sloped threshold is left to thresholds_from_above.R.
#             Where a smaller, brighter group lies beyond a dip (CD141 on dendritic
#             cells, all of them dim but few bright), the expected choice is kept.
#             So is an expected mixture where the gate names the cells on both sides
#             and the cells above the peak are not mirrored below it, as for negative
#             below: the population has more background than the anchor and still
#             falls into two groups (FOXP3 on CD4 T cells, whose unspecific staining
#             lies above all other cells).
#   two       mirrored share of at most a half: the cells above the cut are
#             mostly a population of their own.  An expected mixture is kept, and so
#             is a robust tail below the blend; otherwise the threshold is the blend.
#   positive  height of 3 or more: as above.
#   dip       a dip below the robust tail: the threshold is the dip.
#   unclear   height of 2 or more: the expected choice is kept.
#   negative  all others: the threshold is the robust tail.  An expected mixture is
#             kept while at least half of the cells more than 2 spreads above the
#             peak are not mirrored below it: the positive cells are there, but too
#             close to the negatives for the mixture to show them (CD45RA on CD4 T
#             cells in a weak stain).  Where the gate keeps only one side of its
#             other axis, the cells on that side must be nearly negative as well:
#             otherwise the expected choice is kept, since a small positive group
#             among them (CD127 on HLA-DR- cells) is hidden by the cells that the
#             other marker takes out.
#
# Only thresholds chosen from the expected expression are changed, and only while
# they are calculated on the gate's own parent (gate.param$expected.x/y holds the
# algorithm that was chosen), or on the population that stands in for a parent that
# varies between donors (rule 5 in marker_expression.R): the shape is then read from
# that population.  Manual thresholds, algorithms set by the user or by
# a rule for one marker, and mixtures of three components stay as they are.
#
# A threshold borrowed from other lymphocytes (gate.param$borrowed.x/y holds the
# algorithm used on them) is compared with the parent as well: it is given up for
# the mixture of the parent when that mixture has two groups with a dip between them
# and the threshold lies above the mean of the upper one (CD27 on B cells, borrowed
# from natural killer cells).  For a small bright group (gate.param$bright.group.x/y,
# the algorithm used without one) the threshold is the dip above the main peak.  A
# group too rare to show in the density of all cells (gate.param$rare.group.x/y) is
# looked for among the cells beyond the edge of the negative ones.

# min.events: fewest events of the population and of the anchor; fit.events:
# most events the mixture is fitted on (a seeded subsample); shift, height,
# unclear: see above; mirrored: largest mirrored share of two populations;
# dip.rise: height of the further peak as a multiple of the density in the dip;
# dip.above: smallest share of cells above the dip; bright: largest share of the
# cells of a mostly positive population that counts as a brighter group;
# rare.events: fewest cells of a rare group;
# borrowed.dip: highest density between the two groups of the parent, as a share of
# that at the mean of the lower one of them; borrowed.minor: smallest share of the
# cells in one of these groups.
ag.shape <- list(
    min.events = 200L,
    fit.events = 20000L,
    shift      = 3,
    height     = 3,
    unclear    = 2,
    mirrored   = 0.5,
    dip.rise   = 1.25,
    dip.above  = 0.005,
    bright     = 0.25,
    rare.events = 20L,
    borrowed.dip   = 0.9,
    borrowed.minor = 0.05
)


#' Share of the cells above a cut that the mirrored lower side explains
#'
#' @title Mirrored Share
#'
#' @description
#' Negative cells are taken as symmetric about their peak, so as many of them lie
#' above a cut as lie below its mirror image.
#'
#' @param x Numeric vector.
#' @param peak Peak of the negative cells.
#' @param cut Cut above the peak.
#'
#' @return Number between 0 (all cells above the cut are positive) and 1 (none
#'   need be); 1 for a cut at or below the peak.
#'
#' @keywords internal
mirrored.share <- function( x, peak, cut ) {
    if ( cut <= peak ) return( 1 )
    min( 1, sum( x < 2 * peak - cut ) / max( sum( x > cut ), 1L ) )
}


#' Lowest dip in the density above a peak
#'
#' @title Dip Above Peak
#'
#' @param x Numeric vector.
#' @param peak Peak of the negative cells.
#'
#' @return Position of the dip, or \code{NA} when no further peak rises
#'   \code{ag.shape$dip.rise} times above one, or fewer than
#'   \code{ag.shape$dip.above} of the cells lie beyond it.
#'
#' @keywords internal
dip.above.peak <- function( x, peak ) {
    k <- kde.grid( x )
    from <- which.min( abs( k$grid - peak ) )
    dip <- NA_integer_
    for ( j in Filter( function( p ) p > from, find.peaks( k$density ) ) ) {
        low <- from - 1L + which.min( k$density[ from:j ] )
        if ( k$density[ j ] >= ag.shape$dip.rise * k$density[ low ] &&
             mean( x > k$grid[ low ] ) >= ag.shape$dip.above &&
             ( is.na( dip ) || k$density[ low ] < k$density[ dip ] ) )
            dip <- low
    }
    if ( is.na( dip ) ) NA_real_ else k$grid[ dip ]
}


#' Lowest dip in the density beyond the edge of the negative cells
#'
#' @title Dip Beyond Edge
#'
#' @description
#' Finds a group of cells too rare to show in the density of the whole population,
#' such as invariant natural killer T cells among T cells.
#'
#' @param x Numeric vector.
#' @param tail.fraction As in \code{\link{threshold.robust.tail}}, which finds the edge.
#'
#' @return Position of the dip, or \code{NA} when there is none or fewer than
#'   \code{ag.shape$rare.events} cells lie beyond it.
#'
#' @keywords internal
dip.beyond.edge <- function( x, tail.fraction = ag.defaults$tail.fraction ) {
    edge <- threshold.robust.tail( x, tail.fraction )
    beyond <- x[ x > edge ]
    if ( length( beyond ) < ag.shape$min.events ) return( NA_real_ )
    dip <- dip.above.peak( beyond, edge )
    if ( is.finite( dip ) && sum( beyond > dip ) >= ag.shape$rare.events ) dip else NA_real_
}


#' Shape of a population on one marker
#'
#' @title Population Shape
#'
#' @description
#' Tells from the cells whether a population is mostly positive for a marker, has
#' a positive and a negative part, or is nearly negative (see the header of
#' \code{population_shape.R}).
#'
#' @param x Values of the population (transformed scale).
#' @param anchor Values of the anchor, the cells left by the last clean-up gate.
#' @param zero Zero on the same scale; \code{NA} when the scale does not extend
#'   below it.
#' @param usual.spread Usual spread of negative cells; \code{NA} when not known.
#' @param tail.fraction As in \code{\link{threshold.robust.tail}}.
#'
#' @return List with \code{shape} ("positive", "two", "dip", "unclear" or
#'   "negative"); \code{threshold}, for a dip and for a positive population
#'   whose threshold is set from zero, otherwise \code{NA}; and the measures
#'   \code{shift}, \code{height}, \code{mirrored} and \code{mirrored.edge},
#'   the mirrored share of the cells more than 2 spreads above the peak.
#'
#' @examples
#' set.seed( 1 )
#' negative <- rnorm( 2000, 0.2, 0.04 )
#' population.shape( negative, negative )$shape
#' population.shape( c( negative, rnorm( 1000, 0.6, 0.05 ) ), negative )$shape
#' population.shape( rnorm( 2000, 0.6, 0.05 ), negative )$shape
#'
#' @export
population.shape <- function( x, anchor, zero = NA_real_, usual.spread = NA_real_,
                              tail.fraction = ag.defaults$tail.fraction ) {
    peak <- negative.peak( x )
    anchor.peak <- negative.peak( anchor )
    shift <- ( peak - anchor.peak ) / negative.spread( anchor, anchor.peak )
    height <- ( peak - zero ) / usual.spread
    out <- list( shape = "negative", threshold = NA_real_, shift = shift, height = height,
                 mirrored = mirrored.share( x, peak, mixture.crossing( fit.mixture( fitted.sample( x ), 2L ) ) ),
                 mirrored.edge = mirrored.share( x, peak, peak + 2 * negative.spread( x, peak ) ) )
    if ( isTRUE( shift >= ag.shape$shift ) ) out$shape <- "positive"
    else if ( out$mirrored <= ag.shape$mirrored ) out$shape <- "two"
    else if ( isTRUE( height >= ag.shape$height ) ) out$shape <- "positive"
    else {
        dip <- dip.above.peak( x, peak )
        if ( isTRUE( dip < threshold.robust.tail( x, tail.fraction ) ) ) {
            out$shape <- "dip"
            out$threshold <- dip
        } else if ( isTRUE( height >= ag.shape$unclear ) ) out$shape <- "unclear"
    }
    if ( out$shape == "positive" && isTRUE( mean( x > dip.above.peak( x, peak ) ) <= ag.shape$bright ) )
        out$shape <- "unclear"
    if ( out$shape == "positive" ) {
        edge <- zero + stats::qnorm( 1 - tail.fraction ) * usual.spread
        if ( isTRUE( edge < threshold.robust.tail( anchor, tail.fraction ) ) ) out$threshold <- edge
    }
    out
}


#' Usual spread of the negative cells
#'
#' @title Usual Spread
#'
#' @description
#' Median, over the fluorescence channels that the gates use, of the spread of the
#' anchor's negative cells.  Calculated once per anchor and kept in \code{ctx}.
#'
#' @param ctx Calculation context, with the transforms.
#' @param data Event matrix the hierarchy is run on.
#' @param events Rows of the anchor.
#' @param key Population key of the anchor.
#' @param by.name Named list of gate definitions.
#'
#' @return Numeric, \code{NA} without a transformed channel.
#'
#' @keywords internal
usual.spread <- function( ctx, data, events, key, by.name ) {
    if ( !is.null( ctx$spread[[ key ]] ) ) return( ctx$spread[[ key ]] )
    channels <- unique( unlist( lapply( Filter( function( g ) gate.type.of( g ) %in% ag.threshold.types, by.name ),
        function( g ) vapply( threshold.axes( g ), function( a ) axis.channel( g, a ), "" ) ) ) )
    channels <- Filter( function( ch ) isTRUE( ctx$transforms[[ ch ]]$id == 1 ), intersect( channels, colnames( data ) ) )
    spreads <- vapply( channels, function( ch ) {
        v <- shape.values( data[ events, ch ] )
        if ( length( v ) < ag.shape$min.events ) NA_real_ else negative.spread( v, negative.peak( v ) )
    }, numeric( 1 ) )
    spread <- if ( any( is.finite( spreads ) ) ) stats::median( spreads[ is.finite( spreads ) ] ) else NA_real_
    ctx$spread[[ key ]] <- spread
    spread
}


#' Values a shape is read from
#'
#' @title Shape Values
#'
#' @param x Values of a population.
#'
#' @return \code{x} without its extreme events and those off the scale.
#'
#' @keywords internal
shape.values <- function( x ) crop.to.region( trim.events( x, ag.defaults$quantile.trim ), 0, ag.defaults$axis.hi )


#' Cells on the side of the other axis that a gate keeps
#'
#' @title Cells On Kept Side
#'
#' @description
#' A gate such as CD127+HLA-DR- keeps cells on one side of HLA-DR only, and its
#' CD127 threshold matters for those cells alone.  The sides are told apart with
#' the blend threshold of the other marker.
#'
#' @param gate.def Gate definition.
#' @param axis "x" or "y", the axis whose threshold is considered.
#' @param data Event matrix the hierarchy is run on.
#' @param events Rows of the gate's parent.
#' @param tail.fraction Tail fraction of the blend threshold.
#'
#' @return The rows on the kept side; all of \code{events} for a gate with one
#'   axis, or with populations on both sides.
#'
#' @keywords internal
cells.on.kept.side <- function( gate.def, axis, data, events, tail.fraction = ag.defaults$tail.fraction ) {
    if ( !identical( gate.def$gate.type, "2dsep" ) ) return( events )
    other <- setdiff( c( "x", "y" ), axis )
    regions <- unlist( lapply( gate.def$populations, `[[`, "region" ) )
    sides <- unique( unlist( regmatches( regions, gregexpr( paste0( other, "[+-]" ), regions ) ) ) )
    channel <- axis.channel( gate.def, other )
    if ( length( sides ) != 1L || !( channel %in% colnames( data ) ) ) return( events )
    values <- data[ events, channel ]
    beyond <- values >= threshold.blend( shape.values( values ), tail.fraction )
    events[ if ( endsWith( sides, "+" ) ) beyond else !beyond ]
}


#' Seeded sample that a mixture is fitted on
#'
#' @title Fitted Sample
#'
#' @param x Numeric vector.
#'
#' @return \code{x}, or \code{ag.shape$fit.events} of its values.
#'
#' @keywords internal
fitted.sample <- function( x ) {
    if ( length( x ) <= ag.shape$fit.events ) return( x )
    x[ seeded.call( 0L, function() sample.int( length( x ), ag.shape$fit.events ) ) ]
}


#' Whether a threshold lies beyond the positive cells
#'
#' @title Beyond Positive Cells
#'
#' @description
#' Fits two normal distributions to the cells.  They count as two groups when each
#' holds enough cells and the density of the fit falls between their means.
#'
#' @param x Values of a population.
#' @param threshold Threshold taken from another population.
#'
#' @return \code{TRUE} when \code{x} has two groups and \code{threshold} is above
#'   the mean of the brighter one.
#'
#' @keywords internal
beyond.positive.cells <- function( x, threshold ) {
    fit <- fit.mixture( fitted.sample( x ), 2L )
    if ( min( fit$weight ) < ag.shape$borrowed.minor || threshold <= max( fit$mean ) || min( fit$sd ) <= 0 )
        return( FALSE )
    at <- seq( min( fit$mean ), max( fit$mean ), length.out = 101L )
    density <- fit$weight[ 1L ] * stats::dnorm( at, fit$mean[ 1L ], fit$sd[ 1L ] ) +
        fit$weight[ 2L ] * stats::dnorm( at, fit$mean[ 2L ], fit$sd[ 2L ] )
    min( density ) <= ag.shape$borrowed.dip * min( density[ c( 1L, 101L ) ] )
}


#' Compare thresholds from elsewhere with the cells they divide
#'
#' @title Checked on Parent
#'
#' @description
#' Gives up a borrowed threshold that lies beyond the positive cells of the parent,
#' and places the threshold of a small bright group (see the header of
#' \code{population_shape.R}).
#'
#' @inheritParams thresholds.by.shape
#'
#' @return List with \code{gate.def}, the definition to calculate, and
#'   \code{text}, a named character vector with what was changed on each axis.
#'
#' @keywords internal
checked.on.parent <- function( gate.def, data, result, by.name, ctx ) {
    out <- list( gate.def = gate.def, text = character( 0 ) )
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) || !has.value( gate.def$parent.gate ) )
        return( out )
    gp <- gate.def$gate.param
    two <- identical( gate.def$gate.type, "2dsep" )
    parent <- result$events[[ gate.def$parent.gate ]][[ gate.def$parent.popul %||% "" ]]
    on.the.cells <- function( g, axis, algorithm ) {
        g$gate.param[[ paste0( "replicate.", axis ) ]] <- NULL
        if ( two ) g$gate.param[[ paste0( "algorithm.", axis ) ]] <- algorithm
        if ( axis == "x" ) g$algorithm <- algorithm
        g
    }
    for ( axis in threshold.axes( gate.def ) ) {
        channel <- axis.channel( gate.def, axis )
        borrowed <- gp[[ paste0( "borrowed.", axis ) ]]
        rare <- gp[[ paste0( "rare.group.", axis ) ]]
        bright <- rare %||% gp[[ paste0( "bright.group.", axis ) ]]
        if ( is.null( borrowed ) && is.null( bright ) || !( channel %in% colnames( data ) ) ||
             has.value( gp[[ paste0( "fixed.threshold.", axis ) ]] ) || is.matrix( gp[[ paste0( "fixed.curve.", axis ) ]] ) )
            next
        source <- gp[[ paste0( "replicate.", axis ) ]]
        elsewhere <- identical( axis.algorithm( gate.def, axis ), "replicate" ) && has.value( source$population )
        algorithm <- if ( elsewhere ) source$algorithm else axis.algorithm( gate.def, axis )
        there <- parent
        if ( elsewhere ) {
            key <- parse.population.key( source$population, by.name )
            there <- result$events[[ key[ 1L ] ]][[ key[ 2L ] ]]
        }
        values <- shape.values( data[ there, channel ] )
        if ( length( values ) < ag.shape$min.events ) next
        suffix <- if ( two ) paste0( ".", axis ) else ""
        if ( !is.null( bright ) ) {
            dip <- if ( !identical( bright, algorithm ) ) NA_real_
                   else if ( is.null( rare ) ) dip.above.peak( values, negative.peak( values ) )
                   else dip.beyond.edge( crop.to.region( data[ there, channel ], 0, ag.defaults$axis.hi ),
                                         axis.tail.fraction( gate.def, axis, ctx$tail.fraction ) )
            if ( !is.finite( dip ) ) next
            if ( elsewhere ) out$gate.def <- on.the.cells( out$gate.def, axis, algorithm )
            out$gate.def$gate.param[[ paste0( "fixed.threshold.", axis ) ]] <-
                nudge.threshold( dip, threshold.factor( gp, suffix ), ctx$transforms[[ channel ]] )$threshold
            out$gate.def$gate.param[[ boundary.shape.key( gate.def, axis ) ]] <- "straight"
            out$text[[ axis ]] <- sprintf( "%s: threshold at the dip below the brightest cells", channel )
            next
        }
        x <- shape.values( data[ parent, channel ] )
        if ( !elsewhere || !identical( borrowed, algorithm ) || length( x ) < ag.shape$min.events ) next
        # As the gate would take it, on one line and before any move by backgating.
        alone <- gate.def
        alone$gate.param[[ boundary.shape.key( gate.def, axis ) ]] <- "straight"
        alone$gate.param[[ paste0( "threshold.shift.", axis ) ]] <- NULL
        threshold <- resolve.replicates( alone, data, result, by.name, ctx )$gate.def$gate.param[[ paste0( "fixed.threshold.", axis ) ]]
        if ( is.null( threshold ) || !beyond.positive.cells( x, threshold ) ) next
        out$gate.def <- on.the.cells( out$gate.def, axis, "mixture" )
        out$text[[ axis ]] <- sprintf(
            "%s: the threshold of %s lies beyond the positive cells; calculated on the cells themselves",
            channel, source$population )
    }
    out
}


#' Does a gate name the cells on both sides of its threshold
#'
#' @title Names Both Sides
#'
#' @param gate.def Gate definition with one marker.
#'
#' @return \code{TRUE} where one population lies below the threshold and one above it.
#'
#' @keywords internal
names.both.sides <- function( gate.def ) {
    sides <- vapply( gate.def$populations, function( p ) as.character( p$region %||% "" ), character( 1 ) )
    all( c( "below", "above" ) %in% sides )
}


#' Fit the threshold algorithms of a gate to the shape of its parent
#'
#' @title Thresholds By Shape
#'
#' @description
#' Applies to each threshold that was chosen from the expected expression and is
#' calculated on the gate's parent, or on the population that stands in for it (see
#' the header of \code{population_shape.R}).
#'
#' @param gate.def Effective gate definition.
#' @param data Event matrix the hierarchy is run on.
#' @param result Gating result so far.
#' @param by.name Named list of gate definitions.
#' @param ctx Calculation context.
#'
#' @return List with \code{gate.def}, the definition to calculate;
#'   \code{text}, a named character vector with what was found on each axis that
#'   was changed; and \code{edge}, the axes whose threshold was set at the edge of
#'   negative cells around zero.
#'
#' @keywords internal
thresholds.by.shape <- function( gate.def, data, result, by.name, ctx ) {
    out <- list( gate.def = gate.def, text = character( 0 ), edge = character( 0 ) )
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) || !has.value( gate.def$parent.gate ) )
        return( out )
    gp <- gate.def$gate.param
    two <- identical( gate.def$gate.type, "2dsep" )
    from <- gp$replicate.x
    if ( !two && identical( gate.def$algorithm, "replicate" ) && has.value( from$population ) &&
         identical( gp$expected.x, from$algorithm ) ) {
        key <- parse.population.key( from$population, by.name )
        there <- gate.def
        there[ c( "algorithm", "parent.gate", "parent.popul" ) ] <- list( from$algorithm, key[ 1L ], key[ 2L ] )
        there$gate.param$replicate.x <- NULL
        shaped <- thresholds.by.shape( there, data, result, by.name, ctx )
        if ( length( shaped$text ) == 0L ) return( out )
        there <- shaped$gate.def
        if ( !identical( there$algorithm, "replicate" ) && !has.value( there$gate.param$fixed.threshold.x ) )
            there <- threshold.on.population( there, "x", from$population )
        out$gate.def[ c( "algorithm", "gate.param" ) ] <- there[ c( "algorithm", "gate.param" ) ]
        out$edge <- shaped$edge
        out$text <- vapply( shaped$text, sprintf, character( 1 ), fmt = paste0( "%s (read on ", from$population, ")" ) )
        return( out )
    }
    parent <- result$events[[ gate.def$parent.gate ]][[ gate.def$parent.popul %||% "" ]]
    line <- anchor.line( gate.def, by.name )
    anchor <- population.key( line[[ 1L ]][ 1L ], line[[ 1L ]][ 2L ] )
    on.anchor <- result$events[[ line[[ 1L ]][ 1L ] ]][[ line[[ 1L ]][ 2L ] ]]
    for ( axis in threshold.axes( gate.def ) ) {
        channel <- axis.channel( gate.def, axis )
        suffix <- if ( two ) paste0( ".", axis ) else ""
        setting <- function( key, default ) gp[[ paste0( key, suffix ) ]] %||% gp[[ key ]] %||% default
        algorithm <- axis.algorithm( gate.def, axis )
        if ( !identical( gp[[ paste0( "expected.", axis ) ]], algorithm ) || !( channel %in% colnames( data ) ) ||
             setting( "mixture.components", 2L ) > 2L || has.value( gp[[ paste0( "within.", axis ) ]] ) ||
             has.value( gp[[ paste0( "fixed.threshold.", axis ) ]] ) || is.matrix( gp[[ paste0( "fixed.curve.", axis ) ]] ) )
            next
        x <- shape.values( data[ parent, channel ] )
        above <- shape.values( data[ on.anchor, channel ] )
        if ( min( length( x ), length( above ) ) < ag.shape$min.events ) next

        scale <- ctx$transforms[[ channel ]]
        spread <- usual.spread( ctx, data, on.anchor, anchor, by.name )
        zero <- if ( isTRUE( scale$id == 1 ) ) make.transform( scale )$forward( 0 ) else NA_real_
        if ( !isTRUE( zero > ag.shape$unclear * spread ) ) zero <- NA_real_
        fraction <- axis.tail.fraction( gate.def, axis, ctx$tail.fraction )
        found <- population.shape( x, above, zero, spread, fraction )
        wanted <- switch( found$shape, negative = , positive = "robust_tail", algorithm )
        # A tail that already lies below the blend leaves no more negatives above it.
        if ( found$shape == "two" && algorithm != "mixture" )
            wanted <- if ( algorithm == "robust_tail" && threshold.blend( x, fraction ) >= threshold.robust.tail( x, fraction ) ) algorithm else "blend"
        if ( found$shape == "negative" ) {
            side <- shape.values( data[ cells.on.kept.side( gate.def, axis, data, parent, ctx$tail.fraction ), channel ] )
            if ( length( side ) >= ag.shape$min.events && length( side ) < length( x ) ) {
                kept <- population.shape( side, above, zero, spread, fraction )
                if ( kept$shape != "negative" || kept$mirrored.edge <= ag.shape$mirrored ) next
            }
        }
        sloped <- boundary.shape( gate.def, axis ) == "sloped"
        if ( found$shape == "positive" && algorithm == "mixture" && !two && found$mirrored.edge <= ag.shape$mirrored &&
             names.both.sides( gate.def ) ) next
        moved <- found$shape == "positive" || is.finite( found$threshold )
        dim <- found$shape == "negative" && algorithm == "mixture" && found$mirrored.edge <= ag.shape$mirrored
        if ( dim || !moved && wanted == algorithm || found$shape == "positive" && sloped ) next
        if ( is.finite( found$threshold ) ) {
            if ( found$shape == "positive" ) out$edge <- c( out$edge, axis )
            out$gate.def$gate.param[[ paste0( "fixed.threshold.", axis ) ]] <- nudge.threshold( found$threshold,
                threshold.factor( gp, suffix ), scale )$threshold
            out$gate.def$gate.param[[ boundary.shape.key( gate.def, axis ) ]] <- "straight"
        } else if ( two ) out$gate.def$gate.param[[ paste0( "algorithm.", axis ) ]] <- wanted
        else out$gate.def$algorithm <- wanted
        if ( found$shape == "positive" && is.na( found$threshold ) )
            out$gate.def <- threshold.on.population( out$gate.def, axis, anchor )
        out$text[[ axis ]] <- sprintf( "%s: %s", channel, switch( found$shape,
            positive = if ( is.finite( found$threshold ) ) "most cells are positive; threshold at the edge of negative cells around zero"
                else sprintf( "most cells are positive; tail threshold calculated on %s", anchor ),
            two = "a positive and a negative part; blend threshold",
            dip = "threshold at the dip above the negative cells",
            negative = "nearly all cells are negative; tail threshold" ) )
    }
    if ( two && length( out$text ) )
        out$gate.def$algorithm <- out$gate.def$gate.param$algorithm.x %||% out$gate.def$algorithm
    out
}
