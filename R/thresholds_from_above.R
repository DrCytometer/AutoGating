# thresholds_from_above.R
#
# Sloped thresholds taken from the populations above a gate.
#
# Where nearly all cells of a population carry a marker (CD127 on CD4 T cells),
# the few negative cells do not show where the negatives end, and a threshold
# calculated on the population tends to lie inside its positive cells.  The
# populations above still have plenty of negatives.  The threshold is therefore
# fitted on the anchor, the population left by the last clean-up gate, and
# followed down the hierarchy: at each level it is pulled towards the upper edge
# of the negatives found there, by the share of the negatives counted so far
# that this level holds.  The cells low and high for the other marker are
# followed separately, so the slope changes as well as the height.
#
# The threshold from above is used only when
#   - fewer than min.negative of the cells lie below it, and
#   - no more cells lie on it than on the population's own threshold, so that it
#     does not cut through a population that is brighter than the negatives
#     above, and
#   - the cells between the two thresholds are nowhere clearly denser than on the
#     population's own threshold, which would otherwise be the gap beside a
#     population of its own.
# It applies to gates on two markers with slope.negatives "auto".  A gate whose
# mixture has three components keeps its own threshold: its lowest levels are
# those of the gated population (CD45RA on CD8 T cells) and not found among all
# leukocytes, where a third component divides the negatives.

# min.events: fewest events of the anchor; min.side: fewest negatives on one side
# of the other marker; width: cells within this distance of a threshold lie on it
# (transformed scale, 0 to 1); lines: number of lines compared, the two thresholds
# included; between: highest density between them, as a multiple of that on the
# population's own threshold.
ag.above <- list(
    min.negative = 0.25,
    min.events   = 200L,
    min.side     = 20L,
    width        = 0.01,
    lines        = 21L,
    between      = 1.2
)


#' Populations from the anchor down to the parent of a gate
#'
#' @title Anchor Line
#'
#' @description
#' The anchor is the population selected by the last clean-up gate: a gate with a
#' single population, that is either a drawn region (scatter, singlets) or a
#' threshold on one marker (viability, CD45), with only such gates above it.
#'
#' @param gate.def Gate definition with a parent.
#' @param by.name Named list of gate definitions.
#'
#' @return List of \code{c(gate, population)}, anchor first, parent last.
#'
#' @keywords internal
anchor.line <- function( gate.def, by.name ) {
    line <- list()
    g <- gate.def
    while ( !is.null( g ) && has.value( g$parent.gate ) ) {
        line <- c( list( c( g$parent.gate, g$parent.popul %||% "" ) ), line )
        g <- by.name[[ g$parent.gate ]]
    }
    clean.up <- vapply( line, function( p ) {
        g <- by.name[[ p[ 1L ] ]]
        length( g$populations ) == 1L &&
            ( !( gate.type.of( g ) %in% ag.threshold.types ) || identical( g$gate.type, "1dsep" ) )
    }, logical( 1 ) )
    last <- if ( all( clean.up ) ) length( line ) else which( !clean.up )[ 1L ] - 1L
    line[ max( last, 1L ):length( line ) ]
}


#' Upper edge of the negatives on each side of the other marker
#'
#' @title Negative Edges
#'
#' @param pair Two-column matrix: separation channel, other channel.
#' @param knots Knots of the present threshold; the cells below it are the
#'   negatives.
#' @param split Threshold on the other channel.
#' @param z Distance of the edge from the negatives' peak, in spreads.
#'
#' @return Matrix with one row for the cells below and one for those above
#'   \code{split}, and columns \code{at} (median of the other channel),
#'   \code{edge} and \code{n}; \code{at} and \code{edge} are \code{NA} with too
#'   few negatives.
#'
#' @keywords internal
negative.edges <- function( pair, knots, split, z ) {
    negative <- pair[ , 1L ] < curve.values( knots, pair[ , 2L ] )
    side <- function( rows ) {
        v <- pair[ rows, 1L ]
        if ( length( v ) < ag.above$min.side ) return( c( at = NA, edge = NA, n = length( v ) ) )
        v <- thinned.slice( v )
        peak <- kde.mode( v )
        c( at = stats::median( pair[ rows, 2L ] ), edge = peak + z * negative.spread( v, peak ), n = sum( rows ) )
    }
    low <- pair[ , 2L ] < split
    rbind( side( negative & low ), side( negative & !low ) )
}


#' Straight threshold of a set of values
#'
#' @title Straight Threshold
#'
#' @param values Values on the separation channel.
#' @param algorithm Threshold algorithm.
#' @param params Its parameters.
#'
#' @return Numeric threshold.
#'
#' @keywords internal
straight.threshold <- function( values, algorithm, params ) {
    inside <- crop.to.region( values, params$axis.lo, params$axis.hi )
    compute.threshold( if ( length( inside ) < ag.defaults$min.events ) values else inside, algorithm, params )
}


#' Follow a sloped threshold down the hierarchy
#'
#' @title Threshold From Above
#'
#' @description
#' Fits the threshold on the first population and pulls it towards the
#' negatives of each following one (see the header of
#' \code{thresholds_from_above.R}).
#'
#' @param pairs List of two-column matrices (separation channel, other
#'   channel), one per population, anchor first.
#' @param level Index of the population that the gate's own threshold is
#'   calculated on.
#' @param algorithm Threshold algorithm.
#' @param params Its parameters.
#'
#' @return Knots, or \code{NULL} when the gate's own threshold is to be used.
#'
#' @keywords internal
threshold.from.above <- function( pairs, level, algorithm, params ) {
    anchor <- pairs[[ 1L ]]
    if ( level < 2L || nrow( anchor ) < ag.above$min.events ) return( NULL )
    knots <- fit.sloped.threshold( anchor[ , 1L ], anchor[ , 2L ], algorithm, params )$knots
    if ( is.null( knots ) )
        knots <- cbind( range( anchor[ , 2L ] ), straight.threshold( anchor[ , 1L ], algorithm, params ) )
    split <- threshold.mixture( anchor[ , 2L ] )
    z <- spread.weight( anchor[ , 1L ], algorithm ) *
        stats::qnorm( 1 - ( params$tail.fraction %||% ag.defaults$tail.fraction ) )

    now <- negative.edges( anchor, knots, split, z )
    at <- now[ , "at" ]
    edge <- now[ , "edge" ]
    counted <- now[ , "n" ]
    for ( l in seq_along( pairs )[ -1L ] ) {
        now <- negative.edges( pairs[[ l ]], knots, split, z )
        found <- is.finite( now[ , "edge" ] )
        here <- ifelse( found, now[ , "at" ], at )
        if ( all( is.finite( here ) ) && here[ 2L ] > here[ 1L ] ) {
            move <- now[ , "n" ] / ( now[ , "n" ] + counted ) * ( now[ , "edge" ] - edge )
            move[ !is.finite( move ) ] <- 0
            knots <- rbind( knots, cbind( here, curve.values( knots, here ) ) )
            knots <- knots[ order( knots[ , 1L ] ), , drop = FALSE ]
            knots <- knots[ !duplicated( knots[ , 1L ] ), , drop = FALSE ]
            knots[ , 2L ] <- cummax( knots[ , 2L ] +
                stats::approx( here, move, xout = knots[ , 1L ], rule = 2 )$y )
            edge <- edge + move
            counted <- counted + ifelse( found, now[ , "n" ], 0 )
        }
        if ( l == level ) {
            below <- mean( pairs[[ l ]][ , 1L ] < curve.values( knots, pairs[[ l ]][ , 2L ] ) )
            if ( !isTRUE( below < ag.above$min.negative ) ) return( NULL )
        }
    }
    if ( nrow( knots ) < 2L || !all( is.finite( knots ) ) ) return( NULL )

    own <- straight.threshold( pairs[[ level ]][ , 1L ], algorithm, params )
    gated <- pairs[[ length( pairs ) ]]
    above <- curve.values( knots, gated[ , 2L ] )
    # Share of the cells lying on lines from the threshold from above (0) to the own one (1).
    lying.on <- vapply( seq( 0, 1, length.out = ag.above$lines ), function( k )
        mean( abs( gated[ , 1L ] - ( 1 - k ) * above - k * own ) < ag.above$width ), numeric( 1 ) )
    on.own <- lying.on[ ag.above$lines ]
    if ( !isTRUE( lying.on[ 1L ] <= on.own && max( lying.on ) <= ag.above$between * on.own ) ) return( NULL )
    unname( knots )
}


#' Take thresholds of mostly positive markers from the populations above
#'
#' @title Thresholds From Above
#'
#' @description
#' Applies to the sloped axes of a gate on two markers with
#' \code{slope.negatives = "auto"}, except those with algorithm
#' \code{"kde_min"} (a valley between two populations, not the edge of the
#' negatives), mixtures with three components, those copied from another gate and those already set.  See the
#' header of \code{thresholds_from_above.R} for when the threshold from above is
#' used.
#'
#' @param gate.def Effective gate definition.
#' @param data Event matrix the hierarchy is run on.
#' @param result Gating result so far.
#' @param by.name Named list of gate definitions.
#' @param ctx Calculation context (notes are added to it).
#'
#' @return List with \code{gate.def}, in which the axes concerned have their
#'   knots in \code{fixed.curve.x/y}, and \code{axes}.
#'
#' @keywords internal
thresholds.from.above <- function( gate.def, data, result, by.name, ctx ) {
    out <- list( gate.def = gate.def, axes = character( 0 ) )
    gp <- gate.def$gate.param
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) || !has.value( gate.def$parent.gate ) ||
         !identical( gp$slope.negatives, "auto" ) )
        return( out )
    line <- anchor.line( gate.def, by.name )
    keys <- vapply( line, function( p ) population.key( p[ 1L ], p[ 2L ] ), "" )
    two <- identical( gate.def$gate.type, "2dsep" )
    for ( axis in sloped.axes( gate.def ) ) {
        channels <- c( axis.channel( gate.def, axis ), condition.channel( gate.def, axis ) )
        if ( !all( channels %in% colnames( data ) ) || is.matrix( gp[[ paste0( "fixed.curve.", axis ) ]] ) ||
             has.value( gp[[ paste0( "fixed.threshold.", axis ) ]] ) )
            next
        algorithm <- axis.algorithm( gate.def, axis )
        level <- length( line )
        if ( algorithm == "replicate" ) {
            source <- gp[[ paste0( "replicate.", axis ) ]]
            level <- if ( has.value( source$population ) ) match( source$population, keys ) else NA
            algorithm <- source$algorithm %||% "tail"
        }
        if ( is.na( level ) || algorithm == "kde_min" ) next

        suffix <- if ( two ) paste0( ".", axis ) else ""
        setting <- function( key, default ) gp[[ paste0( key, suffix ) ]] %||% gp[[ key ]] %||% default
        if ( algorithm == "mixture" && setting( "mixture.components", 2L ) > 2L ) next
        params <- list( tail.fraction = axis.tail.fraction( gate.def, axis, ctx$tail.fraction ),
                        axis.lo = as.numeric( setting( "axis.lo", default.axis.lo( algorithm ) ) ),
                        axis.hi = as.numeric( setting( "axis.hi", ag.defaults$axis.hi ) ),
                        slope.negatives = "main" )
        for ( k in c( "slope.slices", "slope.min.events", "slope.body" ) ) params[[ k ]] <- gp[[ k ]]
        pairs <- lapply( line, function( p ) trim.events(
            data[ result$events[[ p[ 1L ] ]][[ p[ 2L ] ]], channels, drop = FALSE ], ag.defaults$quantile.trim ) )
        knots <- threshold.from.above( pairs, level, algorithm, params )
        if ( is.null( knots ) ) next

        knots[ , 2L ] <- vapply( knots[ , 2L ], function( t )
            nudge.threshold( t, threshold.factor( gp, suffix ), ctx$transforms[[ channels[ 1L ] ]] )$threshold,
            numeric( 1 ) )
        out$gate.def$gate.param[[ paste0( "fixed.curve.", axis ) ]] <- knots
        out$gate.def$gate.param[[ paste0( "replicate.", axis ) ]] <- NULL
        if ( two ) out$gate.def$gate.param[[ paste0( "algorithm.", axis ) ]] <- algorithm
        else out$gate.def$algorithm <- algorithm
        out$axes <- c( out$axes, axis )
        ctx$notes <- c( ctx$notes, sprintf( "%s: threshold taken from the populations above", channels[ 1L ] ) )
    }
    if ( two && length( out$axes ) )
        out$gate.def$algorithm <- out$gate.def$gate.param$algorithm.x %||% out$gate.def$algorithm
    out
}
