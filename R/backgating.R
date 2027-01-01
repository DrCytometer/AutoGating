# backgating.R
#
# Checks each gate with the populations found below it, and moves the
# thresholds that cut into them.
#
# A population is found by several markers.  Leaving one of them out shows
# where the population lies on that marker, also beyond the gate: CD14+ CD3-
# CD19- cells on both sides of the viability threshold show whether the
# threshold removes monocytes.  Where a population runs on past a threshold,
# the threshold is moved to the far edge of the population: the lowest point
# before the density climbs again, the point where the density falls to
# ag.backgate$edge of its peak, or ag.backgate$reach times the population's
# spread, measured on its uncut side, from the peak, whichever comes first.
#
# When the populations on the two sides of a threshold ask for different
# places, the threshold goes where the mean fraction lost is smallest, each
# population counting the same whatever its size.  A threshold stops where it
# would climb into cells that belong to no population asking for the move.
#
# Between two named populations that a single marker divides, a threshold takes
# at most the fraction ag.backgate$foreign of the cells beyond the place that its
# algorithm found, since no other marker tells whose cells they are.
#
# A threshold that would have to move by ag.backgate$max.shift or more goes back
# to the place that its algorithm found: the cells that ask for so large a move
# are mostly of another type, such as neutrophils beside natural killer cells.
# A clean-up gate (ag.clean.up) moves by ag.backgate$max.clean.up at most, and
# stops there: its threshold differs between samples and no cell type lies beyond
# it, but dead cells and debris do.  The viability threshold never moves up past the
# low point between the living and the dead cells (below.valley()): dead cells are
# bright in many channels, so some are counted among the populations below.
#
# The singlet gate is checked in the same way on the ratio of height to area.
# Its lower edge moves down when a population loses more cells there than the
# other populations do, by the fraction ag.backgate$lost.singlets at least: large cells,
# such as monocytes, have a lower ratio than lymphocytes.  Human CD14+ and CD16+
# monocytes and CD66b+ (or CD15+) granulocytes are landmarks (ag.singlet.landmarks):
# they are compared with the lymphocytes directly, and the edge moves for them as
# soon as they lose more by the fraction ag.backgate$lost.  It stays above the
# doublets, within a factor ag.defaults$singlet.ratio.step of the population's
# most common ratio.
#
# A threshold that moved and is then asked to move as clearly to the other side
# of the place that its algorithm found returns to that place: the populations on
# its two sides pull in turn, and a few dozen cells can decide where it ends.
#
# A cell type whose own marker is not in the panel can still be gated as the cells
# without the marker of another type, such as CD8 T cells as the CD4- T cells
# (stand.in, set by build.gating.model()).  Without the marker of a gate above it,
# it also holds every other cell that lacks that marker: CD4- cells found without
# CD3 are mostly B cells.  It, and the populations below it, then count for the
# gate only if a marker between the two is positive on them.
#
# A threshold with gate.param$never.raised.x / .y is only ever lowered (ag.never.raised).
#
# A part of a cell type, such as the PD-1+ cells of the central memory T cells (subset,
# see is.part.of.type()), does not count for the gates above it: the cell type itself
# does.  Without CCR7, the PD-1+ central memory cells also hold the effector memory
# cells, and dead cells are bright in many channels.
#
# A move is stored in gate.param$threshold.shift.x / .y, on the display scale (in
# threshold.shift.ratio, as a log10 ratio, for a singlet gate), and added to whatever threshold the gate's algorithm finds, so the gate is
# still calculated for each new data set.


# max.rounds   rounds of checking and training
# min.events   smallest population that counts
# lost         a gate is moved when a population loses more than this fraction
# lost.singlets  the same for a singlet gate, compared with the other populations
# foreign      a larger fraction beyond the gate is another population, unless
#              the gate has no population there (viability, CD45)
# valley       a density minimum counts below this fraction of the peak and
#              of the density beyond it
# edge, reach  far edge of a population (see above)
# climb        density of the other cells, relative to its lowest point on the
#              way, at which a threshold stops
# climb.min    the same, relative to their peak: less does not count
# both.ways    a threshold pulled at least this far to either side of its own place
#              goes back there
# max.shift, min.step   limit of the total move and smallest single one
# max.clean.up   limit of the total move of a clean-up gate
ag.backgate <- list(
    max.rounds = 4L,
    min.events = 60L,
    lost       = 0.03,
    lost.singlets = 0.1,
    foreign    = 0.5,
    valley     = 0.6,
    edge       = 0.03,
    reach      = 3,
    climb      = 2,
    climb.min  = 0.1,
    max.shift  = 0.3,
    max.clean.up = 0.15,
    both.ways  = 0.05,
    min.step   = 0.01
)


# Large cells that show whether a singlet gate is too tight, and the cell types
# that they are compared with.  The cells that the clean-up gate in granulocytes
# takes out are the CD66b+ or CD15+ ones.
ag.singlet.landmarks <- list(
    large        = c( "CD14 Monocyte", "CD16 Monocyte", "CD14+CD16+ Monocyte" ),
    granulocytes = "Non-granulocyte",
    compare      = c( "T cell", "B cell", "NK" )
)


#' Move of a threshold found by backgating
#'
#' @title Threshold Shift
#'
#' @param axis \code{"x"} or \code{"y"}, or \code{"ratio"} for a singlet gate.
#' @param gate.param Gate parameters.
#'
#' @return \code{gate.param$threshold.shift.<axis>}, or 0.
#'
#' @keywords internal
threshold.shift <- function( axis, gate.param ) {
    v <- suppressWarnings( as.numeric( gate.param[[ paste0( "threshold.shift.", axis ) ]] ) )
    if ( length( v ) == 1L && is.finite( v ) ) v else 0
}


#' Distance of events from a threshold
#'
#' @title Threshold Distance
#'
#' @param gate.def Threshold gate definition.
#' @param boundary Boundary entries of the gate.
#' @param axis \code{"x"} or \code{"y"}.
#' @param data Event matrix.
#'
#' @return Numeric vector, positive above the threshold; a sloped threshold is
#'   taken at each event's value on the other channel.
#'
#' @keywords internal
threshold.distance <- function( gate.def, boundary, axis, data ) {
    e <- boundary[[ 1L ]]
    knots <- entry.curve( e, axis )
    at <- if ( is.null( knots ) ) e[[ paste0( "threshold.", axis ) ]]
          else curve.values( knots, data[ , condition.channel( gate.def, axis ) ] )
    data[ , axis.channel( gate.def, axis ) ] - at
}


#' Side of a threshold that a population lies on
#'
#' @title Population Side
#'
#' @param gate.def Threshold gate definition.
#' @param population Population name.
#' @param axis \code{"x"} or \code{"y"}.
#'
#' @return \code{"+"}, \code{"-"}, or \code{""} for a region on both sides.
#'
#' @keywords internal
population.side <- function( gate.def, population, axis ) {
    region <- population.regions( gate.def )[[ population ]]
    if ( identical( gate.def$gate.type, "1dsep" ) )
        return( if ( region == "above" ) "+" else "-" )
    quadrants <- region.quadrants( region )
    on <- function( side ) all( grepl( paste0( axis, side ), quadrants, fixed = TRUE ) )
    if ( on( "+" ) ) "+" else if ( on( "-" ) ) "-" else ""
}


#' Every condition that defines a population
#'
#' @title Population Conditions
#'
#' @param key Population key "gate/population".
#' @param by.name Gate definitions by name.
#'
#' @return List from the population's own gate up to the first one.  A
#'   condition has \code{gate}, \code{population}, \code{axis},
#'   \code{channel}, \code{side} and \code{stand.in} (the population is told
#'   only by a missing marker, see \code{\link{build.gating.model}}); a polygon,
#'   and a region on both sides of a threshold, is one condition with an empty
#'   \code{axis} and \code{side}.
#'
#' @keywords internal
population.conditions <- function( key, by.name ) {
    out <- list()
    while ( !is.null( key ) ) {
        p <- parse.population.key( key, names( by.name ) )
        g <- by.name[[ p[ 1L ] ]]
        if ( is.null( g ) ) break
        condition <- function( axis = "", channel = character( 0 ), side = "" )
            list( gate = p[[ 1L ]], population = p[[ 2L ]], axis = axis, channel = channel, side = side,
                  stand.in = isTRUE( g$populations[[ p[ 2L ] ]]$stand.in ) )
        axes <- if ( gate.type.of( g ) %in% ag.threshold.types ) threshold.axes( g )
        channels <- vapply( backgated.axes( g ), function( a ) axis.channel( g, a ), character( 1 ) )
        sides <- vapply( axes, function( a ) population.side( g, p[ 2L ], a ), character( 1 ) )
        out <- c( out, if ( length( axes ) && all( nzchar( sides ) ) )
            lapply( seq_along( axes ), function( k ) condition( axes[ k ], channels[[ k ]], sides[[ k ]] ) )
        else list( condition( channel = unname( channels ) ) ) )
        key <- if ( has.value( g$parent.gate ) ) population.key( g$parent.gate, g$parent.popul )
    }
    out
}


#' Smoothed density without its extreme events
#'
#' @title Trimmed Density
#'
#' @param v Numeric vector.
#'
#' @return List \code{x}, \code{grid}, \code{density}.
#'
#' @keywords internal
trimmed.density <- function( v ) {
    q <- stats::quantile( v, c( 0.001, 0.999 ), names = FALSE )
    v <- v[ v >= q[ 1L ] & v <= q[ 2L ] ]
    grid <- seq( q[ 1L ], q[ 2L ], length.out = 512L )
    d <- if ( length( v ) > 2000L ) binned.kde( v, grid, stats::sd( v ) * length( v )^( -0.2 ) )
    c( list( x = v ), if ( is.null( d ) ) kde.grid( v ) else list( grid = grid, density = d ) )
}


#' How far a population reaches past a threshold
#'
#' @title Population Reach
#'
#' @param v Distance of the population's events from the threshold, negative on
#'   the side that the gate keeps.  The events are found without the gate's
#'   marker.
#' @param settings Settings, as \code{ag.backgate}.
#'
#' @return \code{NULL} with too few events inside the gate, else a list:
#'   \code{bound} (far edge, as a distance from the threshold), \code{lost}
#'   (fraction of the population beyond the threshold) and \code{n} (events
#'   inside the gate).
#'
#' @keywords internal
population.reach <- function( v, settings = ag.backgate ) {
    v <- v[ is.finite( v ) ]
    n <- sum( v < 0 )
    if ( n < settings$min.events || max( v ) == min( v ) ) return( NULL )
    k <- trimmed.density( v )
    inside <- which( k$grid < 0 )
    if ( length( inside ) < 3L ) return( NULL )
    top <- inside[ which.max( k$density[ inside ] ) ]
    grid <- k$grid[ top:length( k$grid ) ]
    d <- k$density[ top:length( k$grid ) ]
    peak <- d[ 1L ]
    lowest <- cummin( d )
    beyond <- rev( cummax( rev( d ) ) )

    # The first minimum that the density climbs away from.
    valley <- NULL
    if ( any( d == lowest & beyond >= d / settings$valley & d <= settings$valley * peak ) ) {
        climb <- which( d > lowest / settings$valley & lowest <= settings$valley * peak )
        if ( length( climb ) ) valley <- which( d == lowest[ climb[ 1L ] ] )[ 1L ]
    }
    spread <- grid[ 1L ] - stats::quantile( k$x[ k$x <= grid[ 1L ] ], 1 - 0.6827, names = FALSE )
    thin <- which( d < settings$edge * peak | grid > grid[ 1L ] + settings$reach * spread )
    bound <- grid[ min( valley, thin, length( grid ) ) ]
    list( bound = bound, lost = mean( k$x[ k$x <= max( bound, 0 ) ] > 0 ), n = n, peak = grid[ 1L ] )
}


#' How far a threshold can move before it enters other cells
#'
#' @title Free Range of a Threshold
#'
#' @param v Distance from the threshold, in the direction of the move, of the
#'   parent's events that belong to no population asking for the move.
#' @param wanted Move asked for.
#' @param settings Settings, as \code{ag.backgate}.
#'
#' @return The move, at most \code{wanted}.
#'
#' @keywords internal
free.range <- function( v, wanted, settings = ag.backgate ) {
    v <- v[ is.finite( v ) ]
    if ( sum( v > 0 & v < wanted ) < ag.defaults$min.events || max( v ) == min( v ) ) return( wanted )
    k <- trimmed.density( v )
    way <- which( k$grid >= 0 & k$grid <= wanted )
    d <- k$density[ way ]
    stop.at <- which( d > settings$climb * cummin( d ) & d > settings$climb.min * max( k$density ) )
    if ( length( stop.at ) == 0L ) return( wanted )
    k$grid[ way[ which.min( d[ seq_len( stop.at[ 1L ] ) ] ) ] ]
}


#' Populations checked against the gates above them
#'
#' @title Check Gates Against Lower Populations
#'
#' @description
#' For every threshold and every population below the gate, the population is
#' found again without the threshold's marker, and compared with the threshold
#' (\code{\link{population.reach}}).  A population counts when a marker other
#' than the threshold's, at or below the gate, is positive on it.  Where it is,
#' or lies below, a cell type told only by a missing marker, that marker must
#' be positive on this cell type already.  Parts of a cell type, such as
#' its PD-1+ cells, do not count (\code{\link{is.part.of.type}}).
#'
#' @param gate.defs Gate definitions.
#' @param result Result of \code{\link{train.boundaries}}.
#' @param data Event matrix.
#' @param gates Names of the gates to check.
#' @param settings Settings, as \code{ag.backgate}.
#' @param tissue Tissue of each event (see \code{\link{run.gating}}).
#'
#' @return \code{NULL}, or a data frame with one row per threshold and
#'   population: \code{gate}, \code{axis}, \code{channel}, \code{population},
#'   \code{side}, \code{events}, \code{lost}, \code{bound}, \code{foreign}
#'   (most of the cells lie beyond the threshold, so they are another
#'   population with the same markers) and \code{move}, the change of the
#'   threshold that the populations ask for.
#'
#' @keywords internal
backgate.checks <- function( gate.defs, result, data, gates = NULL, settings = ag.backgate, tissue = NULL ) {
    by.name <- gates.by.name( gate.defs )
    built <- names( result$boundaries )
    # A copied gate shows nothing of its own and counts only for the gates below it.
    copied <- vapply( by.name[ built ], function( g ) identical( g$gate.type, "replicate" ), logical( 1 ) )
    above <- unlist( lapply( gate.defs, `[[`, "parent.gate" ) )
    built <- built[ !copied | built %in% above ]
    is.threshold <- function( g ) gate.type.of( by.name[[ g ]] ) %in% ag.threshold.types &&
        !is.shape.boundary( result$boundaries[[ g ]] )
    keys <- unlist( lapply( built, function( g ) population.key( g, names( population.regions( by.name[[ g ]] ) ) ) ) )
    keys <- Filter( function( key ) {
        p <- parse.population.key( key, built )
        !isTRUE( by.name[[ p[ 1L ] ]]$populations[[ p[ 2L ] ]]$subset )
    }, keys )
    conditions <- lapply( stats::setNames( nm = keys ), population.conditions, by.name = by.name )
    masks <- lapply( stats::setNames( nm = built ), function( g )
        population.masks( by.name[[ g ]], result$boundaries[[ g ]], data, tissue = tissue ) )
    distance <- list()
    for ( g in Filter( is.threshold, built ) ) for ( a in threshold.axes( by.name[[ g ]] ) )
        distance[[ g ]][[ a ]] <- threshold.distance( by.name[[ g ]], result$boundaries[[ g ]], a, data )

    # Events that meet every condition of a population but those on a channel.
    seen <- new.env( parent = emptyenv() )
    without <- function( key, channel ) {
        tag <- paste( key, channel, sep = "\r" )
        if ( !is.null( seen[[ tag ]] ) ) return( seen[[ tag ]] )
        own <- parse.population.key( key, built )[ 1L ]
        g <- by.name[[ own ]]
        keep <- if ( has.value( g$parent.gate ) ) without( population.key( g$parent.gate, g$parent.popul ), channel )
                else rep( TRUE, nrow( data ) )
        for ( x in conditions[[ key ]] )
            if ( x$gate == own && !( channel %in% x$channel ) )
                keep <- keep & if ( nzchar( x$side ) ) ( distance[[ own ]][[ x$axis ]] >= 0 ) == ( x$side == "+" )
                               else masks[[ own ]][[ x$population ]]
        keep <- keep & lives.here( g$populations[[ parse.population.key( key, built )[ 2L ] ]]$tissue, tissue )
        seen[[ tag ]] <- keep
        keep
    }

    both.sides <- function( g, axis ) all( c( "+", "-" ) %in% vapply( names( population.regions( by.name[[ g ]] ) ),
        function( p ) population.side( by.name[[ g ]], p, axis ), character( 1 ) ) )

    found <- NULL
    for ( g in intersect( names( distance ), gates %||% built ) ) for ( a in names( distance[[ g ]] ) ) {
        channel <- axis.channel( by.name[[ g ]], a )
        d <- distance[[ g ]][[ a ]]
        rows <- list()
        for ( key in keys ) {
            line <- conditions[[ key ]]
            at <- which( vapply( line, function( x ) x$gate == g, logical( 1 ) ) )
            if ( length( at ) == 0L || at[ 1L ] == 1L ) next
            here <- Filter( function( x ) x$axis == a, line[ at ] )
            if ( length( here ) == 0L ) next
            stands.in <- which( vapply( line, `[[`, logical( 1 ), "stand.in" ) )
            from <- max( 1L, stands.in[ stands.in < at[ 1L ] ] )
            shown <- any( vapply( line[ from:max( at ) ], function( x )
                x$side == "+" && x$channel != channel, logical( 1 ) ) )
            if ( !shown ) next
            up <- here[[ 1L ]]$side == "+"
            r <- population.reach( ( if ( up ) -d else d )[ which( without( key, channel ) ) ], settings )
            if ( is.null( r ) ) next
            rows[[ length( rows ) + 1L ]] <- data.frame( gate = g, axis = a, channel = channel, population = key,
                side = here[[ 1L ]]$side, events = r$n, lost = r$lost, bound = if ( up ) -r$bound else r$bound,
                foreign = r$lost >= settings$foreign, move = 0 )
        }
        if ( length( rows ) == 0L ) next
        rows <- do.call( rbind, rows )
        if ( !both.sides( g, a ) ) rows$foreign <- FALSE
        parent <- if ( has.value( by.name[[ g ]]$parent.gate ) )
                without( population.key( by.name[[ g ]]$parent.gate, by.name[[ g ]]$parent.popul ), channel )
            else rep( TRUE, nrow( data ) )
        move <- backgate.move( rows[ !rows$foreign, ], d, function( key ) without( key, channel ), parent, settings )
        if ( length( distance[[ g ]] ) == 1L && both.sides( g, a ) )
            move <- limit.move( move, d[ which( parent ) ], threshold.shift( a, by.name[[ g ]]$gate.param ), settings )
        if ( move > 0 && isTRUE( by.name[[ g ]]$gate.param$stop.at.valley ) )
            move <- min( move, max( 0, below.valley( d[ which( parent ) ], Inf ) ) )
        rows$move <- move
        found <- rbind( found, rows )
    }
    for ( g in Filter( function( g ) is.ratio.gate( by.name[[ g ]] ), intersect( built, gates %||% built ) ) ) {
        below <- Filter( function( key ) {
            line <- conditions[[ key ]]
            any( vapply( line, function( x ) x$gate == g, logical( 1 ) ) ) && any( vapply( line, function( x ) x$side == "+", logical( 1 ) ) )
        }, keys )
        channel <- axis.channel( by.name[[ g ]], "ratio" )
        name <- vapply( below, function( key ) parse.population.key( key, built )[ 2L ], character( 1 ) )
        landmarks <- below[ name %in% ag.singlet.landmarks$large ]
        # Granulocytes need no cell type of their own: CD66b may be stained without CD16.
        removed <- Filter( function( key ) parse.population.key( key, built )[ 2L ] == ag.singlet.landmarks$granulocytes &&
            any( vapply( conditions[[ key ]], function( x ) x$gate == g, logical( 1 ) ) ), keys )
        granulocytes <- stats::setNames( removed, vapply( removed, function( key )
            population.key( parse.population.key( key, built )[ 1L ], "Granulocyte" ), character( 1 ) ) )
        events <- function( key ) {
            if ( !( key %in% names( granulocytes ) ) ) return( without( key, channel ) )
            above <- by.name[[ parse.population.key( key, built )[ 1L ] ]]
            without( population.key( above$parent.gate, above$parent.popul ), channel ) & !without( granulocytes[[ key ]], channel )
        }
        found <- rbind( found, ratio.checks( by.name[[ g ]], result$boundaries[[ g ]], data, c( below, names( granulocytes ) ),
                                             events, settings, landmarks = c( landmarks, names( granulocytes ) ),
                                             compare = below[ name %in% ag.singlet.landmarks$compare ] ) )
    }
    found
}


#' Singlet gates whose lower edge can move
#'
#' @title Ratio Gate
#'
#' @param gate.def Gate definition.
#'
#' @return \code{TRUE} for a singlet gate that keeps a band of ratios of height
#'   to area.
#'
#' @keywords internal
is.ratio.gate <- function( gate.def )
    identical( gate.def$gate.type, "singlets" ) && identical( gate.def$algorithm, "singlets_mixture" )


#' Axes of a gate that backgating can move
#'
#' @title Backgated Axes
#'
#' @param gate.def Gate definition.
#'
#' @return Character vector of \code{"x"}, \code{"y"} and \code{"ratio"}.
#'
#' @keywords internal
backgated.axes <- function( gate.def ) {
    if ( is.ratio.gate( gate.def ) ) "ratio"
    else if ( gate.type.of( gate.def ) %in% ag.threshold.types ) threshold.axes( gate.def )
    else character( 0 )
}


#' Check the lower edge of a singlet gate with the populations below it
#'
#' @title Check a Singlet Gate
#'
#' @param gate.def,boundary Singlet gate definition and its boundary entries.
#' @param data Event matrix.
#' @param keys Keys of the populations below the gate that are positive for a
#'   marker.
#' @param events Function of a key: the events of that population, found
#'   without the singlet gate.
#' @param settings Settings, as \code{ag.backgate}.
#' @param landmarks Keys of large cells that are compared with \code{compare}
#'   directly, by the stricter \code{settings$lost}.
#' @param compare Keys of the lymphocytes.
#'
#' @return Rows as in \code{\link{backgate.checks}}, with axis \code{"ratio"} and
#'   \code{move} in log10 units, at most 0; \code{NULL} when no population is
#'   large enough.
#'
#' @keywords internal
ratio.checks <- function( gate.def, boundary, data, keys, events, settings = ag.backgate,
                          landmarks = character( 0 ), compare = character( 0 ) ) {
    corner <- boundary[[ 1L ]]$boundary[ 2L, ]
    area <- data[ , gate.def$gate.marker.x ]
    height <- data[ , gate.def$gate.marker.y ]
    below <- rep( NA_real_, length( area ) )
    ok <- which( area > 0 & height > 0 )
    below[ ok ] <- log10( corner[[ 2L ]] / corner[[ 1L ]] ) - log10( height[ ok ] / area[ ok ] )
    rows <- list()
    for ( key in keys ) {
        r <- population.reach( below[ which( events( key ) ) ], settings )
        if ( is.null( r ) ) next
        rows[[ key ]] <- data.frame( gate = gate.def$gate.name, axis = "ratio", channel = axis.channel( gate.def, "ratio" ),
            population = key, side = "+", events = r$n, lost = r$lost,
            bound = -min( r$bound, r$peak + log10( ag.defaults$singlet.ratio.step ) ), foreign = FALSE, move = 0 )
    }
    if ( length( rows ) == 0L ) return( NULL )
    rows <- do.call( rbind, unname( rows ) )
    more <- rows$lost - stats::median( rows$lost ) >= settings$lost.singlets
    lymphocytes <- rows$lost[ rows$population %in% compare ]
    if ( length( lymphocytes ) )
        more <- more | rows$population %in% landmarks & rows$lost - stats::median( lymphocytes ) >= settings$lost
    if ( any( more ) ) rows$move <- min( 0, rows$bound[ more ] )
    rows
}


#' Limit a move between two populations told apart by one marker
#'
#' @title Limit Backgating Move
#'
#' @description
#' Where a single marker divides two named populations (alpha-beta and
#' gamma-delta T cells by TCRgd), no other marker shows which of them the cells
#' beyond the threshold belong to.  The threshold may then take at most the
#' fraction \code{settings$foreign} of the cells beyond the place its algorithm
#' found.
#'
#' @param move Move asked for (\code{\link{backgate.move}}).
#' @param distance Distance of the parent's events from the present threshold.
#' @param shift Move the present threshold already carries.
#' @param settings Settings, as \code{ag.backgate}.
#'
#' @return The move, or the largest one allowed in its direction.
#'
#' @keywords internal
limit.move <- function( move, distance, shift, settings = ag.backgate ) {
    if ( move == 0 ) return( 0 )
    way <- sign( move )
    beyond <- way * ( distance + shift )
    beyond <- beyond[ beyond >= 0 ]
    if ( length( beyond ) == 0L ) return( move )
    room <- stats::quantile( beyond, settings$foreign, names = FALSE ) - way * shift
    way * max( 0, min( abs( move ), room ) )
}


#' Move of one threshold that suits the populations below it
#'
#' @title Backgating Move
#'
#' @param rows Rows of one threshold (\code{\link{backgate.checks}}).
#' @param distance Distance of every event from the threshold.
#' @param events Function: population key -> logical vector of its events,
#'   found without the threshold's marker.
#' @param parent Logical vector of the parent's events, found the same way.
#' @param settings Settings, as \code{ag.backgate}.
#'
#' @return Change of the threshold; 0 when it cuts into no population.
#'
#' @keywords internal
backgate.move <- function( rows, distance, events, parent, settings = ag.backgate ) {
    if ( nrow( rows ) == 0L || max( rows$lost ) < settings$lost ) return( 0 )
    up <- rows$side == "+"
    lo <- max( -Inf, rows$bound[ !up ] )
    hi <- min( Inf, rows$bound[ up ] )
    if ( lo <= hi ) move <- min( max( 0, lo ), hi ) else {
        own <- lapply( seq_len( nrow( rows ) ), function( j ) {
            d <- distance[ which( events( rows$population[ j ] ) ) ]
            if ( up[ j ] ) d[ d >= rows$bound[ j ] ] else d[ d <= rows$bound[ j ] ]
        } )
        at <- seq( hi, lo, length.out = 41L )
        lost <- vapply( at, function( t ) mean( vapply( seq_along( own ), function( j )
            if ( up[ j ] ) mean( own[[ j ]] < t ) else mean( own[[ j ]] > t ), numeric( 1 ) ) ), numeric( 1 ) )
        move <- at[ which.min( lost ) ]
    }
    if ( move == 0 ) return( 0 )
    others <- parent
    for ( key in rows$population[ up == ( move < 0 ) ] ) others <- others & !events( key )
    sign( move ) * free.range( sign( move ) * distance[ which( others ) ], abs( move ), settings )
}


#' Train a gating model and correct its gates by backgating
#'
#' @title Backgate
#'
#' @description
#' Trains the gates, looks at every population on the markers of the gates
#' above it, and moves the thresholds that cut into the populations below them.
#' The gates are then trained again and checked again, until nothing moves or
#' \code{max.rounds} is reached.  The method is described at the top of
#' \code{backgating.R}.
#'
#' Gates drawn by hand, thresholds set by hand, replicated gates and the
#' thresholds that a marker rule settles are not moved.  The moves are kept in the gate definitions
#' (\code{gate.param$threshold.shift.x} and \code{.y}, display scale) and are
#' added to the calculated threshold whenever the gate is calculated.  Earlier
#' moves of the gates in \code{gates} are discarded first.
#'
#' The ellipse of a small population (\code{\link{add.bright.outline}}) and the diagonal
#' gate of transitional B cells (\code{\link{add.transitional.outline}}) are drawn
#' after the last round and move no threshold.
#'
#' Models from \code{\link{build.gating.model}} have
#' \code{metadata$backgating = TRUE}, and \code{\link{define.gates}} then trains
#' them with this function; set it to \code{FALSE} to train without.
#'
#' @param model Gating model.
#' @param data Event matrix on the display scale.
#' @param transforms Named list channel -> transform parameters.
#' @param done Named list of stored boundaries: gates that are applied as they
#'   are.
#' @param borrow.below See \code{\link{train.boundaries}}.
#' @param max.rounds Largest number of rounds.
#' @param tissue,sample Tissue and sample of each event (see \code{\link{run.gating}}).
#'
#' @return List: \code{model} with the moves in its gate definitions,
#'   \code{result} as from \code{\link{train.boundaries}}, \code{moves} and
#'   \code{checks}.  \code{moves} has one row per moved threshold: \code{gate},
#'   \code{channel}, \code{move}, the \code{population} that had lost most,
#'   and the fractions \code{lost.before} and \code{lost.after}.
#'   \code{checks} has the last check of every threshold and population.
#'
#' @seealso \code{\link{define.gates}}, \code{\link{build.gating.model}}
#'
#' @export
backgate <- function( model, data, transforms = model$transforms, done = NULL, borrow.below = 0L,
                      max.rounds = ag.backgate$max.rounds, tissue = NULL, sample = NULL ) {
    settings <- ag.backgate
    defs <- choose.lead.markers( model$gate.definitions, data, transforms, done, tissue )$gate.defs
    naive <- vapply( Filter( has.naive.cut, defs ), function( g ) g$gate.name, character( 1 ) )
    passed.down <- function( g, axis ) axis.algorithm( g, axis ) == "replicate" &&
        ( isTRUE( g$gate.param[[ paste0( "replicate.", axis ) ]]$gate %in% naive ) ||
          is.list( g$gate.param[[ paste0( "replicate.", axis ) ]]$otherwise ) ||
          identical( g$gate.param[[ paste0( "replicate.", axis ) ]]$algorithm, "upper_edge" ) )
    movable <- function( g, axis ) if ( axis == "ratio" ) !( g$gate.name %in% names( done ) ) && !has.value( g$replicate.of ) else
        !( g$gate.name %in% names( done ) ) &&
        gate.type.of( g ) %in% ag.threshold.types && !identical( g$gate.type, "replicate" ) &&
        !has.value( g$replicate.of ) && !identical( g$algorithm, "imported" ) &&
        !has.value( g$gate.param[[ paste0( "fixed.threshold.", axis ) ]] ) &&
        !( any( c( "separate", "naive" ) %in% c( g$gate.param[[ paste0( "mixture.cut.", axis ) ]], if ( axis == "x" ) g$gate.param$mixture.cut ) ) ) &&
        !passed.down( g, axis ) &&
        !is.matrix( g$gate.param[[ paste0( "fixed.curve.", axis ) ]] ) && !isTRUE( g$gate.param$clean.up ) &&
        !isTRUE( g$gate.param[[ paste0( "settled.", axis ) ]] )
    names( defs ) <- vapply( defs, function( g ) g$gate.name, character( 1 ) )
    for ( g in setdiff( names( defs ), names( done ) ) )
        defs[[ g ]]$gate.param[ c( "threshold.shift.x", "threshold.shift.y", "threshold.shift.ratio" ) ] <- NULL

    # An ellipse can hold fewer than a hundred cells, too few to place the gates
    # above it, so it is drawn when all thresholds are final.
    # The diagonal gate of transitional B cells follows the final naive B cells.
    late <- lapply( defs, function( g ) g$gate.param$outline )
    late <- late[ vapply( late, function( o ) isTRUE( o %in% ag.late.outlines ), logical( 1 ) ) ]
    for ( g in names( late ) ) defs[[ g ]]$gate.param$outline <- NULL

    fit <- function() train.boundaries( unname( defs ), data, done = done, transforms = transforms,
                                        borrow.below = borrow.below, tissue = tissue,
                                        tail.fraction = model$application$tail.fraction, sample = sample )
    result <- fit()
    moves <- first <- checks <- NULL
    returned <- character( 0 )
    clean.up <- function( g ) all( names( population.regions( g ) ) %in% ag.clean.up )
    free <- names( Filter( function( g ) any( vapply( backgated.axes( g ), movable, logical( 1 ), g = g ) ), defs ) )
    for ( round in seq_len( max.rounds + 1L ) ) {
        checks <- backgate.checks( unname( defs ), result, data, gates = free, settings = settings, tissue = tissue )
        if ( is.null( checks ) ) break
        first <- rbind( first, checks[ !checks$foreign, ] )
        first <- first[ !duplicated( first[ c( "gate", "axis", "population" ) ] ), ]
        if ( round > max.rounds ) break
        moved <- FALSE
        for ( i in which( !duplicated( checks[ c( "gate", "axis" ) ] ) & checks$move != 0 ) ) {
            g <- checks$gate[ i ]
            axis <- checks$axis[ i ]
            if ( !movable( defs[[ g ]], axis ) || paste( g, axis ) %in% returned ) next
            old <- threshold.shift( axis, defs[[ g ]]$gate.param )
            limit <- if ( clean.up( defs[[ g ]] ) ) settings$max.clean.up else settings$max.shift
            new <- max( -limit, min( limit, old + checks$move[ i ] ) )
            if ( isTRUE( defs[[ g ]]$gate.param[[ paste0( "never.raised.", axis ) ]] ) ) new <- min( new, 0 )
            if ( abs( new ) >= settings$max.shift ||
                 old * new < 0 && min( abs( old ), abs( new ) ) >= settings$both.ways ) {
                returned <- c( returned, paste( g, axis ) )
                new <- 0
            }
            if ( abs( new - old ) < settings$min.step ) next
            defs[[ g ]]$gate.param[[ paste0( "threshold.shift.", axis ) ]] <- new
            moved <- TRUE
        }
        if ( !moved ) break
        result <- fit()
    }
    for ( g in names( late ) ) defs[[ g ]]$gate.param$outline <- late[[ g ]]
    if ( length( late ) ) result <- fit()
    report.tissue.cuts( Filter( function( g ) !( g$gate.name %in% names( done ) ), unname( defs ) ), result$boundaries )

    for ( g in free ) for ( axis in backgated.axes( defs[[ g ]] ) ) {
        shift <- threshold.shift( axis, defs[[ g ]]$gate.param )
        if ( shift == 0 ) next
        own <- function( table ) table[ table$gate == g & table$axis == axis & !table$foreign, , drop = FALSE ]
        before <- own( first )
        worst <- before[ which.max( before$lost ), ]
        after <- own( checks )
        after <- after$lost[ match( worst$population, after$population ) ] %||% NA_real_
        moves <- rbind( moves, data.frame( gate = g, channel = axis.channel( defs[[ g ]], axis ), move = shift,
            population = worst$population, lost.before = worst$lost, lost.after = after ) )
        note <- sprintf( "%s %s moved by %+.2f: it had cut off %.0f%% of %s",
                         if ( axis == "ratio" ) "lower edge (log10 of height to area) on" else "threshold on", axis.channel( defs[[ g ]], axis ),
                         shift, 100 * worst$lost, parse.population.key( worst$population, names( defs ) )[ 2L ] )
        st <- result$status[[ g ]]
        if ( !is.null( st ) )
            result$status[[ g ]]$message <- paste( c( if ( nzchar( st$message ) ) st$message, note ), collapse = "; " )
    }
    model$gate.definitions <- unname( defs )
    list( model = model, result = result, moves = moves, checks = checks )
}


#' Message on the thresholds moved by backgating
#'
#' @title Report Moved Thresholds
#'
#' @param moves Data frame \code{moves} from \code{\link{backgate}}.
#'
#' @return \code{moves}, invisibly.
#'
#' @keywords internal
report.moves <- function( moves ) {
    if ( NROW( moves ) )
        message( sprintf( "%d threshold(s) moved because they cut into a population below:\n%s", nrow( moves ),
            paste( sprintf( "  %s, %s by %+.2f (%s: %.0f%% lost before, %.0f%% after)", moves$gate, moves$channel, moves$move,
                            sub( "^.*/", "", moves$population ), 100 * moves$lost.before, 100 * moves$lost.after ), collapse = "\n" ) ) )
    invisible( moves )
}
