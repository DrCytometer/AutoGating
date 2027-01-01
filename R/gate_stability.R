# gate_stability.R
#
# How far each gate moves when it is trained on other donors.
#
# The training donors are split into two halves several times, and every
# gate is calculated on each half. The two versions of a gate are applied to
# the same events and compared by the cells they select, so no reference
# gating is needed.
#
# Gates are compared one at a time: both halves use the parent populations of
# the trained model, so a gate is not marked down for the gates above it.
# A threshold is compared on the events it is calculated on (the parent
# population, or the reference population of a replicated threshold), and a
# threshold shared by several gates is listed once.  A threshold that training
# took from the populations above is calculated on them again in each half.
#
# Overlap of two versions of a threshold: the F-measure between the cells
# they put above it and between the cells they put below it, whichever is
# lower (1 = the same cells, 0 = no cell in common). The lower of the two
# sides is used because a threshold in the tail of a distribution changes few
# cells of its parent however far it moves. Polygon gates are compared by
# their populations, again taking the lowest.


#' Overlap of two selections of the same events
#'
#' @title Mask Overlap
#'
#' @param a,b Logical vectors over the same events.
#'
#' @return F-measure, 1 when both are empty.
#'
#' @keywords internal
mask.overlap <- function( a, b ) {
    n <- sum( a ) + sum( b )
    if ( n == 0L ) 1 else 2 * sum( a & b ) / n
}


#' Splits of donors into two halves
#'
#' @title Donor Halves
#'
#' @param donors Donor names.
#' @param n.splits Largest number of splits.
#' @param seed Seed of the draw when there are more possible splits.
#'
#' @return List of logical vectors over \code{donors}, \code{TRUE} for the
#'   first half; no two describe the same split.
#'
#' @keywords internal
donor.halves <- function( donors, n.splits = 10L, seed = 0L ) {
    n <- length( donors )
    if ( n < 2L || n.splits < 1L ) return( list() )
    half <- n %/% 2L
    even <- n == 2L * half
    n.possible <- choose( n, half ) / ( if ( even ) 2 else 1 )
    if ( n.possible <= 1000 ) {
        sets <- utils::combn( n, half, simplify = FALSE )
        if ( even ) sets <- sets[ vapply( sets, function( s ) 1L %in% s, logical( 1 ) ) ]
        if ( length( sets ) > n.splits )
            sets <- sets[ sort( seeded.call( seed, function() sample.int( length( sets ), n.splits ) ) ) ]
    } else sets <- seeded.call( seed, function() {
        drawn <- list()
        while ( length( drawn ) < n.splits ) {
            s <- sort( sample.int( n, half ) )
            if ( even && !( 1L %in% s ) ) s <- setdiff( seq_len( n ), s )
            drawn <- unique( c( drawn, list( s ) ) )
        }
        drawn
    } )
    lapply( sets, function( s ) seq_len( n ) %in% s )
}


#' Parts of a gate that are calculated from events
#'
#' @title Calculated Parts
#'
#' @param gate.def Gate definition.
#'
#' @return Named list: \code{x} and \code{y} for the axes of a threshold
#'   gate, \code{shape} for a polygon gate, each with \code{algorithm} and
#'   \code{population} (key of the reference population its threshold is
#'   calculated on, \code{NULL} for the gate's parent). Thresholds set by
#'   hand or copied from another gate, imported shapes and replicate gates
#'   are left out.
#'
#' @keywords internal
calculated.parts <- function( gate.def ) {
    type <- gate.type.of( gate.def )
    if ( type == "replicate" || identical( gate.def$algorithm, "imported" ) )
        return( list() )
    if ( !( type %in% ag.threshold.types ) )
        return( list( shape = list( algorithm = gate.def$algorithm %||% type ) ) )
    sources <- replicate.sources( gate.def )
    out <- list()
    for ( axis in threshold.axes( gate.def ) ) {
        gp <- gate.def$gate.param
        if ( has.value( gp[[ paste0( "fixed.threshold.", axis ) ]] ) ||
             is.matrix( gp[[ paste0( "fixed.curve.", axis ) ]] ) )
            next
        if ( axis %in% names( sources ) ) {
            src <- sources[[ axis ]]
            if ( is.null( src ) || has.value( src$gate ) ) next
            out[[ axis ]] <- list( algorithm = src$algorithm %||% "tail", population = src$population )
        } else out[[ axis ]] <- list( algorithm = axis.algorithm( gate.def, axis ) )
    }
    out
}


#' Cells above one threshold of a gate
#'
#' @title Above Threshold
#'
#' @param gate.def Gate definition.
#' @param boundary Boundary entries.
#' @param axis \code{"x"} or \code{"y"}.
#' @param data Event matrix.
#'
#' @return Logical vector over the rows of \code{data}, or \code{NULL}.
#'
#' @keywords internal
above.threshold <- function( gate.def, boundary, axis, data ) {
    region <- if ( identical( gate.def$gate.type, "1dsep" ) ) "above" else
        c( x = "x+y-|x+y+", y = "x-y+|x+y+" )[[ axis ]]
    entry <- boundary[[ 1L ]]
    entry$region <- region
    gate.def$populations <- list( above = list( region = region ) )
    population.masks( gate.def, list( above = entry ), data )$above
}


#' Definitions with the thresholds borrowed in training
#'
#' @title Borrowed Definitions
#'
#' @param gate.defs List of gate definitions.
#' @param gate.status Status of each gate in the training summary.
#'
#' @return The definitions, with the tail thresholds that training calculated
#'   on a larger population (\code{\link{borrow.thresholds}}) set to that
#'   population.
#'
#' @keywords internal
borrowed.definitions <- function( gate.defs, gate.status ) {
    by.name <- gates.by.name( gate.defs )
    lapply( gate.defs, function( g ) {
        b <- gate.status[[ g$gate.name ]]$borrowed
        if ( is.null( b$population ) ) return( g )
        threshold.on.population( effective.gate.def( g, by.name ), unlist( b$axes ), b$population )
    } )
}


#' Stability of the gates between donors
#'
#' @title Gate Stability
#'
#' @description
#' Splits the training donors into two halves up to \code{n.splits} times,
#' calculates every gate on each half, and compares the cells that the two
#' versions select among the events the gate is calculated on (see the header
#' of \code{gate_stability.R}).  Donors come from the \code{donor}
#' column of the experiment file; without it every sample counts as a donor,
#' which makes gates look more stable than they are when donors gave several
#' samples.
#'
#' Thresholds that are set by hand or copied from another gate are not
#' listed: a copied threshold is as stable as its source.
#'
#' High overlap shows that a gate does not depend on which donors it was
#' trained on.  It does not show that the threshold is in the right place, nor
#' that it holds for batches missing from the training samples.
#'
#' @param model Gating model with trained boundaries.
#' @param ts Training set (\code{\link{training.set}}).
#' @param n.splits Largest number of splits (six donors have 10).
#' @param min.overlap Gates with a lower overlap in any split are flagged.
#' @param max.events Largest number of events of a population a gate is
#'   calculated and compared on (a seeded subsample).
#'
#' @return \code{data.frame} with one row per distinct calculated threshold or
#'   polygon gate, least stable first: gate (the first one using it), n.gates
#'   (gates sharing the threshold, listed in the attribute \code{"gates"}, one
#'   character vector per row), axis (\code{"x"}, \code{"y"} or
#'   \code{"shape"}), channel, algorithm, calculated.on (population), n.events,
#'   n.splits (splits in which both halves could be calculated), overlap
#'   (median over the splits), overlap.worst, and flag (\code{"unstable"},
#'   \code{"too few events"} when a half could not be calculated, or
#'   \code{NA}).  No rows when there are fewer than two donors.
#'
#' @seealso \code{\link{define.gates}}, \code{\link{training.set}}
#'
#' @export
gate.stability <- function( model, ts, n.splits = 10L, min.overlap = 0.5, max.events = 50000L ) {
    gate.defs <- borrowed.definitions( ordered.gate.defs( model$gate.definitions ),
                                       model$training.summary$gate_status )
    by.name <- gates.by.name( gate.defs )
    donors <- unique( ts$donor )
    halves <- donor.halves( donors, n.splits, ts$seed )
    out <- data.frame( gate = character( 0 ), n.gates = integer( 0 ),
                       axis = character( 0 ), channel = character( 0 ),
                       algorithm = character( 0 ), calculated.on = character( 0 ),
                       n.events = integer( 0 ), n.splits = integer( 0 ), overlap = numeric( 0 ),
                       overlap.worst = numeric( 0 ), flag = character( 0 ), stringsAsFactors = FALSE )
    if ( length( halves ) == 0L ) return( out )

    trained <- run.gating( gate.defs, ts$data, reference = model$trained.boundaries,
                           transforms = model$transforms, tissue = ts$tissue,
                           tail.fraction = model$application$tail.fraction )
    axis.limits <- lapply( model$transforms, function( p ) c( 0, 1 ) )
    capped <- function( rows ) if ( length( rows ) <= max.events ) rows else
        sort( rows[ seeded.call( ts$seed, function() sample.int( length( rows ), max.events ) ) ] )

    parents <- lapply( trained$parent.events, capped )
    parts <- lapply( by.name, calculated.parts )
    from.above <- names( Filter( function( s ) length( s$from.above ) > 0L, model$training.summary$gate_status ) )
    from.above <- intersect( from.above, names( by.name ) )
    above <- lapply( by.name[ from.above ], function( g ) vapply( anchor.line( g, by.name ),
        function( p ) population.key( p[ 1L ], p[ 2L ] ), character( 1 ) ) )
    references <- unique( c( unlist( lapply( parts, lapply, `[[`, "population" ) ), unlist( above ) ) )
    reference.events <- list()
    for ( key in references ) {
        k <- parse.population.key( key, by.name )
        reference.events[[ k[ 1L ] ]][[ k[ 2L ] ]] <-
            capped( trained$events[[ k[ 1L ] ]][[ k[ 2L ] ]] %||% integer( 0 ) )
    }

    # Gates whose thresholds all come from reference populations have the same
    # boundary when their settings are the same: they are calculated once.
    same.as <- stats::setNames( names( parts ), names( parts ) )
    on.reference <- vapply( names( parts ), function( name ) !( name %in% from.above ) && length( parts[[ name ]] ) > 0L &&
        length( parts[[ name ]] ) == length( threshold.axes( by.name[[ name ]] ) ) &&
        all( vapply( parts[[ name ]], function( p ) has.value( p$population ), logical( 1 ) ) ), logical( 1 ) )
    settings <- vapply( names( parts )[ on.reference ], function( name ) paste( deparse(
        by.name[[ name ]][ c( "gate.type", "gate.marker.x", "gate.marker.y", "algorithm", "gate.param" ) ] ),
        collapse = "" ), character( 1 ) )
    same.as[ on.reference ] <- names( settings )[ match( settings, settings ) ]

    # Rows of the events a threshold or polygon is calculated on.
    rows.of <- function( name, part ) {
        population <- parts[[ name ]][[ part ]]$population
        if ( is.null( population ) ) return( parents[[ name ]] )
        k <- parse.population.key( population, by.name )
        reference.events[[ k[ 1L ] ]][[ k[ 2L ] ]]
    }

    # Boundaries of every gate calculated on the donors in `use`.
    calculate <- function( use ) {
        in.half <- ts$donor %in% use
        result <- list( boundaries = list(),
                        events = lapply( reference.events, lapply, function( i ) i[ in.half[ i ] ] ) )
        ctx <- gate.context( axis.limits, model$transforms, model$application$tail.fraction, ts$sample )
        for ( g in gate.defs ) {
            name <- g$gate.name
            if ( is.null( parents[[ name ]] ) ) next
            if ( !( same.as[[ name ]] %in% c( name, NA ) ) ) {
                result$boundaries[[ name ]] <- result$boundaries[[ same.as[[ name ]] ]]
                next
            }
            rows <- parents[[ name ]]
            rows <- rows[ in.half[ rows ] ]
            result$boundaries[[ name ]] <- tryCatch( {
                eff <- effective.gate.def( g, by.name )
                if ( name %in% from.above ) eff <- thresholds.from.above( eff, ts$data, result, by.name, ctx )$gate.def
                eff <- resolve.replicates( eff, ts$data, result, by.name, ctx )$gate.def
                if ( is.null( eff ) ) list() else
                    calculate.gate( ts$data[ rows, , drop = FALSE ], eff, ctx, trained = result$boundaries )
            }, error = function( e ) list() )
        }
        result$boundaries
    }

    halved <- lapply( halves, function( h ) list( calculate( donors[ h ] ), calculate( donors[ !h ] ) ) )

    overlap.of <- function( name, part ) {
        gate.def <- by.name[[ name ]]
        data <- ts$data[ rows.of( name, part ), , drop = FALSE ]
        unlist( lapply( halved, function( h ) {
            a <- h[[ 1L ]][[ name ]]
            b <- h[[ 2L ]][[ name ]]
            if ( length( a ) == 0L || length( b ) == 0L ) return( NULL )
            if ( part == "shape" ) {
                ma <- population.masks( gate.def, a, data, axis.limits )
                mb <- population.masks( gate.def, b, data, axis.limits )
                return( min( mapply( mask.overlap, ma, mb[ names( ma ) ] ) ) )
            }
            ma <- above.threshold( gate.def, a, part, data )
            mb <- above.threshold( gate.def, b, part, data )
            min( mask.overlap( ma, mb ), mask.overlap( !ma, !mb ) )
        } ) )
    }

    # Thresholds that agree on every half of the donors are one threshold.
    found <- list()
    for ( name in names( parts ) ) for ( part in names( parts[[ name ]] ) ) {
        if ( is.null( parents[[ name ]] ) ) next
        g <- by.name[[ name ]]
        on <- parts[[ name ]][[ part ]]$population %||% ( if ( has.value( g$parent.gate ) )
            population.key( g$parent.gate, g$parent.popul ) else "all events" )
        values <- unlist( lapply( halved, lapply, function( b ) {
            entry <- if ( length( b[[ name ]] ) ) b[[ name ]][[ 1L ]]
            c( entry[[ paste0( "threshold.", part ) ]], entry[[ paste0( "curve.", part ) ]] )
        } ) )
        key <- if ( part == "shape" ) name else
            paste( c( axis.channel( g, part ), on, sprintf( "%.10g", values ) ), collapse = "\r" )
        if ( is.null( found[[ key ]] ) )
            found[[ key ]] <- list( name = name, part = part, on = on, gates = name )
        else found[[ key ]]$gates <- c( found[[ key ]]$gates, name )
    }
    if ( length( found ) == 0L ) return( out )

    rows <- lapply( unname( found ), function( f ) {
        g <- by.name[[ f$name ]]
        p <- parts[[ f$name ]][[ f$part ]]
        overlap <- overlap.of( f$name, f$part )
        worst <- if ( length( overlap ) ) min( overlap ) else NA_real_
        n <- if ( is.null( p$population ) ) length( trained$parent.events[[ f$name ]] ) else {
            k <- parse.population.key( p$population, by.name )
            length( trained$events[[ k[ 1L ] ]][[ k[ 2L ] ]] )
        }
        data.frame(
            gate = f$name, n.gates = length( unique( f$gates ) ), axis = f$part,
            channel = if ( f$part == "shape" ) paste( gate.channels( g ), collapse = " / " ) else
                axis.channel( g, f$part ),
            algorithm = p$algorithm, calculated.on = f$on, n.events = n, n.splits = length( overlap ),
            overlap = if ( length( overlap ) ) stats::median( overlap ) else NA_real_, overlap.worst = worst,
            flag = if ( length( overlap ) < length( halves ) ) "too few events" else
                if ( worst < min.overlap ) "unstable" else NA_character_,
            stringsAsFactors = FALSE )
    } )
    out <- do.call( rbind, rows )
    first <- order( out$overlap.worst, na.last = FALSE )
    out <- out[ first, , drop = FALSE ]
    rownames( out ) <- NULL
    attr( out, "gates" ) <- lapply( unname( found )[ first ], function( f ) unique( f$gates ) )
    out
}
