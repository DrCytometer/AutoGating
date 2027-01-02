# gate_application.R
#
# Applies gates to events and runs a gate hierarchy on one event matrix
# (one sample, or pooled training events), as Honeychrome Automated Gating
# does.
#
# A gating result is a list:
#   boundaries     gate -> population -> boundary entry, as applied, with
#                  n.events and fraction of the parent
#   events         gate -> population -> integer row indices of the data
#   parent.events  gate -> integer row indices the gate was applied to
#   tissue         tissues of the events, where known
#   status         gate -> list(source, drift, flag, message); source is
#                  "trained", "fixed", "recalculated" or "reference"; flag
#                  is NA, "drift", "failed", "skipped" or "not trained";
#                  and, for a calculated gate, tail.axes, the axes whose
#                  threshold depends on the tail fraction
#
# Populations are stored as row indices rather than full-length logical
# masks, to keep memory proportional to population sizes.
#
# Application modes: "fixed" applies the stored boundary; "recalculate"
# calculates the gate on the sample, keeps the stored boundary as a
# reference, and flags (or, with drift.action = "reference", replaces)
# results that move further than drift.limit (transformed units: the
# largest threshold shift, or the centroid distance of a polygon).


#' Points inside a polygon
#'
#' @title Points in Polygon
#'
#' @description
#' Even-odd ray casting; points exactly on an edge may fall either side.
#'
#' @param x,y Point coordinates.
#' @param poly Polygon vertices (n x 2 matrix, closed or open).
#'
#' @return Logical vector.
#'
#' @keywords internal
inside.polygon <- function( x, y, poly ) {
    px <- poly[ , 1 ]
    py <- poly[ , 2 ]
    n <- length( px )
    inside <- logical( length( x ) )
    j <- n
    for ( i in seq_len( n ) ) {
        yi <- py[ i ]; yj <- py[ j ]
        if ( yi != yj ) {
            crosses <- ( yi > y ) != ( yj > y )
            if ( any( crosses ) ) {
                xc <- ( px[ j ] - px[ i ] ) * ( y[ crosses ] - yi ) / ( yj - yi ) + px[ i ]
                hit <- x[ crosses ] < xc
                inside[ crosses ][ hit ] <- !inside[ crosses ][ hit ]
            }
        }
        j <- i
    }
    inside
}


#' Values moved just inside display limits
#'
#' @title Edge Clamp
#'
#' @param values Numeric vector.
#' @param limits \code{c(lo, hi)} or \code{NULL}.
#'
#' @return Values clamped to \code{(lo, hi)}, where the plots draw them.
#'
#' @keywords internal
edge.clamped <- function( values, limits ) {
    if ( length( limits ) < 2L ) return( values )
    lo <- limits[ 1 ]
    hi <- limits[ 2 ]
    if ( !( hi > lo ) ) return( values )
    eps <- 1e-6 * ( hi - lo )
    pmin( pmax( values, lo + eps ), hi - eps )
}


#' Population masks of one gate
#'
#' @title Population Masks
#'
#' @description
#' Threshold gates are open-ended (\code{x >= t} is the positive side; a
#' sloped threshold \code{t} is taken at each event's value on the other
#' channel);
#' polygons and ranges contain the events inside them, with events beyond
#' the display limits tested on the axis edge; a free-gate population with
#' region "outside" holds the other events (all of them when the polygon is
#' empty).
#'
#' @param gate.def Effective gate definition.
#' @param boundary Named list of boundary entries.
#' @param data Event matrix (columns named by channel).
#' @param axis.limits Named list of display limits, or \code{NULL}.
#' @param tissue Tissues of the events, one value for all or one per event
#'   (\code{\link{sample.tissue}}).  Where a population has an outline for a
#'   tissue (\code{\link{add.tissue.outlines}}), it replaces the thresholds for
#'   the events of that tissue; so does the one outline for all tissues that a
#'   bright population can have (\code{\link{add.bright.outline}}), and the
#'   diagonal gate of transitional B cells (\code{\link{add.transitional.outline}}).
#'   The macrophage gate can have other channels and thresholds in a tissue
#'   (\code{\link{add.tissue.cuts}}).
#'
#' @return Named list population -> logical vector over the rows of
#'   \code{data}; empty when a channel is missing or the boundary is empty.
#'
#' @export
population.masks <- function( gate.def, boundary, data, axis.limits = NULL, tissue = NULL ) {
    if ( length( boundary ) == 0L ) return( list() )
    chans <- gate.channels( gate.def )
    if ( !all( chans %in% colnames( data ) ) ) return( list() )
    if ( is.shape.boundary( boundary ) )
        return( shape.masks( boundary, data, axis.limits ) )
    n <- nrow( data )
    gate.type <- gate.type.of( gate.def )
    regions <- population.regions( gate.def, boundary )
    masks <- list()

    if ( gate.type %in% ag.threshold.types ) {
        first <- boundary[[ 1L ]]
        tx <- first$threshold.x
        if ( !has.value( tx ) ) return( list() )
        curve.x <- entry.curve( first, "x" )
        curve.y <- entry.curve( first, "y" )
        x <- data[ , chans[ 1 ] ]
        if ( !is.null( curve.x ) ) {
            cond.x <- gate.def$gate.marker.y
            if ( !has.value( cond.x ) || !( cond.x %in% colnames( data ) ) ) return( list() )
            above.x <- x >= curve.values( curve.x, data[ , cond.x ] )
        } else above.x <- x >= tx
        if ( gate.type == "1dsep" ) {
            for ( p in names( boundary ) ) {
                r <- if ( p %in% names( regions ) ) regions[[ p ]] else "above"
                masks[[ p ]] <- if ( r == "above" ) above.x else !above.x
            }
            return( masks )
        }
        ty <- first$threshold.y
        if ( !has.value( ty ) || length( chans ) < 2L ) return( list() )
        above.y <- data[ , chans[ 2 ] ] >= ( if ( is.null( curve.y ) ) ty else curve.values( curve.y, x ) )
        for ( p in names( boundary ) ) {
            r <- if ( p %in% names( regions ) ) regions[[ p ]] else "x+y+"
            masks[[ p ]] <- quadrant.mask( r, above.x, above.y )
        }
        masks <- outline.masks( masks, boundary, x, data[ , chans[ 2 ] ], tissue )
        for ( cut in first$tissue.cuts ) {
            rows <- which( rep_len( tissue %||% "", n ) == cut$tissue )
            local <- gate.in.tissue( gate.def, boundary, cut$tissue )
            if ( length( rows ) == 0L || !all( gate.channels( local$gate.def ) %in% colnames( data ) ) ) next
            own <- population.masks( local$gate.def, local$boundary, data[ rows, , drop = FALSE ], axis.limits )
            for ( p in names( own ) ) masks[[ p ]][ rows ] <- own[[ p ]]
        }
        return( masks )
    }

    x <- edge.clamped( data[ , chans[ 1 ] ], axis.limits[[ chans[ 1 ] ]] )
    y <- if ( length( chans ) > 1L ) edge.clamped( data[ , chans[ 2 ] ], axis.limits[[ chans[ 2 ] ]] ) else NULL
    for ( p in names( boundary ) ) {
        e <- boundary[[ p ]]
        poly <- e$boundary
        inside <- if ( !is.null( e$range ) && length( chans ) == 1L )
            x >= e$range[ 1 ] & x <= e$range[ 2 ]
        else if ( is.null( y ) || !is.matrix( poly ) || nrow( poly ) < 3L )
            logical( n )
        else inside.polygon( x, y, poly )
        masks[[ p ]] <- if ( identical( unname( regions[ p ] ), "outside" ) ) !inside else inside
    }
    masks
}


#' Masks of shapes as drawn
#'
#' @title Shape Masks
#'
#' @param boundary Named list of shape entries (with \code{shape.channels}).
#' @param data Event matrix.
#' @param axis.limits Named list of display limits, or \code{NULL}.
#'
#' @return Named list of logical vectors; empty when a channel is missing.
#'
#' @keywords internal
shape.masks <- function( boundary, data, axis.limits = NULL ) {
    n <- nrow( data )
    masks <- list()
    for ( p in names( boundary ) ) {
        e <- boundary[[ p ]]
        chans <- unlist( e$shape.channels )
        chans <- chans[ vapply( chans, has.value, logical( 1 ) ) ]
        if ( !all( chans %in% colnames( data ) ) ) return( list() )
        x <- edge.clamped( data[ , chans[ 1 ] ], axis.limits[[ chans[ 1 ] ]] )
        if ( length( chans ) == 1L ) {
            masks[[ p ]] <- if ( !is.null( e$range ) ) x >= e$range[ 1 ] & x <= e$range[ 2 ] else logical( n )
            next
        }
        if ( !is.matrix( e$boundary ) || nrow( e$boundary ) < 3L ) {
            masks[[ p ]] <- logical( n )
            next
        }
        y <- edge.clamped( data[ , chans[ 2 ] ], axis.limits[[ chans[ 2 ] ]] )
        masks[[ p ]] <- inside.polygon( x, y, e$boundary )
    }
    masks
}


#' Threshold a gate has on a channel
#'
#' @title Threshold on Channel
#'
#' @param gate.def Effective gate definition.
#' @param entries Boundary entries of the gate.
#' @param channel Channel name.
#'
#' @return Numeric threshold, or \code{NULL}.
#'
#' @keywords internal
threshold.on.channel <- function( gate.def, entries, channel ) {
    if ( length( entries ) == 0L || is.shape.boundary( entries ) ||
         !( gate.type.of( gate.def ) %in% ag.threshold.types ) )
        return( NULL )
    first <- entries[[ 1L ]]
    if ( identical( gate.def$gate.marker.x, channel ) && has.value( first$threshold.x ) )
        return( first$threshold.x )
    if ( identical( gate.def$gate.type, "2dsep" ) && identical( gate.def$gate.marker.y, channel ) &&
         has.value( first$threshold.y ) )
        return( first$threshold.y )
    NULL
}


#' Sloped threshold a gate has on a channel
#'
#' @title Curve on Channel
#'
#' @param gate.def Effective gate definition.
#' @param entries Boundary entries of the gate.
#' @param channel Channel name.
#' @param cond Channel the threshold changes with.
#'
#' @return Knots, or \code{NULL}.
#'
#' @keywords internal
curve.on.channel <- function( gate.def, entries, channel, cond ) {
    if ( is.null( cond ) || length( entries ) == 0L || is.shape.boundary( entries ) ||
         !( gate.type.of( gate.def ) %in% ag.threshold.types ) )
        return( NULL )
    for ( axis in threshold.axes( gate.def ) )
        if ( identical( axis.channel( gate.def, axis ), channel ) &&
             identical( condition.channel( gate.def, axis ), cond ) ) {
            knots <- entry.curve( entries[[ 1L ]], axis )
            if ( !is.null( knots ) ) return( knots )
        }
    NULL
}


#' Fix replicated thresholds of a gate
#'
#' @title Resolve Replicated Thresholds
#'
#' @description
#' Copies the gate definition with the thresholds of its replicated axes in
#' \code{gate.param$fixed.threshold.x/y}: copied from another gate's
#' threshold on the same channel, or calculated on a reference population's
#' events (multiplied by the axis's threshold factor).  A sloped axis keeps
#' its knots in \code{fixed.curve.x/y}: it copies a source gate's sloped
#' threshold when that gate has one on the same channel against the same
#' other channel (otherwise its straight threshold), and calculates a sloped
#' threshold on a reference population against the other channel there.  A gate
#' with a split boundary gets the events of the population above its parent
#' (\code{\link{events.above.parent}}).
#'
#' @param gate.def Effective gate definition.
#' @param data Event matrix the hierarchy is run on.
#' @param result Gating result so far.
#' @param by.name Named list of gate definitions.
#' @param ctx Calculation context (notes are added to it).
#'
#' @return List with \code{gate.def} (\code{NULL} when a source is missing)
#'   and \code{reason}.
#'
#' @keywords internal
resolve.replicates <- function( gate.def, data, result, by.name, ctx ) {
    gate.def <- without.naive.cells( own.threshold.first( gate.def, data, result ), result, ctx )
    gate.def <- events.above.parent( gate.def, data, result, by.name )
    sources <- replicate.sources( gate.def )
    if ( length( sources ) == 0L )
        return( list( gate.def = gate.def, reason = "" ) )
    out <- gate.def
    gp <- out$gate.param %||% list()
    fail <- function( reason ) list( gate.def = NULL, reason = reason )
    within <- vapply( names( sources ), function( axis ) gp[[ paste0( "within.", axis ) ]] %||% "", character( 1 ) )
    for ( axis in names( sources )[ order( nzchar( within ) ) ] ) {
        src <- sources[[ axis ]]
        channel <- axis.channel( gate.def, axis )
        cond <- condition.channel( gate.def, axis )
        sloped <- boundary.shape( gate.def, axis ) == "sloped"
        # A curve along the gap is found on the gate's own cells.
        gap <- sloped && identical( gp$slope.negatives, "gap" )
        if ( is.null( src ) )
            return( fail( sprintf( "no replicate source chosen for %s", channel ) ) )
        if ( has.value( src$gate ) ) {
            origin <- by.name[[ src$gate ]]
            if ( is.null( origin ) )
                return( fail( sprintf( "replicate source gate '%s' does not exist", src$gate ) ) )
            eff <- effective.gate.def( origin, by.name )
            entries <- result$boundaries[[ src$gate ]]
            knots <- if ( sloped ) curve.on.channel( eff, entries, channel, cond ) else NULL
            if ( !is.null( knots ) ) {
                gp[[ paste0( "fixed.curve.", axis ) ]] <- knots
                gp[[ paste0( "fixed.threshold.", axis ) ]] <- knots[ 1, 2 ]
                next
            }
            t <- threshold.on.channel( eff, entries, channel )
            if ( is.null( t ) )
                return( fail( sprintf( "gate '%s' has no threshold on %s to replicate",
                                       src$gate, channel ) ) )
        } else {
            key <- parse.population.key( src$population )
            idx <- source.events( src, result )
            if ( is.null( idx ) || !( channel %in% colnames( data ) ) )
                return( fail( sprintf( "reference population %s is not available", src$population ) ) )
            q <- trim.quantile( gp )
            beside <- if ( nzchar( within[[ axis ]] ) ) gp[[ paste0( "fixed.threshold.", setdiff( c( "x", "y" ), axis ) ) ]]
            if ( has.value( beside ) ) {
                high <- data[ idx, axis.channel( gate.def, setdiff( c( "x", "y" ), axis ) ) ] >= beside
                side <- idx[ which( high == ( within[[ axis ]] == "+" ) ) ]
                if ( length( side ) >= ag.defaults$min.events ) idx <- side
            }
            suffix <- if ( identical( gate.def$gate.type, "2dsep" ) ) paste0( ".", axis ) else ""
            algo <- if ( has.value( src$algorithm ) && src$algorithm %in% ag.threshold.algorithms )
                src$algorithm else "tail"
            params <- list(
                tail.fraction = axis.tail.fraction( gate.def, axis, ctx$tail.fraction ),
                mixture.components = gp[[ paste0( "mixture.components", suffix ) ]] %||%
                    gp[[ "mixture.components" ]] %||% 2L,
                mixture.cut = gp[[ paste0( "mixture.cut", suffix ) ]] %||%
                    gp[[ "mixture.cut" ]] %||% "outer",
                axis.lo = as.numeric( gp[[ paste0( "axis.lo", suffix ) ]] %||% default.axis.lo( algo ) ),
                axis.hi = as.numeric( gp[[ paste0( "axis.hi", suffix ) ]] %||% ag.defaults$axis.hi ) )
            for ( k in c( "slope.slices", "slope.min.events", "slope.body", "slope.negatives", "slope.level" ) )
                if ( !is.null( gp[[ k ]] ) ) params[[ k ]] <- gp[[ k ]]
            if ( sloped && !gap && !is.null( cond ) && cond %in% colnames( data ) ) {
                pair <- trim.events( data[ idx, c( channel, cond ), drop = FALSE ], q )
                knots <- if ( nrow( pair ) >= ag.defaults$min.events )
                    sloped.knots( ctx, gate.def, axis, pair[ , 1 ], pair[ , 2 ], algo, params, suffix )
                if ( !is.null( knots ) ) {
                    gp[[ paste0( "fixed.curve.", axis ) ]] <- knots
                    gp[[ paste0( "fixed.threshold.", axis ) ]] <- knots[ 1, 2 ]
                    next
                }
            }
            values <- trim.events( data[ idx, channel ], q )
            if ( length( values ) < ag.defaults$min.events )
                return( fail( sprintf( "reference population %s has too few events", src$population ) ) )
            calc <- crop.to.region( values, params$axis.lo, params$axis.hi )
            if ( length( calc ) < ag.defaults$min.events ) calc <- values
            edges <- if ( algo == "upper_edge" ) edges.by.sample( data[ idx, channel ], ctx$sample[ idx ], q, params )
            limited <- function( t, cells ) if ( !has.value( src$at.least.above ) ) t else
                min( t, stats::quantile( cells, 1 - src$at.least.above, names = FALSE ) )
            t <- if ( length( edges ) ) edge.over.samples( edges ) else limited( compute.threshold( calc, algo, params ), values )
            if ( length( edges ) && stats::IQR( edges ) > ag.edge$carried )
                ctx$notes <- c( ctx$notes, sprintf( "%s: the background of %s differs between samples (upper edge %.2f to %.2f); train per batch if the samples were stained or measured in batches",
                                                    channel, key[ 2L ], min( edges ), max( edges ) ) )
            beside <- src$beside$population
            if ( has.value( beside ) ) {
                k <- parse.population.key( beside )
                rows <- result$events[[ k[ 1L ] ]][[ k[ 2L ] ]]
                other <- trim.events( data[ rows, channel ], q )
                if ( length( other ) >= ag.edge$min.events ) {
                    edges.other <- if ( length( edges ) ) edges.by.sample( data[ rows, channel ], ctx$sample[ rows ], q, params )
                    both <- intersect( names( edges ), names( edges.other ) )
                    t.other <- if ( length( edges.other ) ) edge.over.samples( edges.other ) else
                        limited( compute.threshold( crop.to.region( other, params$axis.lo, params$axis.hi ), algo, params ), other )
                    higher <- if ( length( both ) ) stats::median( edges[ both ] - edges.other[ both ] ) else t - t.other
                    if ( higher > ag.edge$carried && t.other < t ) {
                        ctx$notes <- c( ctx$notes, sprintf( "%s: %s carry it; threshold of %s", channel, key[ 2L ], k[ 2L ] ) )
                        t <- t.other
                    }
                }
            }
            t <- scaled.threshold( ctx, t, gp, suffix, channel )
            if ( gap ) gp[[ paste0( "bend.", axis ) ]] <- TRUE
        }
        gp[[ paste0( "fixed.threshold.", axis ) ]] <- as.numeric( t )
    }
    out$gate.param <- gp
    list( gate.def = out, reason = "" )
}


#' Upper edges of the cells of each sample
#'
#' @title Edges by Sample
#'
#' @param x Values of the cells.
#' @param sample Sample of each value, or \code{NULL}.
#' @param q Trimming quantile (\code{\link{trim.events}}).
#' @param params Parameters of the threshold, with \code{axis.lo} and
#'   \code{axis.hi}.
#'
#' @return Named numeric vector, one edge for each sample with at least
#'   \code{ag.edge$min.events} cells; \code{NULL} with fewer than two such samples.
#'
#' @keywords internal
edges.by.sample <- function( x, sample, q, params ) {
    if ( length( sample ) != length( x ) ) return( NULL )
    parts <- split( x, as.character( sample ) )
    parts <- parts[ lengths( parts ) >= ag.edge$min.events ]
    if ( length( parts ) < 2L ) return( NULL )
    vapply( parts, function( v ) {
        v <- trim.events( v, q )
        inside <- crop.to.region( v, params$axis.lo, params$axis.hi )
        compute.threshold( if ( length( inside ) < ag.defaults$min.events ) v else inside, "upper_edge", params )
    }, numeric( 1 ) )
}


#' One threshold from the upper edges of several samples
#'
#' @title Edge over Samples
#'
#' @description
#' The background of a marker can differ between samples, with the staining or the
#' instrument.  The peak of all cells together is that of the samples with the least
#' background, and a threshold read from it makes most cells of the others
#' positive.  The upper quartile of the samples' own edges lies above the
#' background of three samples in four, and a single odd sample does not set it.
#'
#' @param edges Numeric vector from \code{\link{edges.by.sample}}.
#'
#' @return Numeric threshold.
#'
#' @keywords internal
edge.over.samples <- function( edges )
    stats::quantile( edges, ag.edge$samples, names = FALSE )


#' Events of the population that a replicated threshold is calculated on
#'
#' @title Source Events
#'
#' @param src Replicate source with \code{population}, and with a second one in
#'   \code{with} if the threshold is calculated on two populations together.
#' @param result Gating result so far.
#'
#' @return Integer vector of rows, or \code{NULL} when the population is missing.
#'
#' @keywords internal
source.events <- function( src, result ) {
    events.of <- function( population ) {
        key <- parse.population.key( population )
        result$events[[ key[ 1L ] ]][[ key[ 2L ] ]]
    }
    idx <- events.of( src$population )
    if ( is.null( idx ) || !is.list( src$with ) ) idx else sort( union( idx, events.of( src$with$population ) ) )
}


#' Thresholds of naive T cells where there are too few of them
#'
#' @title Without Naive Cells
#'
#' @description
#' A threshold that \code{\link{naive.threshold}} takes from naive T cells keeps in
#' \code{otherwise} how it would be calculated without them.  With fewer than
#' \code{ag.edge$min.events} naive cells it is calculated that way.
#'
#' @inheritParams resolve.replicates
#'
#' @return The gate definition.
#'
#' @keywords internal
without.naive.cells <- function( gate.def, result, ctx ) {
    sources <- replicate.sources( gate.def )
    for ( axis in names( sources ) ) {
        src <- sources[[ axis ]]
        if ( !is.list( src$otherwise ) ) next
        key <- parse.population.key( src$population )
        n <- length( source.events( src, result ) )
        if ( n < ag.edge$few.events )
            ctx$notes <- c( ctx$notes, sprintf( if ( n < ag.edge$min.events ) "%s: only %d cells of %s, too few for its threshold"
                else "%s: threshold rests on only %d cells of %s", axis.channel( gate.def, axis ), n, key[ 2L ] ) )
        if ( n >= ag.edge$min.events ) next
        s <- if ( identical( gate.def$gate.type, "2dsep" ) ) paste0( ".", axis ) else ""
        set <- function( name, value ) gate.def$gate.param[[ name ]] <<- value
        set( paste0( "replicate.", axis ), src$otherwise$replicate )
        set( paste0( "expected.", axis ), src$otherwise$expected )
        set( paste0( "borrowed.", axis ), src$otherwise$borrowed )
        set( paste0( "mixture.components", s ), src$otherwise$components )
        set( paste0( "mixture.cut", s ), src$otherwise$cut )
        if ( is.null( axis.tail.fraction( gate.def, axis, NULL ) ) ) set( paste0( "tail.fraction", s ), src$otherwise$tail )
        if ( nzchar( s ) ) set( paste0( "algorithm", s ), src$otherwise$algorithm ) else gate.def$algorithm <- src$otherwise$algorithm
    }
    gate.def
}


#' Thresholds taken from another population only where the gate's own fails
#'
#' @title Own Threshold First
#'
#' @description
#' Where nearly all cells of a gate lack a marker, a threshold calculated on them can
#' fall below them.  A replicated threshold whose source has an \code{own} algorithm is
#' first calculated with it on the cells of the gate's parent.  It is used when it lies
#' above the median of the source population, whose cells lack the marker.  Otherwise
#' the threshold of the source population is used.
#'
#' @inheritParams resolve.replicates
#'
#' @return The gate definition.
#'
#' @keywords internal
own.threshold.first <- function( gate.def, data, result ) {
    sources <- replicate.sources( gate.def )
    for ( axis in names( sources ) ) {
        own <- sources[[ axis ]]$own
        channel <- axis.channel( gate.def, axis )
        if ( !has.value( own ) || !( channel %in% colnames( data ) ) ) next
        key <- parse.population.key( sources[[ axis ]]$population )
        rows <- list( result$events[[ gate.def$parent.gate ]][[ gate.def$parent.popul ]],
                      result$events[[ key[ 1L ] ]][[ key[ 2L ] ]] )
        if ( any( lengths( rows ) < ag.defaults$min.events ) ) next
        values <- trim.events( data[ rows[[ 1L ]], channel ], trim.quantile( gate.def$gate.param ) )
        if ( length( values ) < ag.defaults$min.events ) next
        t <- tryCatch( compute.threshold( values, own, list() ), error = function( e ) NA_real_ )
        if ( !is.finite( t ) || t < stats::median( data[ rows[[ 2L ]], channel ] ) ) next
        s <- if ( identical( gate.def$gate.type, "2dsep" ) ) paste0( ".", axis ) else ""
        gate.def$gate.param[ c( paste0( "replicate.", axis ), paste0( "tail.fraction", s ) ) ] <- NULL
        gate.def$gate.param[[ paste0( "expected.", axis ) ]] <- own
        if ( nzchar( s ) ) gate.def$gate.param[[ paste0( "algorithm", s ) ]] <- own else gate.def$algorithm <- own
    }
    gate.def
}


#' Events of the population above a gate's parent
#'
#' @title Events Above the Parent
#'
#' @description
#' A split boundary (\code{\link{fit.split.threshold}}) runs down to the
#' edge of the negative cells one level up, where they are more numerous.
#'
#' @inheritParams resolve.replicates
#'
#' @return The gate definition; with \code{slope.negatives = "split"} and a
#'   population above the parent, its events on each sloped channel and the
#'   other one are in \code{gate.param$slope.above.x} / \code{.y}.
#'
#' @keywords internal
events.above.parent <- function( gate.def, data, result, by.name ) {
    if ( !isTRUE( gate.def$gate.param$slope.negatives %in% c( "split", "auto" ) ) ) return( gate.def )
    parent <- by.name[[ gate.def$parent.gate %||% "" ]]
    if ( is.null( parent ) ) return( gate.def )
    rows <- if ( has.value( parent$parent.gate ) ) result$events[[ parent$parent.gate ]][[ parent$parent.popul %||% "" ]]
            else seq_len( nrow( data ) )
    for ( axis in sloped.axes( gate.def ) ) {
        channels <- c( axis.channel( gate.def, axis ), condition.channel( gate.def, axis ) )
        if ( length( rows ) && all( channels %in% colnames( data ) ) )
            gate.def$gate.param[[ paste0( "slope.above.", axis ) ]] <-
                trim.events( data[ rows, channels, drop = FALSE ], trim.quantile( gate.def$gate.param ) )
    }
    gate.def
}


#' Borrow thresholds from a larger population
#'
#' @title Borrow Thresholds
#'
#' @description
#' Calculates a tail threshold (\code{tail}, \code{robust_tail}) on a
#' population above the gate's parent, with the same settings, when the parent
#' cannot show where the negative cells are:
#' \itemize{
#'   \item The parent has fewer than \code{borrow.below} events.  The threshold
#'     then varies from one set of donors to the next, and the nearest
#'     population above with at least \code{ag.defaults$borrow.source.events}
#'     events is used.
#'   \item \code{robust_tail} only: the positive cells are the larger part (CD69
#'     on memory T cells in tissue), so that their peak is taken for the
#'     negative one.  This is so when the peak lies more than
#'     \code{ag.defaults$peak.shift} above that of a population above, although
#'     at least \code{ag.defaults$peak.negatives} of the parent's cells lie
#'     below that lower peak; a population that is brighter as a whole, by its
#'     autofluorescence, has no such cells.  The nearest such population of
#'     \code{borrow.source.events} events is used.
#' }
#' Blend, mixture, valley and Otsu thresholds, and thresholds that are fixed,
#' copied or already calculated on a reference population, are left as they
#' are.
#'
#' @param gate.def Effective gate definition.
#' @param by.name Named list of gate definitions.
#' @param n.parent Number of events of the parent.
#' @param n.events Function of a gate name and a population name giving the
#'   number of events of that population.
#' @param borrow.below Smallest parent whose own events are used; 0 never
#'   borrows.
#' @param values Function of a channel and, for a population above, its gate and
#'   population name (none for the parent) giving its values, or \code{NULL}
#'   not to compare the peaks.
#'
#' @return List with \code{gate.def}; \code{axes}, the axes concerned
#'   (\code{character(0)} when there is nothing to borrow);
#'   \code{population}, the key of the source, \code{NULL} when no population
#'   above is large enough (the definition is then unchanged); and
#'   \code{reason}, \code{"few"} or \code{"peak"}.
#'
#' @keywords internal
borrow.thresholds <- function( gate.def, by.name, n.parent, n.events, borrow.below, values = NULL ) {
    out <- list( gate.def = gate.def, axes = character( 0 ), population = NULL, reason = "few" )
    if ( borrow.below <= 0 || !has.value( gate.def$parent.gate ) ||
         !( gate.type.of( gate.def ) %in% ag.threshold.types ) )
        return( out )
    gp <- gate.def$gate.param %||% list()
    rests.on.parent <- function( axis, algorithms ) axis.algorithm( gate.def, axis ) %in% algorithms &&
        !has.value( gp[[ paste0( "fixed.threshold.", axis ) ]] ) &&
        !is.matrix( gp[[ paste0( "fixed.curve.", axis ) ]] )
    few <- n.parent < borrow.below
    out$axes <- Filter( function( a ) rests.on.parent( a, c( if ( few ) "tail", "robust_tail" ) ), threshold.axes( gate.def ) )
    if ( length( out$axes ) == 0L ) return( out )

    # The parent itself is the population of parent.gate; start above it.
    large <- list()
    g <- by.name[[ gate.def$parent.gate ]]
    while ( !is.null( g ) && has.value( g$parent.gate ) ) {
        if ( n.events( g$parent.gate, g$parent.popul %||% "" ) >= ag.defaults$borrow.source.events )
            large[[ length( large ) + 1L ]] <- c( g$parent.gate, g$parent.popul %||% "" )
        g <- by.name[[ g$parent.gate ]]
    }
    if ( few ) {
        if ( length( large ) ) {
            out$population <- population.key( large[[ 1L ]][ 1L ], large[[ 1L ]][ 2L ] )
            out$gate.def <- threshold.on.population( gate.def, out$axes, out$population )
        }
        return( out )
    }
    axes <- out$axes
    out$axes <- character( 0 )
    out$reason <- "peak"
    if ( is.null( values ) ) return( out )
    for ( axis in axes ) {
        channel <- gate.def[[ paste0( "gate.marker.", axis ) ]]
        x <- values( channel )
        peak <- negative.peak( trim.events( x, ag.defaults$quantile.trim ) )
        for ( p in large ) {
            lower <- negative.peak( trim.events( values( channel, p[ 1L ], p[ 2L ] ), ag.defaults$quantile.trim ) )
            if ( peak - lower <= ag.defaults$peak.shift || mean( x <= lower ) < ag.defaults$peak.negatives ) next
            key <- population.key( p[ 1L ], p[ 2L ] )
            if ( !is.null( out$population ) && key != out$population ) next
            out$axes <- c( out$axes, axis )
            out$population <- key
            break
        }
    }
    if ( length( out$axes ) )
        out$gate.def <- threshold.on.population( gate.def, out$axes, out$population )
    out
}


#' Calculate thresholds on another population
#'
#' @title Threshold on Population
#'
#' @param gate.def Effective gate definition.
#' @param axes Axes to change.
#' @param population Population key.
#'
#' @return The definition with the thresholds of \code{axes} replicated
#'   on \code{population}.
#'
#' @keywords internal
threshold.on.population <- function( gate.def, axes, population ) {
    for ( axis in axes ) {
        gate.def$gate.param[[ paste0( "replicate.", axis ) ]] <- 
            list( population = population, algorithm = axis.algorithm( gate.def, axis ) )
        if ( identical( gate.def$gate.type, "2dsep" ) )
            gate.def$gate.param[[ paste0( "algorithm.", axis ) ]] <- "replicate"
        else gate.def$algorithm <- "replicate"
    }
    gate.def
}


#' Distance a recalculated boundary moved
#'
#' @title Boundary Drift
#'
#' @param gate.def Effective gate definition.
#' @param boundary,reference Boundary entries.
#'
#' @return Largest threshold shift (threshold gates; for a sloped threshold
#'   the largest shift along it, over the other channel's range covered by
#'   either boundary's knots) or centroid distance (polygon gates), in
#'   transformed units; \code{NA} when not comparable.
#'
#' @keywords internal
boundary.drift <- function( gate.def, boundary, reference ) {
    if ( length( boundary ) == 0L || length( reference ) == 0L ) return( NA_real_ )
    if ( gate.type.of( gate.def ) %in% ag.threshold.types ) {
        a <- boundary[[ 1L ]]
        b <- reference[[ 1L ]]
        shifts <- numeric( 0 )
        for ( axis in c( "x", "y" ) ) {
            key <- paste0( "threshold.", axis )
            if ( !has.value( a[[ key ]] ) || !has.value( b[[ key ]] ) ) next
            ka <- entry.curve( a, axis )
            kb <- entry.curve( b, axis )
            if ( is.null( ka ) && is.null( kb ) ) {
                shifts <- c( shifts, abs( a[[ key ]] - b[[ key ]] ) )
                next
            }
            ends <- range( c( ka[ , 1 ], kb[ , 1 ] ) )
            c <- seq( ends[ 1 ], ends[ 2 ], length.out = ag.slope$curve.points )
            fa <- threshold.function( ka, a[[ key ]] )
            fb <- threshold.function( kb, b[[ key ]] )
            shifts <- c( shifts, max( abs( fa( c ) - fb( c ) ) ) )
        }
        return( if ( length( shifts ) ) max( shifts ) else NA_real_ )
    }
    shifts <- numeric( 0 )
    for ( p in names( boundary ) ) {
        pa <- boundary[[ p ]]$boundary
        pb <- reference[[ p ]]$boundary
        if ( is.matrix( pa ) && is.matrix( pb ) && nrow( pa ) && nrow( pb ) )
            shifts <- c( shifts, sqrt( sum( ( colMeans( pa ) - colMeans( pb ) )^2 ) ) )
    }
    if ( length( shifts ) ) max( shifts ) else NA_real_
}


#' Run a gate hierarchy on one event matrix
#'
#' @title Run Gating
#'
#' @description
#' Without \code{reference} every gate is calculated from the data
#' (training).  With \code{reference}, each gate uses its mode from
#' \code{modes} (default \code{default.mode}): "fixed" applies the
#' reference boundary; "recalculate" calculates a new one, falls back to the
#' reference when that fails, and flags a shift larger than
#' \code{drift.limit}.  Each gate is applied to its parent population only,
#' in hierarchy order.
#'
#' In gates on two markers, the threshold of a marker that most cells of the
#' parent carry is taken from the populations above where that lies in a thinner
#' part of the parent (\code{\link{thresholds.from.above}}).
#'
#' @param gate.defs List of gate definitions.
#' @param data Event matrix (transformed), columns named by channel.
#' @param reference Named list gate -> boundary entries, or \code{NULL}.
#' @param modes Named list gate -> "fixed" or "recalculate".
#' @param default.mode Mode of gates not in \code{modes}.
#' @param drift.limit Largest drift not flagged.
#' @param drift.action "flag", or "reference" to use the reference boundary
#'   for flagged gates.
#' @param borrow.below Tail thresholds of a calculated gate whose parent has
#'   fewer events than this are calculated on a larger population above it
#'   (\code{\link{borrow.thresholds}}); without one the gate is flagged
#'   "few events".  Above 0, a robust_tail threshold is also calculated on a
#'   population above when most of the parent's cells are positive.  0 (default)
#'   always uses the parent.
#' @param axis.limits Named list channel -> \code{c(lo, hi)} display limits:
#'   polygons and ranges test off-scale events on these edges, and threshold
#'   rectangles are drawn to them.  \code{NULL} gives the display scale, 0 to
#'   1, for every channel in \code{transforms}.
#' @param transforms Named list of transform parameters (for threshold
#'   factors and the default display limits).
#' @param tissue Tissues of the events, one value for all or one per event
#'   (\code{\link{sample.tissue}}).  A population of one tissue, such as
#'   microglia, holds no events of samples from other tissues, and is left out
#'   where all are; the thresholds of its gate are calculated on the samples of
#'   its tissue.  \code{NULL} or "" when not known.
#' @param tail.fraction Tail fraction of the thresholds whose gate has none of
#'   its own (\code{\link{set.tail.fraction}}).  \code{NULL} is the default,
#'   0.0001.
#' @param sample Sample of each event.  Upper edges of another population are
#'   calculated on each sample and combined (\code{\link{edge.over.samples}});
#'   \code{NULL} calculates them on all events together.
#'   The gate of transitional B cells is calculated on the samples that hold
#'   memory B cells (\code{\link{add.transitional.outline}}).
#' @param corrections Boundary corrections of the model
#'   (\code{\link{set.boundary.correction}}), applied once every gate is done.
#' @param moved List of cells that change sides at a gate, each with gate, leave, enter and
#'   rows (\code{\link{corrected.cells}}).
#'
#' @return Gating result (see the file header of \code{gate_application.R}).
#'
#' @export
run.gating <- function( gate.defs, data, reference = NULL, modes = list(),
                        default.mode = "fixed", drift.limit = ag.defaults$drift.limit,
                        drift.action = "flag", axis.limits = NULL, transforms = NULL,
                        borrow.below = 0L, tissue = NULL, tail.fraction = NULL, sample = NULL,
                        corrections = NULL, moved = NULL ) {
    if ( length( corrections ) ) {
        result <- run.gating( gate.defs, data, reference, modes, default.mode, drift.limit, drift.action, axis.limits,
                              transforms, borrow.below, tissue, tail.fraction, sample )
        return( corrected.result( corrections, gate.defs, result, data, tissue, axis.limits, transforms ) )
    }
    n <- nrow( data )
    by.name <- gates.by.name( gate.defs )
    if ( is.null( axis.limits ) && length( transforms ) )
        axis.limits <- lapply( transforms[ lengths( transforms ) > 0L ], function( p ) c( 0, 1 ) )
    ctx <- gate.context( axis.limits, transforms, tail.fraction, sample )
    result <- list( boundaries = list(), events = list(), parent.events = list(),
                    status = list() )
    all.rows <- seq_len( n )
    elsewhere <- character( 0 )                 # populations of other tissues
    if ( length( tissue ) == 1L ) tissue <- rep( tissue, n )
    result$tissue <- unique( tissue )

    for ( gate.def in ordered.gate.defs( gate.defs ) ) {
        name <- gate.def$gate.name
        eff  <- effective.gate.def( gate.def, by.name )
        status <- list( source = NA_character_, drift = NA_real_, flag = NA_character_, message = "" )

        if ( has.value( gate.def$parent.gate ) ) {
            parent.idx <- result$events[[ gate.def$parent.gate ]][[ gate.def$parent.popul %||% "" ]]
            parent.key <- population.key( gate.def$parent.gate, gate.def$parent.popul %||% "" )
            if ( parent.key %in% elsewhere ) {
                status$message <- sprintf( "%s is not a population of this tissue", parent.key )
                result$status[[ name ]] <- status
                elsewhere <- c( elsewhere, population.key( name, names( population.regions( eff ) ) ) )
                next
            }
            if ( is.null( parent.idx ) ) {
                status$flag <- "skipped"
                status$message <- sprintf( "parent population %s/%s is not available",
                                           gate.def$parent.gate, gate.def$parent.popul )
                result$status[[ name ]] <- status
                next
            }
        } else parent.idx <- all.rows
        parent.data <- data[ parent.idx, , drop = FALSE ]

        ref  <- reference[[ name ]]
        mode <- if ( is.null( reference ) ) "recalculate" else ( modes[[ name ]] %||% default.mode )
        boundary <- list()

        if ( mode == "fixed" ) {
            boundary <- ref %||% list()
            status$source <- "fixed"
            if ( length( boundary ) == 0L ) {
                status$flag <- "not trained"
                status$message <- "no stored boundary"
            }
        } else {
            start <- without.naive.cells( own.threshold.first( eff, data, result ), result, ctx )
            few.naive <- ctx$notes
            ctx$notes <- character( 0 )
            above <- tryCatch( thresholds.from.above( start, data, result, by.name, ctx ),
                               error = function( e ) list( gate.def = start, axes = character( 0 ) ) )
            if ( length( above$axes ) ) status$from.above <- above$axes
            checked <- tryCatch( checked.on.parent( above$gate.def, data, result, by.name, ctx ),
                                 error = function( e ) list( gate.def = above$gate.def, text = character( 0 ) ) )
            shaped <- tryCatch( thresholds.by.shape( checked$gate.def, data, result, by.name, ctx ),
                                error = function( e ) list( gate.def = checked$gate.def, text = character( 0 ) ) )
            shaped$text <- c( checked$text, shaped$text )
            borrowed <- borrow.thresholds( shaped$gate.def, by.name, length( parent.idx ),
                function( g, p ) length( result$events[[ g ]][[ p ]] ), borrow.below,
                function( channel, g, p ) if ( channel %in% colnames( data ) )
                    data[ if ( missing( g ) ) parent.idx else result$events[[ g ]][[ p ]], channel ] else 0 )
            if ( length( borrowed$axes ) )
                status$borrowed <- list( axes = borrowed$axes, population = borrowed$population,
                                         n.events = length( parent.idx ) )
            boundary <- tryCatch( {
                res <- resolve.replicates( borrowed$gate.def, data, result, by.name, ctx )
                if ( is.null( res$gate.def ) ) {
                    status$message <- res$reason
                    list()
                } else {
                    notes <- unique( c( few.naive, ctx$notes ) )
                    # Where a population of one tissue is, its samples set the thresholds.
                    here <- Reduce( `|`, lapply( Filter( has.value, lapply( gate.def$populations, `[[`, "tissue" ) ),
                                                 lives.here, tissue = tissue[ parent.idx ] ) )
                    own <- if ( length( here ) == nrow( parent.data ) && sum( here ) >= ag.defaults$min.events )
                        parent.data[ here, , drop = FALSE ] else parent.data
                    if ( has.value( gate.def$parent.gate ) )
                        res$gate.def <- limit.to.outline( res$gate.def, result$boundaries[[ gate.def$parent.gate ]][[ gate.def$parent.popul ]],
                                                        by.name[[ gate.def$parent.gate ]] )
                    b <- calculate.gate( own, res$gate.def, ctx, trained = result$boundaries )
                    b <- add.tissue.outlines( eff, b, parent.data, tissue[ parent.idx ], ref )
                    b <- add.bright.outline( eff, b, parent.data, ref )
                    b <- add.tissue.cuts( eff, b, data, result, tissue, ref )
                    diagonal <- add.transitional.outline( eff, b, data, result, by.name, sample, ref )
                    b <- diagonal$boundary
                    ctx$notes <- c( ctx$notes, diagonal$note )
                    notes <- c( notes, ctx$notes )
                    if ( length( notes ) ) status$message <- paste( notes, collapse = "; " )
                    b
                }
            }, error = function( e ) {
                status$message <<- conditionMessage( e )
                list()
            } )
            ctx$notes <- character( 0 )
            status$source <- if ( is.null( reference ) ) "trained" else "recalculated"
            status$tail.axes <- unique( c( above$axes, shaped$edge, axes.with.tail( borrowed$gate.def, boundary ) ) )
            if ( length( boundary ) == 0L ) {
                if ( length( ref ) ) {
                    boundary <- ref
                    status$source <- "reference"
                }
                status$flag <- "failed"
                if ( !nzchar( status$message ) ) status$message <- "too few events to calculate"
            } else if ( length( ref ) ) {
                drift <- boundary.drift( eff, boundary, ref )
                status$drift <- drift
                if ( !is.na( drift ) && drift > drift.limit ) {
                    status$flag <- "drift"
                    status$message <- sprintf( "moved %.3g from the reference", drift )
                    if ( drift.action == "reference" ) {
                        boundary <- ref
                        status$source <- "reference"
                    }
                }
            }
            if ( length( boundary ) && length( shaped$text ) ) {
                status$shape <- shaped$text
                status$message <- paste( c( if ( nzchar( status$message ) ) status$message, shaped$text ), collapse = "; " )
            }
            if ( length( boundary ) && length( borrowed$axes ) ) {
                text <- sprintf( "parent has %d events", length( parent.idx ) )
                if ( borrowed$reason == "peak" ) text <- "most of the parent's cells are positive"
                text <- if ( is.null( borrowed$population ) )
                    paste0( text, " and no population above it has enough to borrow its threshold from" )
                else sprintf( "tail threshold calculated on %s (%s)", borrowed$population, text )
                status$message <- paste( c( if ( nzchar( status$message ) ) status$message, text ), collapse = "; " )
                if ( is.null( borrowed$population ) && is.na( status$flag ) ) status$flag <- "few events"
            }
        }

        result$status[[ name ]] <- status
        if ( length( boundary ) == 0L ) next
        masks <- population.masks( eff, boundary, parent.data, ctx$axis.limits, tissue[ parent.idx ] )
        if ( length( masks ) == 0L ) {
            if ( is.na( status$flag ) ) status$flag <- "failed"
            if ( !nzchar( status$message ) ) status$message <- "gate channels not in the data"
            result$status[[ name ]] <- status
            next
        }
        for ( m in Filter( function( m ) identical( m$gate, name ), moved ) ) {
            change <- parent.idx %in% m$rows
            masks[[ m$leave ]] <- masks[[ m$leave ]] & !change
            masks[[ m$enter ]] <- masks[[ m$enter ]] | change
        }
        n.parent <- length( parent.idx )
        events <- list()
        for ( p in names( masks ) ) {
            here <- lives.here( gate.def$populations[[ p ]]$tissue, tissue[ parent.idx ] )
            if ( length( parent.idx ) && !any( here ) ) {
                elsewhere <- c( elsewhere, population.key( name, p ) )
                next
            }
            masks[[ p ]] <- masks[[ p ]] & here
            events[[ p ]] <- parent.idx[ masks[[ p ]] ]
            if ( !is.null( boundary[[ p ]] ) ) {
                k <- sum( masks[[ p ]] )
                boundary[[ p ]]$n.events <- k
                boundary[[ p ]]$fraction <- if ( n.parent ) k / n.parent else 0
            }
        }
        result$events[[ name ]] <- events
        result$parent.events[[ name ]] <- parent.idx
        result$boundaries[[ name ]] <- boundary
    }
    result
}


#' Train gate boundaries on pooled events
#'
#' @title Train Boundaries
#'
#' @description
#' Calculates every gate on pooled training events (see
#' \code{\link{run.gating}}); gates in \code{done} are applied as they are.
#'
#' @inheritParams run.gating
#' @param done Named list gate -> boundary entries already trained.
#'
#' @return Gating result; status source "trained" for every calculated gate.
#'
#' @export
train.boundaries <- function( gate.defs, data, axis.limits = NULL, done = NULL,
                              transforms = NULL, borrow.below = 0L, tissue = NULL,
                              tail.fraction = NULL, sample = NULL ) {
    if ( length( done ) == 0L )
        return( run.gating( gate.defs, data, reference = NULL, axis.limits = axis.limits,
                            transforms = transforms, borrow.below = borrow.below, tissue = tissue,
                            tail.fraction = tail.fraction, sample = sample ) )
    nm <- vapply( gate.defs, function( g ) g$gate.name, character( 1 ) )
    modes <- stats::setNames( as.list( ifelse( nm %in% names( done ), "fixed", "recalculate" ) ), nm )
    result <- run.gating( gate.defs, data, reference = done, modes = modes,
                          axis.limits = axis.limits, transforms = transforms,
                          borrow.below = borrow.below, tissue = tissue, tail.fraction = tail.fraction, sample = sample )
    for ( g in names( result$status ) )
        if ( result$status[[ g ]]$source %in% c( "recalculated", "fixed" ) )
            result$status[[ g ]]$source <- "trained"
    result
}


#' Population counts and fractions
#'
#' @title Population Table
#'
#' @description
#' One row per population: key ("gate/pop"), gate, population, label,
#' n.events, parent.key, n.parent, fraction.of.parent (NaN for an empty
#' parent) and, when the gate's \code{stats.parent} names a reference for
#' the population ("root", "gate/pop" or a gate name), stats.parent,
#' n.stats.parent and fraction.of.stats.parent (NaN with
#' stats.parent.missing when the reference is not in this sample).
#'
#' @param gate.defs List of gate definitions.
#' @param result Gating result.
#' @param n.total Number of events in the data (for "root").
#'
#' @return \code{data.frame}.
#'
#' @export
population.table <- function( gate.defs, result, n.total ) {
    rows <- list()
    for ( g in ordered.gate.defs( gate.defs ) ) {
        name <- g$gate.name
        events <- result$events[[ name ]]
        if ( length( events ) == 0L ) next
        n.parent <- length( result$parent.events[[ name ]] )
        parent.key <- if ( has.value( g$parent.gate ) )
            population.key( g$parent.gate, g$parent.popul %||% "" ) else "root"
        for ( p in names( events ) ) {
            k <- length( events[[ p ]] )
            lab <- g$populations[[ p ]][[ "label" ]]
            row <- list( key = population.key( name, p ), gate = name, population = p,
                         label = if ( has.value( lab ) ) lab else p, n.events = k,
                         parent.key = parent.key, n.parent = n.parent,
                         fraction.of.parent = if ( n.parent ) k / n.parent else NaN,
                         stats.parent = NA_character_, n.stats.parent = NA_integer_,
                         fraction.of.stats.parent = NA_real_, stats.parent.missing = FALSE )
            spec <- if ( is.list( g$stats.parent ) ) g$stats.parent[[ p ]] else NULL
            if ( has.value( spec ) ) {
                row$stats.parent <- spec
                sp.idx <- if ( spec == "root" ) seq_len( n.total ) else if ( grepl( "/", spec, fixed = TRUE ) ) {
                    key <- parse.population.key( spec )
                    result$events[[ key[ 1 ] ]][[ key[ 2 ] ]]
                } else result$parent.events[[ spec ]]
                if ( is.null( sp.idx ) ) {
                    row$fraction.of.stats.parent <- NaN
                    row$stats.parent.missing <- TRUE
                } else {
                    row$n.stats.parent <- length( sp.idx )
                    row$fraction.of.stats.parent <- if ( length( sp.idx ) ) k / length( sp.idx ) else NaN
                }
            }
            rows[[ length( rows ) + 1L ]] <- row
        }
    }
    if ( length( rows ) == 0L ) return( data.frame() )
    do.call( rbind, lapply( rows, as.data.frame, stringsAsFactors = FALSE ) )
}


#' Median of each channel in each population
#'
#' @title Population Medians
#'
#' @param gate.defs List of gate definitions.
#' @param result Gating result.
#' @param data Event matrix the result was computed on.
#' @param channels Channels to summarise.
#' @param min.events Populations with fewer events are left out.
#'
#' @return \code{data.frame} with key, channel and median.
#'
#' @export
population.medians <- function( gate.defs, result, data, channels, min.events = 1L ) {
    channels <- intersect( channels, colnames( data ) )
    rows <- list()
    for ( g in gate.defs ) {
        for ( p in names( result$events[[ g$gate.name ]] ) ) {
            idx <- result$events[[ g$gate.name ]][[ p ]]
            if ( length( idx ) < min.events || length( channels ) == 0L ) next
            med <- vapply( channels, function( ch ) stats::median( data[ idx, ch ] ), numeric( 1 ) )
            rows[[ length( rows ) + 1L ]] <- data.frame(
                key = population.key( g$gate.name, p ), channel = channels,
                median = unname( med ), stringsAsFactors = FALSE )
        }
    }
    if ( length( rows ) == 0L ) return( data.frame() )
    do.call( rbind, rows )
}
