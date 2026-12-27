# drawn_gates.R
#
# Gates drawn by hand on a plot of the training events: polygons,
# rectangles and quadrants, in display units.  They become gate definitions
# of the same form as the gates of a FlowJo workspace (algorithm
# "imported", with the shapes in template), so they are applied as drawn
# until convert.imported.gates() proposes a trainable gate for each.
#
# A shape is a list with
#   kind       "polygon", "rectangle" or "quadrant"
#   parent     key ("gate/population") of the population it is drawn on, ""
#              for all events
#   channels   x and y channel
#   name       population name; for a quadrant a character vector named by
#              region (ag.quadrant.regions), "" or absent for a quadrant that
#              is not kept
#   vertices   polygon: two-column matrix of at least three points
#   lower, upper   rectangle: c( x, y ), NA for a side left open
#   centre     quadrant: c( x, y )
#   limits     optional list of the x and y limits of the plot; the part of a
#              polygon's outline that runs along the edge of the plot is
#              extended beyond it, so that events off the scale, which are
#              shown on the edge, are inside
#
# Rectangles and polygons on the same population and channels are combined
# into one gate when they are the two sides of a threshold or quadrants of
# one pair of thresholds, by the rules of the workspace import
# (fj.group.siblings).


#' Extend a polygon beyond the edge of its plot
#'
#' @title Open Polygon Edges
#'
#' @param vertices Two-column matrix, the closing point not repeated.
#' @param limits List of the x and y limits of the plot.
#'
#' @return Two-column matrix in which each piece of the outline along an edge
#'   of the plot is moved one display span outwards.
#'
#' @keywords internal
polygon.open.edges <- function( vertices, limits ) {
    n <- nrow( vertices )
    side <- function( v, k ) {
        lim <- limits[[ k ]]
        if ( v[ k ] <= lim[ 1L ] + 1e-9 ) -1L else if ( v[ k ] >= lim[ 2L ] - 1e-9 ) 1L else 0L
    }
    sides <- cbind( apply( vertices, 1L, side, k = 1L ), apply( vertices, 1L, side, k = 2L ) )
    after <- c( seq_len( n )[ -1L ], 1L )
    along <- vapply( seq_len( n ), function( i ) any( sides[ i, ] != 0L & sides[ i, ] == sides[ after[ i ], ] ), logical( 1 ) )
    if ( !any( along ) ) return( vertices )
    out <- list()
    for ( i in seq_len( n ) ) {
        j <- after[ i ]
        before <- if ( i == 1L ) n else i - 1L
        corner <- all( sides[ i, ] != 0L )
        if ( !( corner && along[ i ] && along[ before ] ) )
            out[[ length( out ) + 1L ]] <- vertices[ i, ]
        if ( !along[ i ] ) next
        shared <- which( sides[ i, ] != 0L & sides[ i, ] == sides[ j, ] )
        for ( v in c( i, j ) ) {
            p <- vertices[ v, ]
            move <- if ( all( sides[ v, ] != 0L ) ) 1:2 else shared
            for ( k in move )
                p[ k ] <- if ( sides[ v, k ] < 0L ) limits[[ k ]][ 1L ] - 1 else limits[[ k ]][ 2L ] + 1
            out[[ length( out ) + 1L ]] <- p
        }
    }
    out <- unname( do.call( rbind, out ) )
    out[ c( TRUE, rowSums( abs( diff( out ) ) ) > 0 ), , drop = FALSE ]
}


#' One drawn population
#'
#' @title Drawn Piece
#'
#' @param name Population name.
#' @param shape Polygon or rectangle (see the header of
#'   \code{drawn_gates.R}).
#' @param exp Experiment description (\code{\link{fj.experiment}}).
#'
#' @return Piece as made by \code{\link{fj.piece}}.
#'
#' @keywords internal
drawn.piece <- function( name, shape, exp ) {
    chans <- as.character( shape$channels )
    if ( length( chans ) != 2L || chans[ 1L ] == chans[ 2L ] )
        stop( "A gate is drawn on two different channels." )
    if ( !all( chans %in% exp$channels ) )
        stop( sprintf( "Channels not in the panel: %s.", paste( setdiff( chans, exp$channels ), collapse = ", " ) ) )
    if ( shape$kind == "polygon" ) {
        poly <- unname( as.matrix( shape$vertices ) )
        poly <- poly[ rowSums( !is.finite( poly ) ) == 0L, , drop = FALSE ]
        if ( nrow( unique( poly ) ) < 3L )
            stop( sprintf( "The polygon '%s' needs at least three points.", name ) )
        if ( !is.null( shape$limits ) ) poly <- polygon.open.edges( poly, shape$limits )
        poly <- rbind( poly, poly[ 1L, ] )
        extent <- list( range( poly[ , 1L ] ), range( poly[ , 2L ] ) )
    } else {
        lower <- as.numeric( shape$lower )
        upper <- as.numeric( shape$upper )
        if ( all( is.na( c( lower, upper ) ) ) )
            stop( sprintf( "The rectangle '%s' has no sides.", name ) )
        if ( any( lower >= upper, na.rm = TRUE ) )
            stop( sprintf( "The rectangle '%s' has no area.", name ) )
        extent <- list( c( lower[ 1L ], upper[ 1L ] ), c( lower[ 2L ], upper[ 2L ] ) )
        lo <- ifelse( is.na( lower ), -1, lower )
        hi <- ifelse( is.na( upper ), 2, upper )
        poly <- rect.polygon( lo[ 1L ], hi[ 1L ], lo[ 2L ], hi[ 2L ] )
    }
    zero <- vapply( chans, function( ch ) {
        p <- exp$transforms[[ ch ]]
        if ( length( p ) ) make.transform( p )$forward( 0 ) else 0
    }, numeric( 1 ) )
    scatter <- all( chans %in% exp$scatter )
    signs <- vapply( 1:2, function( k ) {
        lo <- extent[[ k ]][ 1L ]
        if ( scatter ) NA_character_ else if ( !is.na( lo ) && lo > zero[ k ] ) "+" else "-"
    }, character( 1 ) )
    list( pop = list( key = name, name = name, count = NA_real_, gate = list( kind = shape$kind, channels = chans ) ),
          channels = chans, shape = list( shape.channels = chans, boundary = poly ), extent = extent,
          signs = signs, notes = character( 0 ), singlets = fj.is.singlet.pair( chans, exp ) )
}


#' Gate definitions from drawn shapes
#'
#' @title Drawn Gates
#'
#' @description
#' Turns polygons, rectangles and quadrants drawn on plots of the training
#' events into gate definitions that apply the shapes as drawn.  Convert them
#' to trainable gates with \code{\link{convert.imported.gates}}.
#'
#' @param shapes List of shapes (see the header of \code{drawn_gates.R}).
#' @param gate.defs Gate definitions of the model the gates are added to.
#' @param panel Panel \code{data.frame} (dye, antigen, type).
#' @param transforms Named list channel -> transform parameters.
#' @param singlet.pair Forward scatter area and height channels, to recognise
#'   a singlet gate.
#' @param merge.siblings Combine rectangles and polygons that form one gate.
#'
#' @return List of gate definitions, numbered after those of
#'   \code{gate.defs} and with names not used there.
#'
#' @seealso \code{\link{convert.imported.gates}}
#'
#' @export
drawn.gates <- function( shapes, gate.defs, panel, transforms = list(), singlet.pair = NULL,
                         merge.siblings = TRUE ) {
    exp <- fj.experiment( panel, transforms[ lengths( transforms ) > 0L ], singlet.pair )
    by.name <- gates.by.name( gate.defs )
    known <- population.keys( gate.defs )
    numbers <- vapply( gate.defs, function( g ) suppressWarnings( as.integer( g$gate.number %||% NA ) ), integer( 1 ) )
    number <- max( 0L, numbers, na.rm = TRUE )

    # Population names from the top down to `key`.
    path.of <- function( key ) {
        path <- character( 0 )
        while ( has.value( key ) ) {
            k <- parse.population.key( key, by.name )
            path <- c( k[ 2L ], path )
            g <- by.name[[ k[ 1L ] ]]
            key <- if ( has.value( g$parent.gate ) ) population.key( g$parent.gate, g$parent.popul ) else ""
        }
        path
    }

    parents <- vapply( shapes, function( s ) s$parent %||% "", character( 1 ) )
    unknown <- setdiff( parents, c( "", known ) )
    if ( length( unknown ) )
        stop( sprintf( "Not a population of the model: %s.", paste( unknown, collapse = ", " ) ) )

    out <- list()
    bases <- character( 0 )
    paths <- list()
    for ( parent in unique( parents ) ) {
        groups <- list()
        single <- list()
        for ( s in shapes[ parents == parent ] ) {
            if ( s$kind != "quadrant" ) {
                single[[ length( single ) + 1L ]] <- drawn.piece( trimws( s$name ), s, exp )
                next
            }
            kept <- names( s$name )[ nzchar( trimws( s$name ) ) ]
            if ( length( kept ) == 0L ) stop( "Name at least one quadrant." )
            pieces <- lapply( kept, function( region ) {
                up <- c( substr( region, 2L, 2L ), substr( region, 4L, 4L ) ) == "+"
                drawn.piece( trimws( s$name[[ region ]] ),
                             list( kind = "rectangle", channels = s$channels, lower = ifelse( up, s$centre, NA ),
                                   upper = ifelse( up, NA, s$centre ) ), exp )
            } )
            attr( pieces, "layout" ) <- list( gate.type = "2dsep", sep = NA_integer_, regions = kept )
            groups[[ length( groups ) + 1L ]] <- pieces
        }
        names.drawn <- unlist( lapply( c( list( single ), groups ), function( g ) vapply( g, function( p ) p$pop$name, "" ) ) )
        if ( !all( nzchar( names.drawn ) ) )
            stop( "Every drawn population needs a name." )
        if ( anyDuplicated( names.drawn ) )
            stop( sprintf( "Two populations drawn on the same events are both named '%s'.",
                           names.drawn[ anyDuplicated( names.drawn ) ] ) )
        groups <- c( fj.group.siblings( single, merge.siblings ), groups )
        on <- if ( nzchar( parent ) ) parse.population.key( parent, by.name )
        for ( grp in groups ) {
            number <- number + 1L
            plan <- fj.plan.gate( grp )
            id <- paste0( "drawn", number )
            g <- fj.gate.def( grp, plan, id, on[ 1L ], if ( is.null( on ) ) "root" else on[ 2L ] )
            g$gate.number <- number
            g$template.original <- g$template
            if ( g$gate.type %in% ag.threshold.types )
                g$proposal.rule <- "fraction"
            else if ( g$gate.type == "free" )
                g$gate.param <- list( debris.axis = if ( length( exp$singlet.pair ) &&
                    identical( grp[[ 1L ]]$channels[ 2L ], exp$singlet.pair[ 1L ] ) ) "y" else "x" )
            g$source <- list( origin = "AutoGating", gating_source = "Drawn by hand" )
            out[[ id ]] <- g
            bases[ id ] <- fj.safe.name( paste( vapply( grp, function( p ) p$pop$name, "" ), collapse = " & " ) )
            paths[[ id ]] <- if ( nzchar( parent ) ) path.of( parent ) else character( 0 )
        }
    }
    final <- fj.final.names( bases, paths, names( by.name ) )
    for ( id in names( out ) ) {
        out[[ id ]]$name.group <- bases[[ id ]]
        out[[ id ]]$gate.name <- final[[ id ]]
    }
    unname( out )
}


#' Put a converted gate back to its drawn shapes
#'
#' @title Gate as Drawn
#'
#' @description
#' The gate with the shapes it was drawn or imported with
#' (\code{template.original}), its gate type and channels as before
#' \code{\link{convert.imported.gates}}.  Populations keep their present
#' names.
#'
#' @param gate.def Gate definition.
#'
#' @return Gate definition with algorithm "imported", or \code{NULL} when the
#'   gate was not drawn.
#'
#' @keywords internal
gate.as.drawn <- function( gate.def ) {
    template <- gate.def$template.original
    if ( !is.shape.boundary( template ) || length( template ) != length( gate.def$populations ) )
        return( NULL )
    now <- names( gate.def$populations )
    if ( setequal( now, names( template ) ) ) template <- template[ now ] else names( template ) <- now
    regions <- vapply( template, `[[`, character( 1 ), "region" )
    chans <- unlist( template[[ 1L ]]$shape.channels )
    type <- if ( all( regions %in% c( "below", "above" ) ) ) "1dsep"
        else if ( all( regions == "inside" ) ) ( if ( identical( gate.def$gate.type, "singlets" ) ) "singlets" else "free" )
        else "2dsep"
    k <- if ( type == "1dsep" && length( chans ) == 2L && identical( chans[ 2L ], gate.def$gate.marker.x ) ) 2L else 1L
    gate.def$gate.type <- type
    gate.def$gate.marker.x <- chans[ k ]
    gate.def[ "gate.marker.y" ] <- list( if ( length( chans ) == 2L ) chans[ 3L - k ] )
    gate.def$sep.axis <- if ( k == 2L ) "y" else "x"
    gate.def$algorithm <- "imported"
    axis <- gate.def$gate.param$debris.axis
    gate.def$gate.param <- json.object( if ( !is.null( axis ) ) list( debris.axis = axis ) )
    for ( p in now ) {
        gate.def$populations[[ p ]]$region <- regions[[ p ]]
        template[[ p ]]$label <- p
    }
    gate.def$template <- template
    gate.def
}


#' Add gates to a model
#'
#' @title Add Gates
#'
#' @param model Gating model.
#' @param gate.defs Gate definitions with names not in the model.
#'
#' @return The model with the gates after its own, applied with their stored
#'   boundary.
#'
#' @keywords internal
add.gates <- function( model, gate.defs ) {
    now <- names( gates.by.name( model$gate.definitions ) )
    new <- vapply( gate.defs, function( g ) g$gate.name, character( 1 ) )
    if ( any( new %in% now ) )
        stop( sprintf( "Gates already in the model: %s.", paste( intersect( new, now ), collapse = ", " ) ) )
    numbers <- vapply( model$gate.definitions, function( g )
        suppressWarnings( as.integer( g$gate.number %||% NA ) ), integer( 1 ) )
    first <- max( 0L, numbers, na.rm = TRUE )
    order.new <- order( vapply( gate.defs, function( g ) as.integer( g$gate.number %||% 0L ), integer( 1 ) ) )
    for ( i in seq_along( order.new ) )
        gate.defs[[ order.new[ i ] ]]$gate.number <- first + i
    model$gate.definitions <- c( model$gate.definitions, unname( gate.defs ) )
    for ( name in new )
        model$application$mode.per.gate[[ name ]] <- model$application$default.mode %||% "fixed"
    model
}
