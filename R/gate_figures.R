# gate_figures.R
#
# Figures of the gates as applied.  Each gate is drawn on the events of its
# parent population, coloured by how crowded each part of the plot is (blue
# sparse, red dense), with the thresholds or polygons that were used and,
# for each population, its label and its share of the parent.  A gate on a
# single channel with no second channel to view it against is drawn as a
# histogram.
#
# Axes are drawn on the display scale the gates are calculated on (0 to 1
# for the top of the instrument range), with tick labels in raw units:
#   - linear channels (scatter, time, linear fluorescence) get evenly spaced
#     ticks labelled with a K / M / G suffix, whatever the instrument range;
#   - logicle and log channels get decade ticks (0, 10^2, 10^3, and the
#     negative decades below zero); decades too close to a neighbour to
#     read are left as unlabelled ticks.
# The axis range of a channel comes from its panel type: "scatter" channels
# use ap$figure.limits$scatter.min/max, fluorescence channels
# ap$figure.limits$expr.min/max (raw units, converted through the channel's
# transform), the time channel its data range.  Events beyond the axis range
# are drawn on its edge, as FlowJo does.  When more than ag.axis.below of a
# channel's events lie below expr.min, its axis starts lower.
#
# Colour shows the rank of each event's density (a binned two-dimensional
# kernel density estimate over the plot), so the scale adapts to every plot
# rather than to the single densest point.
#
# Figures are drawn with base graphics: the events are rasterised onto the
# device pixels of the plot region, densest last, and drawn as one image.


#' Axis ticks of a channel
#'
#' @title Axis Ticks
#'
#' @description
#' Decade ticks for logicle and log transforms, evenly spaced ticks in raw
#' units for linear transforms and the identity; see the file header of
#' \code{gate_figures.R}.
#'
#' @param params Transform parameters of the channel (\code{NULL} or empty
#'   for the identity).
#' @param limits Display limits \code{c(lo, hi)}.
#' @param forward,inverse Raw to display and display to raw functions.
#' @param min.gap Smallest distance between labelled decades, as a fraction
#'   of the axis.
#'
#' @return List with \code{breaks} (display units), \code{labels}
#'   (character or expression vector, one per break) and \code{minor}
#'   (display units).
#'
#' @keywords internal
axis.ticks <- function( params, limits, forward, inverse, min.gap = 0.05 ) {
    id <- if ( length( params ) ) params$id else NULL
    inside <- function( v ) is.finite( v ) & v >= limits[ 1 ] - 1e-9 & v <= limits[ 2 ] + 1e-9

    if ( !is.null( id ) && id %in% c( 1L, 2L ) ) {
        t.top <- as.numeric( params$scale.t )
        k.max <- floor( log10( t.top ) )
        if ( id == 1L ) {
            k <- seq_len( k.max )
            raw <- c( 0, 10^rev( k ), -10^rev( k ) )
        } else {
            k.min <- ceiling( log10( t.top ) - as.numeric( params$log.m ) )
            raw <- 10^rev( seq( k.min, k.max ) )
        }
        pos <- suppressWarnings( forward( raw ) )
        keep <- inside( pos )
        raw <- raw[ keep ]
        pos <- pos[ keep ]
        gap <- min.gap * diff( limits )
        labelled <- logical( length( pos ) )
        for ( i in seq_along( pos ) )
            labelled[ i ] <- all( abs( pos[ i ] - pos[ labelled ] ) >= gap )
        decade.label <- function( v ) {
            if ( v == 0 ) return( "0" )
            sprintf( "%s10^%d", if ( v < 0 ) "-" else "", as.integer( round( log10( abs( v ) ) ) ) )
        }
        ord <- order( pos[ labelled ] )
        breaks <- pos[ labelled ][ ord ]
        labels <- parse( text = vapply( raw[ labelled ][ ord ], decade.label, character( 1 ) ) )
        k.all <- seq( if ( id == 1L ) 0L else k.min, k.max )
        minor.raw <- as.vector( outer( 2:9, 10^k.all ) )
        if ( id == 1L ) minor.raw <- c( minor.raw, -minor.raw )
        minor <- suppressWarnings( forward( minor.raw ) )
        minor <- sort( c( minor[ inside( minor ) ], pos[ !labelled ] ) )
        return( list( breaks = breaks, labels = labels, minor = minor ) )
    }

    raw.lim <- sort( inverse( limits ) )
    raw <- pretty( raw.lim, n = 5L )
    raw <- raw[ raw >= raw.lim[ 1 ] - 1e-9 * diff( raw.lim ) & raw <= raw.lim[ 2 ] + 1e-9 * diff( raw.lim ) ]
    big <- if ( length( raw ) ) max( abs( raw ) ) else 0
    e <- if ( big >= 1000 ) min( 12, 3 * floor( log10( big ) / 3 ) ) else 0
    suffix <- c( "", "K", "M", "G", "T" )[ e / 3 + 1 ]
    labels <- vapply( raw / 10^e, function( v )
        format( signif( v, 4 ), scientific = FALSE, drop0trailing = TRUE, trim = TRUE ), character( 1 ) )
    labels <- ifelse( raw == 0, "0", paste0( labels, suffix ) )
    step <- if ( length( raw ) > 1L ) diff( raw[ 1:2 ] ) else diff( raw.lim )
    minor.raw <- seq( min( raw ) - step / 2, max( raw ) + step / 2, by = step / 2 )
    minor <- forward( minor.raw )
    minor <- minor[ inside( minor ) ]
    list( breaks = forward( raw ), labels = labels, minor = minor )
}


# The share of events below the axis from which the axis is extended.
ag.axis.below <- 0.005

# The furthest below 0 on the display that the axis of a logicle scale starts.
ag.axis.room <- 0.1


#' Axes of the gate figures
#'
#' @title Figure Axes
#'
#' @description
#' Title, display limits and ticks of every channel, from the panel type
#' and transform of each channel (see the file header of
#' \code{gate_figures.R}).  A fluorescence axis starts below \code{expr.min}
#' when more than 0.5% of the events lie below it.  On a logicle scale it
#' starts no lower than 0 on the display, or 0.1 below that with such events:
#' a raw value can lie far to the left on a narrow scale.
#'
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @param ap Autogating parameter object (\code{figure.limits}).
#' @param data Event matrix, for the range of the time channel.
#'
#' @return Named list channel -> list(title, kind, limits, breaks, labels,
#'   minor); \code{kind} is "scatter", "time" or "fluorescence".
#'
#' @keywords internal
figure.axes <- function( fcs.setup, ap, data = fcs.setup$fcs.expr.data ) {
    panel <- fcs.setup$fcs.panel
    tr <- fcs.setup$ap
    lims <- ap$figure.limits
    titles <- fcs.setup$fcs.marker.label.figure
    identity.fn <- function( x ) x
    out <- list()
    for ( i in seq_len( nrow( panel ) ) ) {
        ch <- panel$antigen[ i ]
        if ( !( ch %in% colnames( data ) ) ) next
        type <- as.character( panel$type[ i ] )
        kind <- if ( type %in% c( "scatter", "time" ) ) type else "fluorescence"
        params <- tr$transform.params[[ ch ]]
        forward <- tr$transform[[ ch ]] %||% identity.fn
        inverse <- tr$transform.inv[[ ch ]] %||% identity.fn
        raw <- switch( kind,
                       scatter      = c( lims$scatter.min, lims$scatter.max ),
                       fluorescence = c( lims$expr.min, lims$expr.max ),
                       NULL )
        limits <- if ( length( raw ) == 2L ) sort( forward( raw ) ) else
            suppressWarnings( range( data[ , ch ], finite = TRUE ) )
        if ( !all( is.finite( limits ) ) || diff( limits ) <= 0 )
            limits <- c( 0, 1 )
        if ( kind == "fluorescence" ) {
            # A fixed raw value lies far to the left on a narrow scale, and so do dead cells.
            fitted <- identical( as.numeric( params$id ), 1 )
            if ( fitted && limits[ 2L ] > 0 ) limits[ 1L ] <- max( limits[ 1L ], 0 )
            x <- data[ is.finite( data[ , ch ] ), ch ]
            if ( length( x ) && mean( x < limits[ 1L ] ) > ag.axis.below )
                limits[ 1L ] <- max( stats::quantile( x, 0.001, names = FALSE ),
                                     if ( fitted ) -ag.axis.room else -Inf )
        }
        ticks <- axis.ticks( params, limits, forward, inverse )
        title <- if ( !is.null( titles ) && ch %in% names( titles ) ) titles[[ ch ]] else ch
        out[[ ch ]] <- c( list( title = title, kind = kind, limits = limits ), ticks )
    }
    out
}


#' Density of each event in a scatter plot
#'
#' @title Event Density
#'
#' @description
#' Binned two-dimensional kernel density estimate: events are counted on an
#' \code{n} by \code{n} grid over the plot and the counts smoothed with a
#' Gaussian kernel on each axis (standard deviation the normal-reference
#' bandwidth of \code{\link[MASS]{bandwidth.nrd}} / 4, as
#' \code{\link[MASS]{kde2d}}, times \code{bandwidth.factor}); each event
#' takes the density interpolated between the four nearest cell centres.
#'
#' @param x,y Event coordinates (inside the limits).
#' @param lim.x,lim.y Plot limits.
#' @param n Grid points per axis.
#' @param bandwidth.factor Multiplies the bandwidth.
#'
#' @return Numeric vector of densities (arbitrary units).
#'
#' @keywords internal
event.density <- function( x, y, lim.x, lim.y, n = 128L, bandwidth.factor = 1 ) {
    k <- length( x )
    if ( k < 3L )
        return( rep( 1, k ) )
    cell <- function( v, lim ) pmin( pmax( floor( ( v - lim[ 1 ] ) / diff( lim ) * n ) + 1L, 1L ), n )
    ix <- cell( x, lim.x )
    iy <- cell( y, lim.y )
    counts <- matrix( tabulate( ix + n * ( iy - 1L ), n * n ), n, n )
    smoother <- function( v, lim ) {
        h <- MASS::bandwidth.nrd( v ) / 4
        if ( !is.finite( h ) || h <= 0 ) h <- diff( lim ) / 100
        sd.cells <- max( h * bandwidth.factor / diff( lim ) * n, 0.5 )
        g <- seq_len( n )
        stats::dnorm( outer( g, g, "-" ), sd = sd.cells )
    }
    z <- smoother( x, lim.x ) %*% counts %*% t( smoother( y, lim.y ) )
    corner <- function( v, lim ) {
        u <- ( v - lim[ 1 ] ) / diff( lim ) * n + 0.5
        i <- pmin( pmax( floor( u ), 1L ), n - 1L )
        list( i = i, w = pmin( pmax( u - i, 0 ), 1 ) )
    }
    cx <- corner( x, lim.x )
    cy <- corner( y, lim.y )
    ( 1 - cx$w ) * ( 1 - cy$w ) * z[ cbind( cx$i, cy$i ) ] +
        cx$w * ( 1 - cy$w ) * z[ cbind( cx$i + 1L, cy$i ) ] +
        ( 1 - cx$w ) * cy$w * z[ cbind( cx$i, cy$i + 1L ) ] +
        cx$w * cy$w * z[ cbind( cx$i + 1L, cy$i + 1L ) ]
}


#' Channels a gate is drawn on
#'
#' @title Figure Channels
#'
#' @param gate.def Effective gate definition.
#' @param boundary Boundary entries of the gate.
#'
#' @return Character vector: x channel, then y channel (absent for a
#'   histogram).
#'
#' @keywords internal
figure.channels <- function( gate.def, boundary ) {
    if ( is.shape.boundary( boundary ) ) {
        ch <- unlist( boundary[[ 1L ]]$shape.channels )
        return( ch[ vapply( ch, has.value, logical( 1 ) ) ] )
    }
    if ( identical( gate.type.of( gate.def ), "1dsep" ) ) {
        sep <- gate.def$gate.marker.x
        view <- gate.def$gate.marker.y
        if ( !has.value( view ) ) return( sep )
        return( if ( separation.axis( gate.def ) == "y" ) c( view, sep ) else c( sep, view ) )
    }
    gate.channels( gate.def )
}


#' Lines, outlines and labels of a gate figure
#'
#' @title Gate Annotations
#'
#' @description
#' Thresholds become lines across the plot (a sloped threshold a path
#' along its curve); polygons and drawn shapes become outlines.  Each population label shows its share of the parent:
#' threshold populations are labelled in the outer corner of their region
#' (for three quadrants, the corner opposite the missing one), polygon
#' populations above their outline (below it when the outline reaches the
#' top of the plot).  A free gate's polygon is drawn once; a population
#' with region "outside" is labelled in a plot corner the polygon leaves
#' out.  Outlines that replace the thresholds in some tissues
#' (\code{\link{add.tissue.outlines}}) are drawn with the name of the tissue
#' where several are shown, and so are the cuts of the macrophage gate in single
#' tissues (\code{\link{add.tissue.cuts}}) when events of several tissues are drawn.
#'
#' @param gate.def Effective gate definition.
#' @param boundary Boundary entries as applied (with \code{fraction}).
#' @param chans Channels drawn (\code{\link{figure.channels}}).
#' @param lim.x,lim.y Plot limits (\code{lim.y} \code{NULL} for a
#'   histogram).
#' @param tissue Tissues of the events drawn (\code{\link{sample.tissue}}), or
#'   \code{NULL} when not known.
#'
#' @return List with \code{lines} (\code{data.frame} axis, at),
#'   \code{paths} (\code{data.frame} x, y, group) and \code{labels}
#'   (\code{data.frame} x, y, text, hjust, vjust).
#'
#' @keywords internal
gate.annotations <- function( gate.def, boundary, chans, lim.x, lim.y = NULL, tissue = NULL ) {
    histogram <- length( chans ) < 2L
    inset.x <- 0.02 * diff( lim.x )
    inset.y <- if ( histogram ) 0 else 0.02 * diff( lim.y )
    clamp <- function( v, lim ) pmin( pmax( v, lim[ 1 ] ), lim[ 2 ] )
    lines <- data.frame( axis = character( 0 ), at = numeric( 0 ), stringsAsFactors = FALSE )
    paths <- data.frame( x = numeric( 0 ), y = numeric( 0 ), group = character( 0 ),
                         stringsAsFactors = FALSE )
    labels <- data.frame( x = numeric( 0 ), y = numeric( 0 ), text = character( 0 ),
                          hjust = numeric( 0 ), vjust = numeric( 0 ), stringsAsFactors = FALSE )
    add.line <- function( axis, at, lim ) if ( is.finite( at ) )
        lines[ nrow( lines ) + 1L, ] <<- list( axis, clamp( at, lim ) )
    add.path <- function( x, y, group )
        paths <<- rbind( paths, data.frame( x = x, y = y, group = group, stringsAsFactors = FALSE ) )
    add.label <- function( p, x, y, hjust, vjust ) {
        lab <- gate.def$populations[[ p ]]$label
        if ( !has.value( lab ) ) lab <- p
        f <- boundary[[ p ]]$fraction
        text <- if ( is.numeric( f ) && length( f ) == 1L && is.finite( f ) )
            sprintf( "%s\n%.1f%%", lab, 100 * f ) else lab
        labels[ nrow( labels ) + 1L, ] <<- list( x, y, text, hjust, vjust )
    }
    top.y <- if ( histogram ) Inf else lim.y[ 2 ] - inset.y
    top.vjust <- if ( histogram ) 1.2 else 1
    outline.label <- function( p, poly ) {
        if ( histogram ) return( invisible() )
        poly <- cbind( clamp( poly[ , 1 ], lim.x ), clamp( poly[ , 2 ], lim.y ) )       # the part in view
        top <- max( poly[ , 2 ] )
        x <- mean( range( poly[ , 1 ] ) )
        if ( top + 0.12 * diff( lim.y ) < lim.y[ 2 ] )
            add.label( p, x, top + inset.y, 0.5, 0 )
        else
            add.label( p, x, max( min( poly[ , 2 ] ) - inset.y, lim.y[ 1 ] + inset.y ), 0.5,
                       if ( min( poly[ , 2 ] ) - inset.y > lim.y[ 1 ] + inset.y ) 1 else 0 )
    }

    corner.label <- function( p, poly ) {
        cx <- rep( c( lim.x[ 1 ] + inset.x, lim.x[ 2 ] - inset.x ), 2L )
        cy <- rep( c( lim.y[ 1 ] + inset.y, lim.y[ 2 ] - inset.y ), each = 2L )
        free <- if ( is.matrix( poly ) && nrow( poly ) >= 3L ) !inside.polygon( cx, cy, poly )
                else rep( TRUE, 4L )
        k <- if ( any( free ) ) which( free )[ 1L ] else 1L
        add.label( p, cx[ k ], cy[ k ], if ( k %in% c( 1L, 3L ) ) 0 else 1, if ( k <= 2L ) 0 else 1 )
    }

    if ( is.shape.boundary( boundary ) || !( gate.type.of( gate.def ) %in% ag.threshold.types ) ) {
        regions <- if ( is.shape.boundary( boundary ) ) character( 0 )
                   else population.regions( gate.def, boundary )
        outside <- names( regions )[ regions == "outside" ]
        outline.drawn <- any( !( names( boundary ) %in% outside ) )
        for ( p in names( boundary ) ) {
            e <- boundary[[ p ]]
            if ( histogram && length( e$range ) == 2L ) {
                for ( v in e$range ) add.line( "x", v, lim.x )
                add.label( p, clamp( mean( e$range ), lim.x ), top.y, 0.5, top.vjust )
                next
            }
            poly <- e$boundary
            if ( !histogram && p %in% outside ) {
                corner.label( p, poly )
                if ( outline.drawn ) next
                outline.drawn <- TRUE
                if ( is.matrix( poly ) && nrow( poly ) >= 2L ) {
                    if ( any( poly[ 1, ] != poly[ nrow( poly ), ] ) ) poly <- rbind( poly, poly[ 1, ] )
                    add.path( poly[ , 1 ], poly[ , 2 ], p )
                }
                next
            }
            if ( histogram || !is.matrix( poly ) || nrow( poly ) < 2L ) next
            if ( any( poly[ 1, ] != poly[ nrow( poly ), ] ) ) poly <- rbind( poly, poly[ 1, ] )
            paths <- rbind( paths, data.frame( x = poly[ , 1 ], y = poly[ , 2 ],
                                               group = p, stringsAsFactors = FALSE ) )
            outline.label( p, poly )
        }
        return( list( lines = lines, paths = paths, labels = labels ) )
    }

    first <- boundary[[ 1L ]]
    regions <- population.regions( gate.def, boundary )
    if ( identical( gate.type.of( gate.def ), "1dsep" ) ) {
        t <- first$threshold.x
        if ( !has.value( t ) ) return( list( lines = lines, paths = paths, labels = labels ) )
        on.y <- !histogram && separation.axis( gate.def ) == "y"
        knots <- if ( histogram ) NULL else entry.curve( first, "x" )
        if ( !is.null( knots ) ) {
            cp <- curve.points( knots, if ( on.y ) lim.x[ 1 ] else lim.y[ 1 ],
                                if ( on.y ) lim.x[ 2 ] else lim.y[ 2 ] )
            add.path( if ( on.y ) cp$c else cp$t, if ( on.y ) cp$t else cp$c, "threshold.x" )
        } else if ( on.y ) add.line( "y", t, lim.y ) else add.line( "x", t, lim.x )
        for ( p in names( boundary ) ) {
            below <- identical( regions[ p ][[ 1 ]], "below" )
            if ( on.y )
                add.label( p, lim.x[ 2 ] - inset.x,
                           if ( below ) lim.y[ 1 ] + inset.y else lim.y[ 2 ] - inset.y,
                           1, if ( below ) 0 else 1 )
            else
                add.label( p, if ( below ) lim.x[ 1 ] + inset.x else lim.x[ 2 ] - inset.x,
                           top.y, if ( below ) 0 else 1, top.vjust )
        }
        return( list( lines = lines, paths = paths, labels = labels ) )
    }

    tx <- first$threshold.x
    ty <- first$threshold.y
    kx <- entry.curve( first, "x" )
    ky <- entry.curve( first, "y" )
    # Populations of a gate share their outlines, so each is drawn once.
    outlined <- Filter( function( p ) length( boundary[[ p ]]$outlines ) > 0L, names( boundary ) )
    outlines <- if ( length( outlined ) ) boundary[[ outlined[ 1L ] ]]$outlines
    if ( length( tissue ) ) outlines <- Filter( function( o ) o$tissue %in% c( tissue, ag.every.tissue ), outlines )
    for ( o in outlines ) {
        poly <- rbind( o$boundary, o$boundary[ 1L, ] )
        add.path( poly[ , 1 ], poly[ , 2 ], paste( "outline", o$tissue ) )
        if ( length( outlines ) > 1L && nzchar( o$tissue ) )
            labels[ nrow( labels ) + 1L, ] <- list( clamp( max( poly[ , 1 ] ), lim.x ), clamp( max( poly[ , 2 ] ), lim.y ), o$tissue, 0, 0 )
    }
    for ( cut in first$tissue.cuts ) {
        at <- match( chans, c( cut$channel.x, cut$channel.y ) )
        if ( anyNA( at ) || length( tissue ) && !( cut$tissue %in% tissue ) ) next
        from <- c( cut$threshold.x, cut$threshold.y %||% -Inf )[ at ]
        from <- pmax( from, c( lim.x[ 1L ], lim.y[ 1L ] ) )
        add.path( c( from[ 1L ], from[ 1L ], lim.x[ 2L ] ), c( lim.y[ 2L ], from[ 2L ], from[ 2L ] ), paste( "cuts", cut$tissue ) )
        labels[ nrow( labels ) + 1L, ] <- list( clamp( from[[ 1L ]], lim.x ), clamp( from[[ 2L ]], lim.y ), cut$tissue, 0, 0 )
    }
    everywhere <- length( outlines ) == 1L && outlines[[ 1L ]]$tissue == ag.every.tissue
    if ( ( everywhere || length( tissue ) && length( outlines ) == length( tissue ) ) && length( outlined ) == length( boundary ) ) {
        for ( p in outlined ) outline.label( p, outlines[[ 1L ]]$boundary )
        return( list( lines = lines, paths = paths, labels = labels ) )
    }
    if ( !is.null( kx ) ) {
        cp <- curve.points( kx, lim.y[ 1 ], lim.y[ 2 ] )
        add.path( cp$t, cp$c, "threshold.x" )
    } else if ( has.value( tx ) ) add.line( "x", tx, lim.x )
    if ( !is.null( ky ) ) {
        cp <- curve.points( ky, lim.x[ 1 ], lim.x[ 2 ] )
        add.path( cp$c, cp$t, "threshold.y" )
    } else if ( has.value( ty ) ) add.line( "y", ty, lim.y )
    flip <- function( s ) if ( s == "-" ) "+" else "-"
    for ( p in names( boundary ) ) {
        q <- region.quadrants( regions[ p ][[ 1 ]] )
        if ( length( q ) == 0L ) next
        if ( length( q ) == 3L ) {
            m <- setdiff( ag.quadrant.regions, q )
            q <- sprintf( "x%sy%s", flip( substr( m, 2L, 2L ) ), flip( substr( m, 4L, 4L ) ) )
        }
        sx <- substr( q[ 1 ], 2L, 2L )
        sy <- substr( q[ 1 ], 4L, 4L )
        add.label( p, if ( sx == "-" ) lim.x[ 1 ] + inset.x else lim.x[ 2 ] - inset.x,
                   if ( sy == "-" ) lim.y[ 1 ] + inset.y else lim.y[ 2 ] - inset.y,
                   if ( sx == "-" ) 0 else 1, if ( sy == "-" ) 0 else 1 )
    }
    list( lines = lines, paths = paths, labels = labels )
}


#' Figure of one gate
#'
#' @title Gate Figure
#'
#' @description
#' Collects what is drawn of a gate on its parent population's events as
#' applied in a gating result; see the file header of
#' \code{gate_figures.R}.  At most \code{ap$figure.max.events} events are
#' drawn (a seeded subsample, the caller's random number stream is left as
#' it was).  Printing the figure draws it on the current device.
#'
#' @param gate.def Gate definition (a replicate gate is drawn with its
#'   origin's channels; see \code{\link{effective.gate.def}}).
#' @param result Gating result (\code{\link{run.gating}}).
#' @param data Event matrix the result refers to.
#' @param axes Figure axes (\code{\link{figure.axes}}).
#' @param ap Autogating parameter object (\code{figure.*},
#'   \code{density.grid.n}, \code{bandwidth.factor}).
#' @param title Optional text put before the gate name (e.g. the sample).
#' @param seed Seed of the subsample.
#'
#' @return An \code{ag.gate.figure} object (drawn by its \code{print}
#'   method), or \code{NULL} when the gate was not applied or a channel has
#'   no axis.
#'
#' @export
gate.figure <- function( gate.def, result, data, axes, ap, title = NULL, seed = 0L ) {
    name <- gate.def$gate.name
    boundary <- result$boundaries[[ name ]]
    rows <- result$parent.events[[ name ]]
    if ( length( boundary ) == 0L || is.null( rows ) )
        return( NULL )
    local <- gate.in.tissue( gate.def, boundary, result$tissue )
    if ( !is.null( local ) && all( gate.channels( local$gate.def ) %in% colnames( data ) ) ) {
        gate.def <- local$gate.def
        boundary <- local$boundary
    }
    chans <- figure.channels( gate.def, boundary )
    if ( length( chans ) == 0L || !all( chans %in% names( axes ) ) || !all( chans %in% colnames( data ) ) )
        return( NULL )
    histogram <- length( chans ) < 2L
    ax <- axes[[ chans[ 1 ] ]]
    ay <- if ( histogram ) NULL else axes[[ chans[ 2 ] ]]

    n.max <- as.integer( ap$figure.max.events %||% 500000L )
    if ( length( rows ) > n.max )
        rows <- sort( rows[ seeded.call( seed, function() sample.int( length( rows ), n.max ) ) ] )
    squish <- function( v, lim ) {
        v[ !is.finite( v ) ] <- lim[ 1 ]
        pmin( pmax( v, lim[ 1 ] ), lim[ 2 ] )
    }
    x <- squish( data[ rows, chans[ 1 ] ], ax$limits )
    y <- z <- NULL
    point.size <- NA_real_
    if ( !histogram ) {
        y <- squish( data[ rows, chans[ 2 ] ], ay$limits )
        z <- event.density( x, y, ax$limits, ay$limits, n = as.integer( ap$density.grid.n %||% 128L ),
                            bandwidth.factor = ap$bandwidth.factor %||% 1 )
        z <- if ( length( z ) ) rank( z ) / length( z ) else z
        o <- order( z )
        x <- x[ o ]
        y <- y[ o ]
        z <- z[ o ]
        # Sparse populations: points grow up to 3 times figure.point.size,
        # as sqrt( 20000 / events drawn ), so a few hundred events stay visible.
        point.size <- ( ap$figure.point.size %||% 1 ) * min( 3, max( 1, sqrt( 20000 / max( length( x ), 1L ) ) ) )
    }

    parent <- if ( has.value( gate.def$parent.gate ) )
        sprintf( "%s/%s", gate.def$parent.gate, gate.def$parent.popul %||% "" ) else "all events"
    status <- result$status[[ name ]]
    sub <- sprintf( "Parent %s, %s events", parent,
                    format( length( result$parent.events[[ name ]] ), big.mark = "," ) )
    if ( has.value( status$source ) ) sub <- paste0( sub, "; boundary ", status$source )
    if ( has.value( status$flag ) )
        sub <- paste0( sub, "; flagged ", status$flag,
                       if ( nzchar( status$message %||% "" ) ) paste0( ": ", status$message ) else "" )
    text.size <- ap$figure.text.size %||% 11
    wrap <- function( s, size ) strwrap( s, width = max( 20L, floor( 0.8 * 72 * ( ap$figure.width %||% 6 ) /
                                                                   ( 0.6 * size ) ) ) )

    structure( list(
        histogram  = histogram,
        x = x, y = y, z = z,
        ax = ax, ay = ay,
        annotations = gate.annotations( gate.def, boundary, chans, ax$limits, ay$limits, result$tissue ),
        title      = wrap( if ( is.null( title ) ) name else paste0( title, ": ", name ), 1.2 * text.size ),
        subtitle   = wrap( sub, 0.75 * text.size ),
        point.size = point.size,
        text.size  = text.size,
        label.size = ap$figure.label.size %||% 3.5,
        label.alpha = ap$figure.label.alpha %||% 0.7
    ), class = "ag.gate.figure" )
}


#' Draw a gate figure
#'
#' @title Print Gate Figure
#'
#' @description
#' Draws a figure made by \code{\link{gate.figure}} on the current device
#' with base graphics.  Events are rasterised onto the device pixels of the
#' plot region in order of increasing density, so each pixel shows the
#' densest event drawn on it; a point covers the pixels within half its
#' size of its centre.  The device is left with the plot region's
#' coordinates, so locations on the figure (e.g. clicks) read in display
#' units.
#'
#' @param x An \code{ag.gate.figure} object.
#' @param ... Ignored.
#'
#' @return \code{x}, invisibly.
#'
#' @importFrom graphics par plot.new plot.window rasterImage rect abline lines
#' @importFrom graphics text strwidth strheight axis box mtext
#' @importFrom grDevices dev.size colorRampPalette as.raster
#'
#' @export
print.ag.gate.figure <- function( x, ... ) {
    fig <- x
    pt.per.mm <- 72.27 / 25.4
    lwd.mm <- function( mm ) mm * pt.per.mm
    n.title <- length( fig$title )
    n.sub <- length( fig$subtitle )
    sub.base <- 0.5
    title.base <- sub.base + 0.75 * n.sub + 0.35
    par( ps = fig$text.size, mar = c( 3.1, 4.2, title.base + 1.2 * n.title + 0.3, 1 ),
         pty = "s", las = 1, mgp = c( 2, 0.5, 0 ), tcl = -0.3, xpd = FALSE, lheight = 0.9 )
    plot.new()

    ax <- fig$ax
    pad <- function( lim ) lim + c( -0.01, 0.01 ) * diff( lim )
    xlim <- pad( ax$limits )
    if ( fig$histogram ) {
        breaks <- seq( ax$limits[ 1 ], ax$limits[ 2 ], length.out = 129L )
        counts <- if ( length( fig$x ) )
            tabulate( findInterval( fig$x, breaks, rightmost.closed = TRUE, all.inside = TRUE ), 128L )
        else integer( 128L )
        ylim <- c( 0, if ( any( counts > 0 ) ) 1.12 * max( counts ) else 1 )
        plot.window( xlim, ylim, xaxs = "i", yaxs = "i" )
        rect( breaks[ -129L ], 0, breaks[ -1L ], counts, col = "grey55", border = "grey55", lwd = 0.5 )
    } else {
        ay <- fig$ay
        ylim <- pad( ay$limits )
        plot.window( xlim, ylim, xaxs = "i", yaxs = "i" )
        if ( length( fig$x ) ) {
            usr <- par( "usr" )
            px <- dev.size( "px" ) * par( "pin" ) / par( "din" )
            w <- max( 1L, round( px[ 1 ] ) )
            h <- max( 1L, round( px[ 2 ] ) )
            col <- pmin( pmax( floor( ( fig$x - usr[ 1 ] ) / ( usr[ 2 ] - usr[ 1 ] ) * w ), 0 ), w - 1 )
            row <- pmin( pmax( floor( ( usr[ 4 ] - fig$y ) / ( usr[ 4 ] - usr[ 3 ] ) * h ), 0 ), h - 1 )
            img <- rep( NA_real_, w * h )
            img[ col * h + row + 1 ] <- fig$z
            img <- matrix( img, h, w )
            r <- fig$point.size / 2 + 0.5
            k <- floor( r )
            if ( k >= 1L ) {
                out <- img
                for ( dx in -k:k ) for ( dy in -k:k ) {
                    if ( ( dx == 0 && dy == 0 ) || dx^2 + dy^2 >= r^2 ) next
                    shifted <- matrix( NA_real_, h, w )
                    rs <- max( 1, 1 + dy ):min( h, h + dy )
                    cs <- max( 1, 1 + dx ):min( w, w + dx )
                    shifted[ rs, cs ] <- img[ rs - dy, cs - dx ]
                    out <- pmax( out, shifted, na.rm = TRUE )
                }
                img <- out
            }
            palette <- colorRampPalette( c( "#0000FF", "#00FFFF", "#00FF00", "#FFFF00", "#FF0000" ),
                                         space = "Lab" )( 256L )
            colours <- matrix( "transparent", h, w )
            on <- !is.na( img )
            colours[ on ] <- palette[ pmin( 256L, floor( img[ on ] * 255 ) + 1L ) ]
            rasterImage( as.raster( colours ), usr[ 1 ], usr[ 3 ], usr[ 2 ], usr[ 4 ], interpolate = FALSE )
        }
    }

    ann <- fig$annotations
    lwd <- lwd.mm( 0.6 )
    if ( nrow( ann$lines ) ) {
        abline( v = ann$lines$at[ ann$lines$axis == "x" ], lwd = lwd )
        abline( h = ann$lines$at[ ann$lines$axis == "y" ], lwd = lwd )
    }
    for ( g in unique( ann$paths$group ) ) {
        p <- ann$paths[ ann$paths$group == g, , drop = FALSE ]
        lines( p$x, p$y, lwd = lwd )
    }
    if ( nrow( ann$labels ) ) {
        cex <- fig$label.size * pt.per.mm / fig$text.size
        fill <- sprintf( "#FFFFFF%02X", as.integer( round( 255 * fig$label.alpha ) ) )
        usr <- par( "usr" )
        for ( i in seq_len( nrow( ann$labels ) ) ) {
            l <- ann$labels[ i, ]
            y.at <- if ( is.finite( l$y ) ) l$y else usr[ 4 ]
            pad.x <- 0.5 * strwidth( "m", cex = cex )
            pad.y <- 0.35 * strheight( "M", cex = cex )
            bw <- strwidth( l$text, cex = cex ) + 2 * pad.x
            bh <- strheight( l$text, cex = cex ) + 2 * pad.y
            x0 <- l$x - l$hjust * bw
            y0 <- y.at - l$vjust * bh
            rect( x0, y0, x0 + bw, y0 + bh, col = fill, border = "black", lwd = lwd.mm( 0.25 ) )
            text( x0 + pad.x + l$hjust * ( bw - 2 * pad.x ), y0 + bh / 2, l$text, cex = cex,
                  adj = c( l$hjust, 0.5 ) )
        }
    }

    tick.axis <- function( side, a ) {
        if ( length( a$minor ) )
            axis( side, at = a$minor, labels = FALSE, tcl = -0.15, lwd = 0, lwd.ticks = 0.8, col.ticks = "grey20" )
        axis( side, at = a$breaks, labels = a$labels, lwd = 0, lwd.ticks = 0.8, col.ticks = "grey20",
              col.axis = "grey30", cex.axis = 0.8 )
    }
    tick.axis( 1, ax )
    mtext( ax$title, side = 1, line = 1.9 )
    if ( fig$histogram ) {
        axis( 2, lwd = 0, lwd.ticks = 0.8, col.ticks = "grey20", col.axis = "grey30", cex.axis = 0.8 )
        mtext( "Events", side = 2, line = 3, las = 0 )
    } else {
        tick.axis( 2, ay )
        mtext( ay$title, side = 2, line = 3, las = 0 )
    }
    box( col = "grey20", lwd = 0.8 )

    for ( i in seq_len( n.sub ) )
        mtext( fig$subtitle[ i ], side = 3, line = sub.base + 0.75 * ( n.sub - i ), adj = 0, cex = 0.75 )
    for ( i in seq_len( n.title ) )
        mtext( fig$title[ i ], side = 3, line = title.base + 1.2 * ( n.title - i ), adj = 0, cex = 1.2 )
    invisible( x )
}


#' Write a figure of every gate
#'
#' @title Write Gate Figures
#'
#' @description
#' One PNG per applied gate (\code{\link{gate.figure}}), named by gate
#' number and gate name, written with \pkg{ragg}; gates with \code{figure = FALSE}
#' are skipped.
#'
#' @param gate.defs List of gate definitions.
#' @param result Gating result (\code{\link{run.gating}}).
#' @param data Event matrix the result refers to.
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}
#'   (panel types, transforms and axis titles).
#' @param ap Autogating parameter object (\code{figure.*}).
#' @param dir Output directory (created when missing).
#' @param title Optional text put before each gate name.
#' @param seed Seed of the event subsamples.
#'
#' @return Character vector of the files written, invisibly.
#'
#' @importFrom grDevices dev.off
#'
#' @export
write.gate.figures <- function( gate.defs, result, data, fcs.setup, ap, dir, title = NULL,
                                seed = ap$seed %||% 0L ) {
    axes <- figure.axes( fcs.setup, ap, data )
    by.name <- gates.by.name( gate.defs )
    dir.create( dir, recursive = TRUE, showWarnings = FALSE )
    width <- as.integer( ap$gate.number.width %||% 3L )
    files <- character( 0 )
    ordered <- ordered.gate.defs( gate.defs )
    for ( i in seq_along( ordered ) ) {
        g <- ordered[[ i ]]
        if ( isFALSE( g$figure ) ) next
        fig <- gate.figure( effective.gate.def( g, by.name ), result, data, axes, ap,
                            title = title, seed = seed )
        if ( is.null( fig ) ) next
        number <- if ( has.value( g$gate.number ) ) as.integer( g$gate.number ) else i
        file <- file.path( dir, sprintf( "%0*d_%s.png", width, number,
                                         gsub( "[^A-Za-z0-9._+-]+", "_", g$gate.name ) ) )
        ragg::agg_png( file, width = ap$figure.width %||% 6, height = ap$figure.height %||% 6,
                       units = "in", res = ap$figure.resolution %||% 150 )
        tryCatch( print( fig ), finally = dev.off() )
        files <- c( files, file )
    }
    invisible( files )
}
