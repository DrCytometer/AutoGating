# trend_figures.R
#
# Figures of the trend statistics (trend.statistics()):
#
#   volcano       the slope of each feature across, the evidence that its
#                 curve changes up; called features coloured by the direction
#                 of their change, open diamonds where only the curve and not
#                 the straight line passes.
#   trajectories  the fitted curve of every called feature as a row, scaled so
#                 that shapes rather than sizes are compared, grouped by shape
#                 pattern.
#   patterns      the curves of each pattern with their mean.
#   trend plot    one feature: every sample and the fitted curve with its 95%
#                 confidence band.
#   make-up       the populations of one gate as shares of their parent over
#                 the variable, with the observed samples underneath.


#' Text of the variable on an axis
#' @title Variable Label
#' @param settings Settings of a trend test.
#' @return Text.
#' @keywords internal
variable.label <- function( settings )
    if ( nzchar( settings$unit ) ) sprintf( "%s (%s)", settings$variable, settings$unit ) else settings$variable


#' What a slope is per
#' @title Slope Label
#' @param settings Settings of a trend test.
#' @return "per week", "per doubling of Day" or "per unit".
#' @keywords internal
slope.label <- function( settings ) {
    if ( settings$scale == "log2" ) return( sprintf( "per doubling of %s", settings$variable ) )
    unit <- trimws( settings$unit )
    if ( nchar( unit ) > 2L && grepl( "[^s]s$", unit ) ) unit <- sub( "s$", "", unit )
    paste( "per", if ( nzchar( unit ) ) unit else "unit" )
}


#' Axis of the variable
#' @title Variable Axis
#' @param settings Settings of a trend test.
#' @param ... Passed to the scale.
#' @return A \pkg{ggplot2} scale.
#' @importFrom ggplot2 scale_x_continuous
#' @keywords internal
variable.axis <- function( settings, ... ) {
    if ( settings$scale == "log2" )
        scale_x_continuous( trans = scales::trans_new( "log2.plus.1", function( v ) log2( v + 1 ), function( v ) 2^v - 1, domain = c( -1, Inf ),
                                                       breaks = function( l ) c( 0, 2^( 0:20 ) )[ c( 0, 2^( 0:20 ) ) <= max( l ) ] ), ... )
    else scale_x_continuous( ... )
}


#' Volcano plot of a trend test
#'
#' @title Trend Volcano Figure
#'
#' @param test Result of \code{\link{trend.test}}.
#' @param n.labels Called features labelled (smallest FDR first).
#'
#' @return A \pkg{ggplot2} object.
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_hline geom_vline geom_text
#' @importFrom ggplot2 scale_colour_manual scale_shape_manual scale_x_continuous
#' @importFrom ggplot2 scale_y_continuous expansion labs theme_bw theme element_blank
#'
#' @keywords internal
trend.volcano.figure <- function( test, n.labels = 10L ) {
    s <- test$settings
    d <- test$table[ is.finite( test$table$slope ) & is.finite( test$table$adj.P.Val ), , drop = FALSE ]
    if ( nrow( d ) == 0L ) return( NULL )
    d$display <- result.labels( d )
    d$neglog10p <- -log10( pmax( d$adj.P.Val, 1e-300 ) )
    d$significance <- factor( ifelse( !d$significant, "not called", ifelse( d$direction == "up", "rises", "falls" ) ),
                              levels = c( "rises", "falls", "not called" ) )
    d$shape <- factor( ifelse( d$significant & d$curve.only, "curve only", "slope" ), levels = c( "slope", "curve only" ) )
    sig <- utils::head( d[ d$significant, , drop = FALSE ][ order( d$adj.P.Val[ d$significant ] ), , drop = FALSE ], n.labels )
    limit <- max( abs( d$slope ) )
    fig <- ggplot( d, aes( x = slope, y = neglog10p, colour = significance ) ) +
        geom_vline( xintercept = 0, colour = "grey70" ) +
        geom_point( aes( shape = shape ), size = 2, alpha = 0.85, show.legend = TRUE ) +
        scale_colour_manual( values = c( rises = "#C0392B", falls = "#2E6FB7", `not called` = "grey65" ), name = NULL, drop = FALSE ) +
        scale_shape_manual( values = c( slope = 16, `curve only` = 5 ), name = NULL, drop = FALSE ) +
        scale_x_continuous( limits = c( -limit, limit ) * 1.05, expand = expansion( mult = 0.15 ) ) +
        scale_y_continuous( expand = expansion( mult = c( 0.03, 0.12 ) ) ) +
        labs( x = sprintf( "Slope%s (%s)", if ( s$interaction ) ": difference between the groups" else "", slope.label( s ) ),
              y = "-log10 false discovery rate of the curve" ) +
        theme_bw() + theme( panel.grid.minor = element_blank() )
    if ( s$call != "slope" )
        fig <- fig + geom_hline( yintercept = -log10( if ( s$call == "either" ) s$pval.threshold / 2 else s$pval.threshold ),
                                 linetype = "dashed", colour = "grey40" )
    if ( nrow( sig ) )
        fig <- fig + geom_text( data = sig, aes( label = display ), size = 2.8, vjust = -0.8, check_overlap = TRUE, show.legend = FALSE )
    fig
}


#' Fitted curves of the called features
#'
#' @title Trajectory Figure
#'
#' @param test Result of \code{\link{trend.test}} with patterns.
#' @param max.rows Most features shown (smallest FDR first).
#'
#' @return A \pkg{ggplot2} object with attribute features (from the lowest
#'   row up), or \code{NULL} when nothing is called.
#'
#' @importFrom ggplot2 ggplot aes geom_tile scale_fill_gradient2 facet_grid
#' @importFrom ggplot2 vars labs theme_bw theme element_blank element_text
#'
#' @keywords internal
trajectory.figure <- function( test, max.rows = 80L ) {
    tb <- test$table
    called <- which( tb$significant & rowSums( !is.finite( test$curves ) ) == 0 )
    if ( length( called ) == 0L ) return( NULL )
    called <- utils::head( called[ order( pmin( tb$adj.P.Val, tb$slope.adj.P.Val, na.rm = TRUE )[ called ] ) ], max.rows )
    names <- vapply( test$settings$patterns, `[[`, "", "name" )
    pattern <- match( tb$pattern[ called ], names, nomatch = length( names ) + 1L )
    called <- called[ order( pattern, tb$at.max[ called ], tb$at.min[ called ] ) ]
    z <- scaled.curves( test$curves[ called, , drop = FALSE ] )
    display <- make.unique( result.labels( tb )[ called ] )
    d <- data.frame( position = rep( seq_along( test$grid ), each = length( called ) ),
                     display = factor( rep( display, length( test$grid ) ), levels = rev( display ) ), value = as.vector( z ),
                     pattern = factor( rep( tb$pattern[ called ], length( test$grid ) ), levels = c( names, "" ) ) )
    at <- if ( length( test$grid ) <= 8L ) seq_along( test$grid ) else {
        ticks <- pretty( test$grid, 5L )
        unique( vapply( ticks[ ticks >= min( test$grid ) & ticks <= max( test$grid ) ], function( v ) which.min( abs( test$grid - v ) ), integer( 1 ) ) )
    }
    fig <- ggplot( d, aes( x = position, y = display, fill = value ) ) +
        geom_tile() +
        scale_fill_gradient2( low = "#2E6FB7", mid = "white", high = "#C0392B", midpoint = 0, name = "Scaled\ncurve" ) +
        scale_x_continuous( breaks = at, labels = format( signif( test$grid[ at ], 2 ) ), expand = c( 0, 0 ) ) +
        labs( x = variable.label( test$settings ), y = NULL ) +
        theme_bw() + theme( panel.grid = element_blank(), strip.text.y = element_text( angle = 0 ) )
    if ( length( names ) ) fig <- fig + facet_grid( rows = vars( pattern ), scales = "free_y", space = "free_y" )
    attr( fig, "features" ) <- rev( tb$feature[ called ] )
    fig
}


#' Curves of each shape pattern
#' @title Pattern Figure
#' @param test Result of \code{\link{trend.test}} with patterns.
#' @return A \pkg{ggplot2} object, or \code{NULL} without patterns.
#' @importFrom ggplot2 ggplot aes geom_line facet_wrap vars labs theme_bw theme element_blank
#' @keywords internal
pattern.figure <- function( test ) {
    p <- test$settings$patterns
    if ( length( p ) == 0L ) return( NULL )
    called <- which( nzchar( test$table$pattern ) )
    z <- scaled.curves( test$curves[ called, , drop = FALSE ] )
    title <- stats::setNames( vapply( p, function( q ) sprintf( "%s (%d)", q$name, q$n ), "" ), vapply( p, `[[`, "", "name" ) )
    lines <- data.frame( x = rep( test$grid, each = length( called ) ), value = as.vector( z ), feature = rep( called, length( test$grid ) ),
                         pattern = factor( rep( title[ test$table$pattern[ called ] ], length( test$grid ) ), levels = title ) )
    means <- do.call( rbind, lapply( p, function( q ) data.frame( x = test$grid, value = q$mean, pattern = factor( title[[ q$name ]], levels = title ) ) ) )
    ggplot( lines, aes( x = x, y = value ) ) +
        geom_line( aes( group = feature ), colour = "grey60", alpha = 0.5, linewidth = 0.4 ) +
        geom_line( data = means, colour = "#C0392B", linewidth = 1.1 ) +
        facet_wrap( vars( pattern ) ) + variable.axis( test$settings ) +
        labs( x = variable.label( test$settings ), y = "Scaled curve" ) +
        theme_bw() + theme( panel.grid.minor = element_blank() )
}


#' Test result of a trend as text
#' @title Trend P-value Text
#' @param test Result of \code{\link{trend.test}}, or \code{NULL}.
#' @param key Feature.
#' @return Text, "not tested" when it was not.
#' @keywords internal
trend.p.text <- function( test, key ) {
    r <- test$table[ match( key, test$table$feature ), ]
    if ( is.null( test ) || is.na( r$P.Value ) ) return( "not tested" )
    sprintf( "curve FDR = %.3g, slope FDR = %.3g, partial R-squared = %.2f%s\nslope %+.3g %s", r$adj.P.Val, r$slope.adj.P.Val, r$R2,
             if ( r$significant ) " *" else "", r$slope, slope.label( test$settings ) )
}


#' One feature against the variable
#'
#' @title Trend Plot
#'
#' @param trend Result of \code{\link{trend.statistics}}.
#' @param key Feature.
#' @param kind "frequencies", "counts" or "markers".
#' @param percent For frequencies: percentages of the parent, with the curve
#'   fitted to the log2 odds turned back into percentages.
#' @param line Add the straight line with the fitted slope.
#' @param title Title (default the label of the feature).
#'
#' @return A \pkg{ggplot2} object whose data have columns sample, x and
#'   value, or \code{NULL} when the feature was not tested.  With an
#'   interaction and paired samples the difference between the groups is the
#'   lower panel.
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_line geom_ribbon geom_hline
#' @importFrom ggplot2 scale_colour_manual scale_fill_manual facet_wrap vars
#' @importFrom ggplot2 labs theme_bw theme element_blank element_text
#'
#' @keywords internal
trend.plot <- function( trend, key, kind = "frequencies", percent = FALSE, line = FALSE, title = NULL ) {
    test <- trend[[ kind ]]
    i <- match( key, test$table$feature )
    if ( is.null( test ) || is.na( i ) ) return( NULL )
    s <- test$settings
    values <- switch( kind, frequencies = trend$frequency.data, counts = trend$count.data, markers = trend$marker.values )
    shown <- if ( percent ) function( y ) 100 / ( 1 + 2^-y ) else identity
    if ( percent && s$interaction && is.null( test$group.curves ) ) return( NULL )
    q <- stats::qt( 0.975, test$table$df2[ i ] )
    band <- function( curve, se, group, panel ) data.frame( x = test$grid, value = shown( curve ), low = shown( curve - q * se ),
                                                            high = shown( curve + q * se ), group = group, panel = panel, stringsAsFactors = FALSE )
    d <- data.frame( sample = s$samples, x = trend$time[ s$samples ], value = shown( values[ s$samples, key ] ),
                     group = trend$groups[ s$samples ], panel = "samples", stringsAsFactors = FALSE )
    if ( percent ) d$value <- trend$frequency.values[ s$samples, key ]
    d <- d[ is.finite( d$value ), , drop = FALSE ]
    levels <- s$group.levels
    several <- length( levels ) > 1L
    curves <- if ( !is.null( test$group.curves ) ) do.call( rbind, lapply( levels, function( g ) {
        b <- band( test$group.curves[[ g ]][ i, ], test$group.curve.se[[ g ]][ i, ], g, "samples" )
        span <- range( d$x[ d$group == g ] )
        b[ b$x >= span[ 1L ] - 1e-9 & b$x <= span[ 2L ] + 1e-9, , drop = FALSE ]
    } ) ) else band( test$curves[ i, ], test$curve.se[ i, ], if ( s$interaction ) "difference" else "all", if ( s$interaction ) "difference" else "samples" )
    difference <- s$interaction && is.null( test$group.curves )
    if ( difference && !is.null( trend$pairing ) ) {
        wide <- tapply( d$value, list( trend$pairing[ d$sample ], factor( d$group, levels ) ), mean )
        gap <- wide[ , 2L ] - wide[ , 1L ]
        gap <- gap[ is.finite( gap ) ]
        at <- tapply( d$x, trend$pairing[ d$sample ], mean )
        if ( length( gap ) ) d <- rbind( d, data.frame( sample = names( gap ), x = unname( at[ names( gap ) ] ), value = unname( gap ), group = "difference", panel = "difference" ) )
    }
    panels <- c( samples = "Samples", difference = sprintf( "%s minus %s", levels[ length( levels ) ], levels[ 1L ] ) )
    d$panel <- factor( panels[ d$panel ], levels = panels )
    curves$panel <- factor( panels[ curves$panel ], levels = panels )
    colours <- c( group.colours( levels ), all = "grey30", difference = "grey30" )
    fig <- ggplot( d, aes( x = x, y = value ) ) +
        geom_ribbon( data = curves, aes( ymin = low, ymax = high, fill = group ), alpha = 0.2, show.legend = FALSE ) +
        geom_line( data = curves, aes( colour = group ), linewidth = 1, show.legend = FALSE ) +
        geom_point( aes( colour = group ), size = 2, alpha = 0.85, show.legend = several ) +
        scale_colour_manual( values = colours, breaks = levels, name = NULL ) + scale_fill_manual( values = colours, guide = "none" ) +
        variable.axis( s )
    if ( line && !percent && !s$interaction ) {
        x <- trend.scale( d$x, s$scale )
        fig <- fig + geom_line( data = data.frame( x = test$grid, value = mean( d$value ) + test$table$slope[ i ] *
                                                       ( trend.scale( test$grid, s$scale ) - mean( x ) ) ), linetype = "dashed" )
    }
    if ( difference ) fig <- fig + facet_wrap( vars( panel ), ncol = 1L, scales = "free_y" )
    y.title <- if ( percent ) "% of parent" else
        switch( kind, markers = "Median (display scale)", counts = "log2 odds within the anchor", "log2 odds within the parent" )
    fig + labs( x = variable.label( s ), y = y.title, title = title %||% result.labels( test$table )[ i ],
                subtitle = trend.p.text( test, key ) ) +
        theme_bw() + theme( panel.grid.minor = element_blank(), legend.position = "bottom", plot.title = element_text( size = 11 ),
                            plot.subtitle = element_text( size = 9 ) )
}


#' Make-up of a gate over the variable
#'
#' @title Composition Figure
#'
#' @param composition Result of \code{\link{trend.composition}}.
#' @param settings Settings of the trend.
#' @param title Title.
#'
#' @return A \pkg{ggplot2} object: the fitted shares above, the samples in
#'   the order of the variable below.
#'
#' @importFrom ggplot2 ggplot aes geom_area geom_col facet_grid facet_wrap vars
#' @importFrom ggplot2 scale_fill_manual scale_y_continuous labs theme_bw theme
#' @importFrom ggplot2 element_blank
#'
#' @keywords internal
composition.figure <- function( composition, settings, title = NULL ) {
    parts <- unique( unlist( lapply( composition, `[[`, "parts" ) ) )
    fitted <- "Fitted share"
    observed <- "Samples, in order"
    # Samples are drawn as bars of equal width over the range of the grid.
    d <- do.call( rbind, lapply( names( composition ), function( g ) {
        cp <- composition[[ g ]]
        o <- order( cp$time )
        n <- length( o )
        grid <- trend.scale( cp$grid, settings$scale )
        width <- diff( range( grid ) ) / n
        centre <- min( grid ) + ( seq_len( n ) - 0.5 ) * width
        rbind( data.frame( x = rep( grid, each = length( cp$parts ) ), value = 100 * as.vector( cp$shares ), part = cp$parts, width = NA_real_,
                           group = g, panel = fitted ),
               data.frame( x = rep( centre, length( cp$parts ) ), value = 100 * as.vector( cp$observed[ o, ] ), part = rep( cp$parts, each = n ),
                           width = width, group = g, panel = observed ) )
    } ) )
    d$part <- factor( d$part, levels = parts )
    d$panel <- factor( d$panel, levels = c( fitted, observed ) )
    colours <- stats::setNames( grDevices::hcl.colors( length( parts ), "Set 2" ), parts )
    colours[ names( colours ) == "Other" ] <- "grey80"
    x <- if ( settings$scale == "log2" ) {
        top <- max( vapply( composition, function( cp ) max( cp$grid ), numeric( 1 ) ) )
        at <- c( 0, 2^( 0:20 ) )
        at <- at[ at <= top ]
        scale_x_continuous( breaks = log2( at + 1 ), labels = at, expand = c( 0, 0 ) )
    } else scale_x_continuous( expand = c( 0, 0 ) )
    ggplot( d, aes( x = x, y = value, fill = part ) ) +
        geom_area( data = d[ d$panel == fitted, ], position = "stack", colour = "white", linewidth = 0.2 ) +
        geom_col( data = d[ d$panel == observed, ], aes( width = width ), position = "stack" ) +
        facet_grid( rows = vars( panel ), cols = vars( group ), scales = "free_x" ) +
        scale_fill_manual( values = colours, name = NULL ) + x +
        scale_y_continuous( expand = c( 0, 0 ) ) +
        labs( x = variable.label( settings ), y = "% of parent", title = title ) +
        theme_bw() + theme( panel.grid = element_blank() )
}


#' Write the figures of trend statistics
#'
#' @title Write Trend Figures
#'
#' @description
#' For each kind of feature tested: the volcano plot, and when something is
#' called the trajectories, the shape patterns and the trend plots of the
#' strongest features (\code{trend_frequencies_volcano.png} and so on).
#'
#' @param trend Result of \code{\link{trend.statistics}}.
#' @param dir Output directory (created when missing).
#' @param resolution Dots per inch.
#' @param n.plots Most trend plots per kind.
#'
#' @return Character vector of the files written, invisibly.
#'
#' @export
write.trend.figures <- function( trend, dir, resolution = 150, n.plots = 12L ) {
    dir.create( dir, recursive = TRUE, showWarnings = FALSE )
    files <- character( 0 )
    save <- function( fig, name, width, height ) {
        if ( is.null( fig ) ) return( invisible() )
        file <- file.path( dir, name )
        ggplot2::ggsave( file, fig, device = ragg::agg_png, width = width, height = height, units = "in", dpi = resolution, limitsize = FALSE )
        files <<- c( files, file )
    }
    for ( kind in c( "frequencies", "counts", "markers" ) ) {
        test <- trend[[ kind ]]
        if ( is.null( test ) ) next
        name <- function( what ) sprintf( "trend_%s_%s.png", kind, what )
        n <- min( 80L, sum( test$table$significant ) )
        save( trend.volcano.figure( test ), name( "volcano" ), 7, 5 )
        save( trajectory.figure( test ), name( "trajectories" ), 9, 1.8 + 0.2 * n )
        k <- length( test$settings$patterns )
        save( pattern.figure( test ), name( "patterns" ), 2.6 * ceiling( sqrt( k ) ) + 0.8, 2.3 * ceiling( k / max( 1, ceiling( sqrt( k ) ) ) ) + 0.6 )
        best <- test$table[ test$table$significant, , drop = FALSE ]
        best <- utils::head( best$feature[ order( pmin( best$adj.P.Val, best$slope.adj.P.Val, na.rm = TRUE ) ) ], n.plots )
        for ( j in seq_along( best ) ) save( trend.plot( trend, best[ j ], kind ), name( sprintf( "plot_%02d", j ) ), 5, 4.4 )
    }
    invisible( files )
}
