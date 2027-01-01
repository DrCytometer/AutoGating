# population_figures.R
#
# One population compared between groups of samples: for each group, the
# events of the parent population pooled over the group's samples, drawn
# with the stored boundary of the gate and the share of the pooled events in
# each population; and a dot and violin plot of the value of every sample.
#
# In the dot and violin plot each dot is a sample, the shape behind the dots
# shows how the values spread (a smoothed density, drawn from three samples
# up) and the bar is the median.  Dots are spread sideways within the violin
# in a fixed order, so a figure drawn twice is the same.


group.palette <- c( "#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377", "#BBBBBB" )


#' Colours of groups
#' @title Group Colours
#' @param groups Group names in order.
#' @return Named character vector.
#' @keywords internal
group.colours <- function( groups )
    stats::setNames( rep_len( group.palette, length( groups ) ), groups )


#' Value of a population in each sample
#'
#' @title Population Values
#'
#' @param gating Result of \code{\link{run.autogating}}.
#' @param key Population key.
#' @param samples Samples.
#' @param measure "percent" (of the parent population, or of the statistics
#'   parent) or "events".
#' @param use.stats.parent Use the statistics parent when there is one.
#'
#' @return Numeric vector named by sample; \code{NA} where the value cannot
#'   be measured.
#'
#' @keywords internal
population.values <- function( gating, key, samples, measure = "percent", use.stats.parent = TRUE ) {
    pt <- gating$population.table
    pt <- pt[ pt$key == key, , drop = FALSE ]
    row <- match( samples, pt$sample )
    n <- as.numeric( pt$n.events[ row ] )
    if ( identical( measure, "events" ) ) return( stats::setNames( n, samples ) )
    use.sp <- use.stats.parent & !is.na( pt$n.stats.parent[ row ] )
    d <- as.numeric( ifelse( use.sp, pt$n.stats.parent[ row ], pt$n.parent[ row ] ) )
    d[ use.stats.parent & as.logical( pt$stats.parent.missing[ row ] ) %in% TRUE ] <- NA_real_
    stats::setNames( ifelse( !is.na( d ) & d > 0, 100 * n / d, NA_real_ ), samples )
}


#' Sideways positions of dots in a violin
#' @title Dot Spread
#' @param v Values of one group.
#' @param width Width of the violin where the values are densest.
#' @return Offsets from the centre, one per value.
#' @keywords internal
dot.spread <- function( v, width = 0.6 ) {
    n <- length( v )
    if ( n < 2L ) return( rep( 0, n ) )
    density <- if ( length( unique( v ) ) > 2L ) {
        d <- stats::density( v )
        stats::approx( d$x, d$y, v )$y / max( d$y )
    } else rep( 1, n )
    halves <- function( i ) {
        out <- 0
        f <- 0.5
        while ( i > 0 ) {
            out <- out + f * ( i %% 2 )
            i <- i %/% 2
            f <- f / 2
        }
        out
    }
    at <- vapply( seq_len( n ), halves, numeric( 1 ) )
    width * density * ( at[ rank( v, ties.method = "first" ) ] - 0.5 )
}


#' Dot and violin plot of one value by group
#'
#' @title Group Values Figure
#'
#' @param values Numeric vector named by sample.
#' @param groups Group of each sample (named by sample).
#' @param group.levels Groups shown, in order.
#' @param title,subtitle,y.title Texts.
#' @param colours Named colours of the groups.
#'
#' @return A \pkg{ggplot2} object whose data have columns sample, group,
#'   value, position and x (where the dot is drawn), or \code{NULL} without
#'   values.
#'
#' @importFrom ggplot2 ggplot aes geom_violin geom_segment geom_point
#' @importFrom ggplot2 scale_colour_manual scale_fill_manual scale_x_continuous
#' @importFrom ggplot2 labs theme_bw theme element_blank element_text
#'
#' @keywords internal
group.values.figure <- function( values, groups, group.levels = unique( groups ), title = NULL, subtitle = NULL,
                                 y.title = "% of parent", colours = group.colours( group.levels ) ) {
    d <- data.frame( sample = names( values ), group = unname( groups[ names( values ) ] ), value = unname( values ),
                     stringsAsFactors = FALSE )
    d <- d[ is.finite( d$value ) & d$group %in% group.levels, , drop = FALSE ]
    if ( nrow( d ) == 0L ) return( NULL )
    d$position <- match( d$group, group.levels )
    d$x <- d$position
    for ( g in unique( d$position ) )
        d$x[ d$position == g ] <- g + dot.spread( d$value[ d$position == g ] )
    n <- table( factor( d$group, levels = group.levels ) )
    med <- stats::aggregate( value ~ position, data = d, FUN = stats::median )
    med$group <- group.levels[ med$position ]
    varied <- vapply( group.levels, function( g ) length( unique( d$value[ d$group == g ] ) ) >= 3L, logical( 1 ) )
    v <- d[ d$group %in% group.levels[ varied ], , drop = FALSE ]
    fig <- ggplot( d, aes( x = x, y = value ) )
    if ( nrow( v ) )
        fig <- fig + geom_violin( data = v, aes( x = position, fill = group, group = position ), colour = NA, alpha = 0.3,
                                  width = 0.7, scale = "width", trim = TRUE, show.legend = FALSE )
    fig + geom_point( aes( colour = group ), size = 2, alpha = 0.85, show.legend = FALSE ) +
        geom_segment( data = med, aes( x = position - 0.25, xend = position + 0.25, yend = value ), linewidth = 0.9 ) +
        scale_colour_manual( values = colours ) +
        scale_fill_manual( values = colours ) +
        scale_x_continuous( breaks = seq_along( group.levels ), labels = sprintf( "%s\n(n = %d)", group.levels, as.integer( n ) ),
                            limits = c( 0.5, length( group.levels ) + 0.5 ) ) +
        labs( x = NULL, y = y.title, title = title, subtitle = subtitle ) +
        theme_bw() +
        theme( panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
               plot.title = element_text( size = 11 ), plot.subtitle = element_text( size = 9 ) )
}


#' Test result of a feature as text
#' @title P-value Text
#' @param tests Result table, or \code{NULL}.
#' @param key Feature.
#' @param comparison Comparison, or \code{NULL} for all of them.
#' @return "p = ..., FDR = ..." (one part per comparison), or "not tested".
#' @keywords internal
p.value.text <- function( tests, key, comparison = NULL ) {
    r <- tests[ tests$feature == key, , drop = FALSE ]
    if ( !is.null( comparison ) ) r <- r[ r$comparison %in% comparison, , drop = FALSE ]
    r <- r[ is.finite( r$P.Value ), , drop = FALSE ]
    if ( is.null( tests ) || nrow( r ) == 0L ) return( "not tested" )
    text <- sprintf( "p = %.3g, FDR = %.3g%s", r$P.Value, r$adj.P.Val.global, ifelse( r$significant, " *", "" ) )
    if ( length( unique( tests$comparison ) ) > 1L ) text <- sprintf( "%s: %s", r$comparison, text )
    paste( text, collapse = "\n" )
}


#' Biplot of a population in one group of samples
#'
#' @title Pooled Gate Figure
#'
#' @param gating Result of \code{\link{run.autogating}} with display events.
#' @param key Population key.
#' @param samples Samples pooled.
#' @param title Title (e.g. the group).
#' @param dir,max.events See \code{\link{pooled.population}}.
#' @param use.stats.parent Mean share given within the statistics parent.
#' @param pooled Result of \code{\link{pooled.population}}.
#'
#' @return An \code{ag.gate.figure} object, or \code{NULL} without events.
#'
#' @keywords internal
pooled.gate.figure <- function( gating, key, samples, title, dir = NULL, max.events = 100000L,
                                use.stats.parent = TRUE, pooled = pooled.population( gating, key, samples, dir, max.events ) ) {
    if ( is.null( pooled ) ) return( NULL )
    model <- if ( is.null( pooled$batch ) ) gating$model else gating$models[[ pooled$batch ]]
    by.name <- gates.by.name( model$gate.definitions )
    name <- parse.population.key( key, by.name )[ 1L ]
    boundary <- model$trained.boundaries[[ name ]]
    if ( length( boundary ) == 0L ) return( NULL )
    for ( p in names( boundary ) ) boundary[[ p ]]$fraction <- unname( pooled$fractions[ p ] )
    fig <- gate.figure( effective.gate.def( by.name[[ name ]], by.name ),
                        list( boundaries = stats::setNames( list( boundary ), name ),
                              parent.events = stats::setNames( list( seq_len( nrow( pooled$events ) ) ), name ) ),
                        pooled$events, gating$display$axes, gating$display$param )
    if ( is.null( fig ) ) return( NULL )
    shown <- if ( is.null( pooled$batch ) ) samples else pooled$samples
    mean.value <- mean( population.values( gating, key, shown, "percent", use.stats.parent ), na.rm = TRUE )
    fig$title <- title
    fig$subtitle <- c( sprintf( "%s events pooled from %d sample%s%s", format( nrow( pooled$events ), big.mark = "," ),
                                length( pooled$samples ), if ( length( pooled$samples ) == 1L ) "" else "s",
                                if ( is.null( pooled$batch ) ) "" else sprintf( " of batch %s", pooled$batch ) ),
                       if ( is.finite( mean.value ) ) sprintf( "mean %.3g%% of parent", mean.value ) )
    fig
}


#' Compare one population between groups
#'
#' @title Population Figure
#'
#' @description
#' For each group, the events of the parent population pooled over the
#' group's samples (an equal share of each, at most \code{max.events} in
#' all) with the stored boundary of the gate and the share of the pooled
#' events in each population; then a dot and violin plot of the value of
#' each sample.  The events come from the display events kept by
#' \code{\link{run.autogating}}; without them only the dot and violin plot
#' is made.  Boundaries recalculated on a sample are not shown: the figure
#' has the boundary stored in the model.  In a run with gates for each batch,
#' the biplots show the events and the gate of one batch, named in the
#' subtitle; the dot and violin plot has the samples of all batches.
#'
#' @param gating Result of \code{\link{run.autogating}}.
#' @param key Population key (\code{"gate/population"}, the \code{key}
#'   column of the population table).
#' @param groups Group of each sample (named by sample).
#' @param group.levels Groups shown, in order.
#' @param stats Result of \code{\link{differential.statistics}}, for the
#'   p-value and false discovery rate; or of \code{\link{trend.statistics}},
#'   to show the values against its variable with the fitted curve in place
#'   of the dot and violin plot; or \code{NULL}.
#' @param comparison Comparison whose result is shown (default all).
#' @param measure "percent" of the parent population or "events".
#' @param channel Channel whose median in the population is shown instead of
#'   \code{measure}; its values are taken from \code{stats}.
#' @param dir Statistics directory of the run (default: where the run wrote
#'   it).
#' @param max.events Most events drawn per group.
#'
#' @return An \code{ag.population.figure} object, drawn by its \code{print}
#'   method: a list with biplots (\code{ag.gate.figure} objects named by
#'   group), values (a \pkg{ggplot2} object) and title.
#'
#' @seealso \code{\link{write.population.figure}}
#'
#' @export
population.figure <- function( gating, key, groups, group.levels = unique( groups ), stats = NULL, comparison = NULL,
                               measure = "percent", channel = NULL, dir = NULL, max.events = 100000L ) {
    pt <- gating$population.table
    if ( !( key %in% pt$key ) ) stop( sprintf( "The run has no population '%s'.", key ), call. = FALSE )
    label <- pt$label[ match( key, pt$key ) ]
    groups <- groups[ names( groups ) %in% pt$sample ]
    biplots <- list()
    if ( has.display.events( gating, dir ) ) {
        biplots <- lapply( stats::setNames( nm = group.levels ), function( g )
            pooled.gate.figure( gating, key, names( groups )[ groups %in% g ], g, dir, max.events ) )
        biplots <- biplots[ !vapply( biplots, is.null, logical( 1 ) ) ]
    }
    events <- identical( measure, "events" )
    feature <- if ( is.null( channel ) ) key else paste( key, channel, sep = " | " )
    tests <- if ( !is.null( channel ) ) stats$markers else if ( events ) stats$counts else stats$frequencies
    if ( !is.null( channel ) ) label <- paste( label, channel )
    values <- if ( !is.null( stats$settings$variable ) )
        trend.plot( stats, feature, if ( !is.null( channel ) ) "markers" else if ( events ) "counts" else "frequencies", percent = is.null( channel ) && !events )
    if ( is.null( values ) ) {
        v <- if ( is.null( channel ) ) population.values( gating, key, names( groups ), measure ) else
            if ( feature %in% colnames( stats$marker.values ) ) stats$marker.values[ , feature ] else stats::setNames( rep( NA_real_, length( groups ) ), names( groups ) )
        values <- group.values.figure( v, groups, group.levels, label,
                                       if ( !is.null( stats ) && is.null( stats$settings$variable ) ) p.value.text( tests, feature, comparison ),
                                       if ( !is.null( channel ) ) "Median (display scale)" else if ( events ) "Events" else "% of parent" )
    }
    structure( list( biplots = biplots, values = values, title = label ), class = "ag.population.figure" )
}


#' Draw a population figure
#'
#' @title Print Population Figure
#'
#' @param x An \code{ag.population.figure} object.
#' @param ... Ignored.
#'
#' @return \code{x}, invisibly.
#'
#' @importFrom graphics par plot.new
#'
#' @export
print.ag.population.figure <- function( x, ... ) {
    n.plots <- length( x$biplots ) + 1L
    old <- par( mfrow = c( 1L, n.plots ) )
    on.exit( par( old ) )
    for ( b in x$biplots ) print( b )
    if ( length( x$biplots ) == 0L ) plot.new()
    if ( !is.null( x$values ) )
        print( x$values, newpage = FALSE,
               vp = grid::viewport( x = ( n.plots - 0.5 ) / n.plots, width = 1 / n.plots, height = 0.96 ) )
    invisible( x )
}


#' Open a pdf file to draw in
#'
#' @title PDF Device
#'
#' @description
#' Opens the first device that works on this computer: that of macOS, that of
#' the cairo library, or else the one built into R, which has no letters
#' outside the encoding of the session's language. The first two are missing
#' on some systems; cairo needs XQuartz on macOS.
#'
#' @param file File to write.
#' @param width,height Inches.
#'
#' @return Called for its side effect.
#'
#' @keywords internal
pdf.device <- function( file, width, height ) {
    devices <- list(
        function() getExportedValue( "grDevices", "quartz" )( type = "pdf", file = file, width = width, height = height, bg = "white" ),
        function() grDevices::cairo_pdf( file, width, height ) )
    n.open <- length( grDevices::dev.list() )
    for ( open in devices ) {
        try( suppressWarnings( open() ), silent = TRUE )
        if ( length( grDevices::dev.list() ) > n.open ) return( invisible() )
    }
    grDevices::pdf( file, width, height )
    invisible()
}


#' Save a population figure
#'
#' @title Write Population Figure
#'
#' @param figure An \code{ag.population.figure} object.
#' @param file File to write; its extension chooses the format: png, pdf or
#'   svg.
#' @param width,height Inches.
#' @param resolution Dots per inch (png).
#'
#' @return \code{file}, invisibly.
#'
#' @seealso \code{\link{population.figure}}
#'
#' @export
write.population.figure <- function( figure, file, width = 4.2 * ( length( figure$biplots ) + 1 ), height = 4.6,
                                     resolution = 150 ) {
    switch( tolower( tools::file_ext( file ) ),
            png = ragg::agg_png( file, width, height, units = "in", res = resolution ),
            pdf = pdf.device( file, width, height ),
            svg = svglite::svglite( file, width, height ),
            stop( "Choose a file name ending in .png, .pdf or .svg.", call. = FALSE ) )
    on.exit( grDevices::dev.off() )
    print( figure )
    invisible( file )
}
