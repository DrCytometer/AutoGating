# enrichment_figures.R
#
# Figures of the enrichment analysis (immune.state.enrichment()):
#
#   dot plot      immune states by comparison: the colour is the normalised
#                 enrichment score (red gained, blue lost), the size the share
#                 of the state's features in the leading edge, ringed where
#                 the FDR is below the threshold
#   running sum   one state in one comparison: the running enrichment score,
#                 where the state's features rank (red expected up, blue down)
#                 and the ranking statistic
#   members       the statistic of each feature of a state, positive when it
#                 moves as the library expects, coloured in the leading edge


#' Dot plot of the enrichment
#'
#' @title Enrichment Dot Plot
#'
#' @param enrichment Result of \code{\link{immune.state.enrichment}}.
#' @param fdr.threshold States ringed below this FDR.
#'
#' @return A \pkg{ggplot2} object.
#'
#' @importFrom ggplot2 ggplot aes geom_point scale_fill_gradient2 scale_size_area
#' @importFrom ggplot2 scale_colour_manual guide_legend labs theme_bw theme element_text
#'
#' @keywords internal
enrichment.dot.plot <- function( enrichment, fdr.threshold = 0.05 ) {
    states <- enrichment$states[ is.finite( enrichment$states$NES ), , drop = FALSE ]
    strongest <- sort( tapply( abs( states$NES ), states$immune_state, max ) )
    states$immune_state <- factor( states$immune_state, levels = names( strongest ) )
    states$comparison <- factor( states$comparison, levels = enrichment$comparisons )
    states$leading.share <- states$n.leading / states$n.tested
    states$ringed <- factor( states$adj.P.Val < fdr.threshold, levels = c( TRUE, FALSE ) )
    limit <- max( 2, strongest )
    ggplot( states, aes( x = comparison, y = immune_state ) ) +
        geom_point( aes( fill = NES, size = leading.share, colour = ringed ), shape = 21, stroke = 1 ) +
        scale_fill_gradient2( low = "#2166AC", mid = "white", high = "#B2182B", limits = c( -limit, limit ) ) +
        scale_colour_manual( values = c( `TRUE` = "black", `FALSE` = "grey80" ), drop = FALSE,
                             labels = c( `TRUE` = sprintf( "below %g", fdr.threshold ), `FALSE` = "above" ) ) +
        scale_size_area( max_size = 7, limits = c( 0, 1 ) ) +
        labs( x = NULL, y = NULL, fill = "NES\n(red gained,\nblue lost)", size = "Share in the\nleading edge", colour = "FDR" ) +
        theme_bw() + theme( axis.text.x = element_text( angle = 30, hjust = 1 ), legend.justification = "top" )
}


#' Height of the enrichment dot plot
#'
#' @title Enrichment Dot Plot Height
#'
#' @description
#' Grows with the number of immune states tested, and is never less than the
#' legend needs.
#'
#' @param enrichment Result of \code{\link{immune.state.enrichment}}.
#'
#' @return Height in inches.
#'
#' @keywords internal
enrichment.dot.height <- function( enrichment ) {
    states <- enrichment$states
    max( 5.2, 2 + 0.28 * length( unique( states$immune_state[ is.finite( states$NES ) ] ) ) )
}


#' Running sum of one immune state
#'
#' @title Running Sum Figure
#'
#' @param enrichment Result of \code{\link{immune.state.enrichment}}.
#' @param state,comparison Immune state and comparison.
#'
#' @return \code{NULL}, invisibly; draws on the current device.
#'
#' @keywords internal
running.sum.figure <- function( enrichment, state, comparison ) {
    pick <- function( x ) x[ x$comparison == comparison, , drop = FALSE ]
    ranks <- pick( enrichment$ranks )
    members <- pick( enrichment$members )
    members <- members[ members$immune_state == state, , drop = FALSE ]
    row <- pick( enrichment$states )
    row <- row[ row$immune_state == state, , drop = FALSE ]
    s <- running.sum( ranks$statistic, match( members$feature, ranks$feature ), members$sign )
    n <- nrow( ranks )
    old <- graphics::par( no.readonly = TRUE )
    on.exit( graphics::par( old ) )
    graphics::layout( matrix( 1:3 ), heights = c( 3, 0.7, 1.8 ) )
    graphics::par( mar = c( 0.4, 5, 3.4, 1 ), las = 1, cex = 0.85 )
    plot( 0:n, s$curve, type = "l", lwd = 2, col = "#228833", xaxt = "n", xlab = "", ylab = "Running score", xlim = c( 0, n ) )
    graphics::abline( h = 0, v = which.max( abs( s$curve ) ) - 1, col = c( "black", "grey50" ), lty = 1:2 )
    graphics::title( sprintf( "%s, %s\nES %.2f, NES %.2f, p %s, FDR %s", state, comparison, row$ES, row$NES,
                              format( row$P.Value, digits = 2 ), format( row$adj.P.Val, digits = 2 ) ), cex.main = 1, font.main = 1 )
    graphics::par( mar = c( 0.4, 5, 0.4, 1 ) )
    plot( NA, xlim = c( 0, n ), ylim = 0:1, xaxt = "n", yaxt = "n", xlab = "", ylab = "" )
    graphics::segments( s$position - 0.5, 0, y1 = 1, col = ifelse( members$sign > 0, "#B2182B", "#2166AC" ),
                        lwd = ifelse( s$leading, 2.5, 1 ) )
    graphics::mtext( "Features", 2, line = 0.6, cex = 0.75 )
    graphics::par( mar = c( 4, 5, 0.4, 1 ) )
    plot( seq_len( n ), s$ranked, type = "h", col = "grey60", xlim = c( 0, n ), ylab = "Statistic",
          xlab = "Rank (features expected down are negated; red expected up, blue down)" )
    graphics::abline( h = 0 )
    invisible()
}


#' Features of one immune state
#'
#' @title State Members Figure
#'
#' @inheritParams running.sum.figure
#'
#' @return A \pkg{ggplot2} object.
#'
#' @importFrom ggplot2 ggplot aes geom_col geom_vline scale_fill_manual labs theme_bw theme
#'
#' @keywords internal
state.members.figure <- function( enrichment, state, comparison ) {
    m <- enrichment$members
    m <- m[ m$comparison == comparison & m$immune_state == state, , drop = FALSE ]
    expected <- ifelse( m$sign > 0, "expected up", "expected down" )
    m$signed <- m$statistic * m$sign
    m$display <- make.unique( sprintf( "%s (%s)", m$label, sub( "expected ", "", expected ) ) )
    m$display <- factor( m$display, levels = m$display[ order( m$signed ) ] )
    m$colour <- factor( ifelse( m$leading, expected, "not in the leading edge" ),
                        levels = c( "expected up", "expected down", "not in the leading edge" ) )
    ggplot( m, aes( x = signed, y = display, fill = colour ) ) + geom_col( width = 0.75 ) + geom_vline( xintercept = 0 ) +
        scale_fill_manual( values = c( `expected up` = "#B2182B", `expected down` = "#2166AC", `not in the leading edge` = "grey75" ),
                           name = NULL ) +
        labs( x = "Statistic (positive: moves as the library expects)", y = NULL, title = sprintf( "%s, %s", state, comparison ) ) +
        theme_bw() + theme( plot.title = ggplot2::element_text( size = 11 ), legend.position = "bottom" )
}


#' Write the figures of the enrichment
#'
#' @title Write Enrichment Figures
#'
#' @param enrichment Result of \code{\link{immune.state.enrichment}}.
#' @param dir Folder the PNG files are written to: the dot plot, and the
#'   running sum and members of each state below the FDR threshold.
#' @param fdr.threshold FDR threshold.
#'
#' @return Character vector of the files, invisibly.
#'
#' @export
write.enrichment.figures <- function( enrichment, dir, fdr.threshold = 0.05 ) {
    dir.create( dir, recursive = TRUE, showWarnings = FALSE )
    files <- character( 0 )
    draw <- function( name, width, height, f ) {
        file <- file.path( dir, name )
        ragg::agg_png( file, width = width, height = height, units = "in", res = 150 )
        on.exit( grDevices::dev.off() )
        f()
        files <<- c( files, file )
    }
    states <- enrichment$states
    draw( "enrichment_states.png", 6.5 + 0.8 * length( enrichment$comparisons ), enrichment.dot.height( enrichment ), function()
        print( enrichment.dot.plot( enrichment, fdr.threshold ) ) )
    hits <- states[ which( states$adj.P.Val < fdr.threshold ), , drop = FALSE ]
    for ( i in seq_len( nrow( hits ) ) ) {
        state <- hits$immune_state[ i ]
        comparison <- hits$comparison[ i ]
        stem <- gsub( "[^A-Za-z0-9]+", "_", paste( comparison, state ) )
        draw( sprintf( "enrichment_%s_running_sum.png", stem ), 7, 5, function() running.sum.figure( enrichment, state, comparison ) )
        draw( sprintf( "enrichment_%s_members.png", stem ), 8, 1.6 + 0.25 * hits$n.tested[ i ], function()
            print( state.members.figure( enrichment, state, comparison ) ) )
    }
    invisible( files )
}
