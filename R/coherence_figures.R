# coherence_figures.R
#
# Figures of the coherence of immune states (state.coherence()): the coherence
# of each state in two groups with 95% intervals; the network of states in
# each group (points coloured by lineage and sized by coherence, a faint line
# where two states' scores correlate across donors, a solid one where the
# correlation differs between the groups); and the scores of two states.


#' Coherence of each state in two groups
#' @title Coherence Figure
#' @param coherence Result of \code{\link{state.coherence}}.
#' @param comparison Comparison shown.
#' @param fdr.threshold States starred below this FDR of the difference.
#' @return A \pkg{ggplot2} object, or \code{NULL} without results.
#' @importFrom ggplot2 ggplot aes geom_line geom_errorbar geom_point geom_vline
#' @importFrom ggplot2 position_dodge scale_colour_manual labs theme_bw theme element_blank
#' @keywords internal
coherence.figure <- function( coherence, comparison = coherence$comparisons[ 1L ], fdr.threshold = 0.05 ) {
    d <- coherence$coherence
    d <- d[ d$comparison == comparison & is.finite( d$coherence.group ) & is.finite( d$coherence.baseline ), , drop = FALSE ]
    if ( nrow( d ) == 0L ) return( NULL )
    d <- d[ order( d$lineage, d$immune_state, decreasing = TRUE ), ]
    display <- paste0( d$immune_state, ifelse( !is.na( d$adj.P.Val ) & d$adj.P.Val < fdr.threshold, " *", "" ) )
    groups <- c( d$baseline[ 1L ], d$group[ 1L ] )
    long <- rbind( data.frame( display = display, group = groups[ 1L ], value = d$coherence.baseline, low = d$low.baseline, high = d$high.baseline ),
                   data.frame( display = display, group = groups[ 2L ], value = d$coherence.group, low = d$low.group, high = d$high.group ) )
    long$display <- factor( long$display, levels = display )
    long$group <- factor( long$group, levels = groups )
    dodge <- position_dodge( width = 0.5 )
    ggplot( long, aes( x = value, y = display, colour = group ) ) +
        geom_vline( xintercept = 0, colour = "grey60" ) +
        geom_errorbar( aes( xmin = low, xmax = high ), width = 0, position = dodge, orientation = "y", alpha = 0.6 ) +
        geom_point( size = 2.4, position = dodge ) +
        scale_colour_manual( values = group.colours( groups ), name = NULL ) +
        labs( x = "Coherence (mean signed rank correlation of the state's features)", y = NULL, title = comparison ) +
        theme_bw() + theme( panel.grid.minor = element_blank(), legend.position = "bottom" )
}


#' Network of immune states in two groups
#' @title State Network Figure
#' @inheritParams coherence.figure
#' @param fdr.threshold Edges are drawn below this FDR.
#' @return A \pkg{ggplot2} object with the states that have features in use,
#'   or \code{NULL} with fewer than two.
#' @importFrom ggplot2 ggplot aes geom_segment geom_point geom_text facet_wrap vars
#' @importFrom ggplot2 scale_colour_manual scale_size scale_fill_manual scale_linewidth_manual
#' @importFrom ggplot2 scale_alpha_manual coord_equal expansion labs theme_void theme element_text element_rect margin guide_legend
#' @importFrom ggplot2 scale_x_continuous scale_y_continuous
#' @keywords internal
state.network.figure <- function( coherence, comparison = coherence$comparisons[ 1L ], fdr.threshold = 0.05 ) {
    d <- coherence$coherence[ coherence$coherence$comparison == comparison & coherence$coherence$n.used > 0L, , drop = FALSE ]
    if ( nrow( d ) < 2L ) return( NULL )
    d <- d[ order( d$lineage, d$immune_state ), ]
    n <- nrow( d )
    angle <- stats::setNames( pi / 2 - 2 * pi * ( seq_len( n ) - 1 ) / n, d$immune_state )
    e <- coherence$edges[ coherence$edges$comparison == comparison, , drop = FALSE ]
    e <- e[ e$state.1 %in% d$immune_state & e$state.2 %in% d$immune_state, , drop = FALSE ]
    groups <- c( d$baseline[ 1L ], d$group[ 1L ] )
    below <- function( q ) is.finite( q ) & q < fdr.threshold
    lines <- do.call( rbind, lapply( 1:2, function( i ) {
        r <- if ( i == 1L ) e$r.baseline else e$r.group
        q <- if ( i == 1L ) e$adj.P.Val.baseline else e$adj.P.Val.group
        use <- ( below( q ) | below( e$adj.P.Val ) ) & is.finite( r )
        if ( !any( use ) ) return( NULL )
        data.frame( x = cos( angle[ e$state.1 ] ), y = sin( angle[ e$state.1 ] ), xend = cos( angle[ e$state.2 ] ), yend = sin( angle[ e$state.2 ] ),
                    sign = ifelse( r > 0, "positive", "negative" ), differs = ifelse( below( e$adj.P.Val ), "differs between the groups", "within the group" ),
                    group = groups[ i ] )[ use, ]
    } ) )
    nodes <- do.call( rbind, lapply( 1:2, function( i ) data.frame( x = cos( angle ), y = sin( angle ), display = d$immune_state,
        lineage = ifelse( nzchar( d$lineage ), d$lineage, "other" ), value = pmax( if ( i == 1L ) d$coherence.baseline else d$coherence.group, 0, na.rm = TRUE ),
        group = groups[ i ] ) ) )
    nodes$label <- vapply( nodes$display, function( v ) paste( strwrap( v, 20L ), collapse = "\n" ), "" )
    nodes$turn <- ifelse( nodes$x < -1e-6, 180, 0 ) + atan2( nodes$y, nodes$x ) * 180 / pi
    nodes$side <- ifelse( nodes$x < -1e-6, 1, 0 )
    nodes$group <- factor( nodes$group, levels = groups )
    lineages <- sort( unique( nodes$lineage ) )
    fig <- ggplot( nodes, aes( x = x, y = y ) )
    if ( !is.null( lines ) ) {
        lines$group <- factor( lines$group, levels = groups )
        fig <- fig + geom_segment( data = lines, aes( xend = xend, yend = yend, colour = sign, linewidth = differs, alpha = differs ) )
    }
    fig + geom_point( aes( size = value, fill = lineage ), shape = 21, colour = "grey30" ) +
        geom_text( aes( x = 1.1 * x, y = 1.1 * y, label = label, angle = turn, hjust = side ), size = 2.7, lineheight = 0.85 ) +
        facet_wrap( vars( group ) ) +
        scale_colour_manual( values = c( positive = "#C0392B", negative = "#2E6FB7" ), name = "Correlation" ) +
        scale_linewidth_manual( values = c( `within the group` = 0.4, `differs between the groups` = 1.3 ), name = "Line" ) +
        scale_alpha_manual( values = c( `within the group` = 0.35, `differs between the groups` = 1 ), name = "Line" ) +
        scale_fill_manual( values = stats::setNames( grDevices::hcl.colors( max( 2L, length( lineages ) ), "Set 2" )[ seq_along( lineages ) ], lineages ), name = "Lineage",
                           guide = guide_legend( override.aes = list( size = 4 ) ) ) +
        scale_size( range = c( 2, 8 ), name = "Coherence" ) +
        coord_equal( clip = "off" ) + labs( title = comparison ) + theme_void() +
        scale_x_continuous( expand = expansion( mult = 0.5 ) ) + scale_y_continuous( expand = expansion( mult = 0.5 ) ) +
        theme( strip.text = element_text( size = 11 ), legend.position = "bottom", legend.box = "vertical", plot.margin = margin( 6, 6, 6, 6 ),
               plot.background = element_rect( fill = "white", colour = NA ) )
}


#' Scores of two immune states
#' @title State Pair Figure
#' @inheritParams coherence.figure
#' @param state.1,state.2 States compared.
#' @return A \pkg{ggplot2} object with one panel per group, or \code{NULL}
#'   when a state has no features in use.
#' @importFrom ggplot2 ggplot aes geom_point facet_wrap vars scale_colour_manual labs theme_bw
#' @keywords internal
state.pair.figure <- function( coherence, comparison, state.1, state.2 ) {
    m <- coherence$members[ coherence$members$comparison == comparison & coherence$members$used, , drop = FALSE ]
    score <- function( state, other ) {
        own <- m[ m$immune_state == state & !( m$feature %in% m$feature[ m$immune_state == other ] ), , drop = FALSE ]
        if ( nrow( own ) == 0L ) return( NULL )
        rowMeans( sweep( coherence$residuals[ , own$feature, drop = FALSE ], 2L, own$sign, "*" ), na.rm = TRUE )
    }
    if ( state.1 == state.2 ) return( NULL )
    a <- score( state.1, state.2 )
    b <- score( state.2, state.1 )
    if ( is.null( a ) || is.null( b ) ) return( NULL )
    row <- coherence$coherence[ coherence$coherence$comparison == comparison, ][ 1L, ]
    groups <- c( row$baseline, row$group )
    d <- data.frame( x = a, y = b, sample = names( a ), group = coherence$groups[ names( a ) ] )
    d <- d[ d$group %in% groups & is.finite( d$x ) & is.finite( d$y ), ]
    rho <- vapply( groups, function( g ) suppressWarnings( stats::cor( d$x[ d$group == g ], d$y[ d$group == g ], method = "spearman" ) ), numeric( 1 ) )
    d$panel <- factor( sprintf( "%s (rank correlation %.2f)", d$group, rho[ d$group ] ), levels = sprintf( "%s (rank correlation %.2f)", groups, rho ) )
    ggplot( d, aes( x = x, y = y, colour = group ) ) + geom_point( size = 2, alpha = 0.85, show.legend = FALSE ) +
        facet_wrap( vars( panel ) ) + scale_colour_manual( values = group.colours( groups ) ) +
        labs( x = paste( state.1, "score" ), y = paste( state.2, "score" ) ) + theme_bw()
}


#' Write the coherence figures
#' @title Write Coherence Figures
#' @param coherence Result of \code{\link{state.coherence}}.
#' @param dir Output directory (created when missing).
#' @param fdr.threshold See \code{\link{coherence.figure}}.
#' @return Character vector of the files written, invisibly.
#' @export
write.coherence.figures <- function( coherence, dir, fdr.threshold = 0.05 ) {
    dir.create( dir, recursive = TRUE, showWarnings = FALSE )
    files <- character( 0 )
    for ( i in seq_along( coherence$comparisons ) ) {
        figures <- list( states = coherence.figure( coherence, coherence$comparisons[ i ], fdr.threshold ),
                         network = state.network.figure( coherence, coherence$comparisons[ i ], fdr.threshold ) )
        for ( name in names( figures ) ) if ( !is.null( figures[[ name ]] ) ) {
            file <- file.path( dir, sprintf( "coherence_%s_%d.png", name, i ) )
            n <- sum( coherence$coherence$comparison == coherence$comparisons[ i ] & is.finite( coherence$coherence$difference ) )
            ggplot2::ggsave( file, figures[[ name ]], device = ragg::agg_png, width = if ( name == "states" ) 8 else 12,
                             height = if ( name == "states" ) 1.8 + 0.3 * n else 7.5, units = "in", dpi = 150 )
            files <- c( files, file )
        }
    }
    invisible( files )
}
