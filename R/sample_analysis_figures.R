# sample_analysis_figures.R
#
# Figures of sample_analysis.R: the map of the samples with the features that
# spread them, the performance and features of the models that predict a
# group, and the predictions of the immune age model.


#' Map of the samples
#' @title Sample PCA Figure
#' @param pca Result of \code{\link{sample.pca}}.
#' @param colour Group or numeric value of each sample, named by sample.
#' @param group.levels Order of the groups.
#' @param title Title of the colour legend.
#' @return A \pkg{ggplot2} object whose data hold sample, PC1 and PC2.
#' @importFrom ggplot2 ggplot aes geom_hline geom_vline geom_segment geom_text geom_point arrow unit
#' @importFrom ggplot2 scale_colour_manual scale_colour_viridis_c labs theme_bw theme element_blank
#' @keywords internal
sample.pca.figure <- function( pca, colour, group.levels = NULL, title = NULL ) {
    d <- pca$scores
    d$value <- unname( colour[ d$sample ] )
    number <- is.numeric( colour )
    if ( !number ) d$value <- factor( d$value, levels = group.levels %||% sort( unique( d$value ) ) )
    l <- pca$loadings
    reach <- 0.9 * min( max( abs( d$PC1 ) ) / max( abs( l$PC1 ), 1e-9 ), max( abs( d$PC2 ) ) / max( abs( l$PC2 ), 1e-9 ) )
    l$x <- l$PC1 * reach
    l$y <- l$PC2 * reach
    text <- label.offsets( l$x * 1.06, l$y * 1.06, l$label, range( d$PC1, l$x ), range( d$PC2, l$y ) )
    l$label.x <- text$x
    l$label.y <- text$y
    l$side <- ifelse( l$x < 0, 1, 0 )
    pad <- 0.45 * diff( range( d$PC1, l$x ) )
    ggplot( d, aes( x = PC1, y = PC2 ) ) + geom_hline( yintercept = 0, colour = "grey85" ) + geom_vline( xintercept = 0, colour = "grey85" ) +
        geom_segment( data = l, aes( x = 0, y = 0, xend = x, yend = y ), colour = "grey55", linewidth = 0.4, arrow = arrow( length = unit( 0.15, "cm" ) ) ) +
        geom_point( aes( colour = value ), size = 2.8, alpha = 0.9 ) +
        geom_text( data = l, aes( x = label.x, y = label.y, label = label, hjust = side ), size = 2.9, colour = "grey25" ) +
        ( if ( number ) scale_colour_viridis_c( name = title ) else scale_colour_manual( values = group.colours( levels( d$value ) ), name = title ) ) +
        ggplot2::coord_cartesian( xlim = range( d$PC1, l$x ) + c( -pad, pad ), clip = "off" ) +
        labs( x = sprintf( "PC1 (%.0f%% of the variance)", 100 * pca$explained[ 1L ] ), y = sprintf( "PC2 (%.0f%% of the variance)", 100 * pca$explained[ 2L ] ) ) +
        theme_bw() + theme( panel.grid = element_blank() )
}


#' Move labels apart vertically
#' @title Label Offsets
#' @param x,y Positions of the labels.
#' @param label Text.
#' @param xlim,ylim Ranges of the figure.
#' @return List with x and y.
#' @keywords internal
label.offsets <- function( x, y, label, xlim, ylim ) {
    height <- 0.035 * diff( ylim )
    width <- 0.014 * diff( xlim ) * nchar( label )
    left <- ifelse( x < 0, x - width, x )
    right <- left + width
    for ( pass in 1:200 ) {
        moved <- FALSE
        for ( i in seq_along( x ) ) for ( j in seq_len( i - 1L ) ) {
            if ( left[ i ] > right[ j ] || left[ j ] > right[ i ] || abs( y[ i ] - y[ j ] ) >= height ) next
            shift <- ( height - abs( y[ i ] - y[ j ] ) ) / 2 + 1e-6 * diff( ylim )
            up <- if ( y[ i ] >= y[ j ] ) 1 else -1
            y[ i ] <- y[ i ] + up * shift
            y[ j ] <- y[ j ] - up * shift
            moved <- TRUE
        }
        if ( !moved ) break
    }
    list( x = x, y = y )
}


#' Figures of a group prediction
#'
#' @title Prediction Figures
#'
#' @param prediction Result of \code{\link{group.prediction}}.
#' @param n.features Features shown.
#'
#' @return List of \pkg{ggplot2} objects: roc, importance and panel.
#'
#' @importFrom ggplot2 ggplot aes geom_abline geom_line geom_col geom_errorbar geom_point geom_ribbon geom_vline geom_hline facet_wrap vars
#' @importFrom ggplot2 scale_colour_manual scale_fill_manual labs theme_bw theme element_blank coord_equal coord_cartesian
#' @keywords internal
prediction.figures <- function( prediction, n.features = 20L ) {
    s <- prediction$summary
    r <- prediction$roc
    p <- prediction$performance
    r$model <- factor( sprintf( "%s (AUC %.2f)", r$model, p$AUC[ match( r$model, p$model ) ] ), levels = sprintf( "%s (AUC %.2f)", p$model, p$AUC ) )
    roc <- ggplot( r, aes( x = false.positive, y = true.positive, colour = model ) ) + geom_abline( slope = 1, intercept = 0, linetype = 2, colour = "grey60" ) +
        geom_line( linewidth = 0.9 ) + scale_colour_manual( values = c( "#4477AA", "#EE6677" ), name = NULL ) + coord_equal() +
        labs( x = sprintf( "Share of %s called %s", s$negative, s$positive ), y = sprintf( "Share of %s called %s", s$positive, s$positive ) ) + theme_bw() +
        theme( legend.position = "bottom", legend.direction = "vertical", panel.grid.minor = element_blank() )
    d <- utils::head( prediction$importance, n.features )
    shown <- list( `Lasso: share of fits keeping the feature` = d$lasso.selection, `Random forest: importance` = d$forest.importance )
    shown <- Filter( Negate( is.null ), shown )
    long <- do.call( rbind, lapply( names( shown ), function( n ) data.frame( display = d$label, value = shown[[ n ]], panel = n,
        direction = ifelse( d$direction >= 0, paste( "higher in", s$positive ), paste( "higher in", s$negative ) ), stringsAsFactors = FALSE ) ) )
    long$display <- factor( long$display, levels = rev( unique( d$label ) ) )
    long$panel <- factor( long$panel, levels = names( shown ) )
    fill <- stats::setNames( c( "#C0392B", "#2E6FB7" ), paste( "higher in", c( s$positive, s$negative ) ) )
    importance <- ggplot( long, aes( x = value, y = display, fill = direction ) ) + geom_col( width = 0.7 ) + facet_wrap( vars( panel ), scales = "free_x" ) +
        scale_fill_manual( values = fill, name = NULL ) + labs( x = NULL, y = NULL ) + theme_bw() +
        theme( legend.position = "bottom", panel.grid.major.y = element_blank(), panel.grid.minor = element_blank() )
    b <- prediction$panel
    b$low <- pmax( b$AUC - b$AUC.sd, 0 )
    b$high <- pmin( b$AUC + b$AUC.sd, 1 )
    panel <- ggplot( b, aes( x = n.features, y = AUC ) ) + geom_ribbon( aes( ymin = low, ymax = high ), fill = "#4477AA", alpha = 0.2 ) +
        geom_line( colour = "#4477AA" ) + geom_point( colour = "#4477AA" ) + geom_vline( xintercept = s$minimal.panel, linetype = 2, colour = "grey50" ) +
        geom_hline( yintercept = 0.5, linetype = 3, colour = "grey60" ) +
        labs( x = "Number of features used", y = "AUC", title = sprintf( "%d feature%s reach%s 95%% of the best AUC", s$minimal.panel,
            if ( s$minimal.panel == 1L ) "" else "s", if ( s$minimal.panel == 1L ) "es" else "" ) ) + theme_bw() + theme( panel.grid.minor = element_blank() )
    list( roc = roc, importance = importance, panel = panel )
}


#' Figures of an immune age model
#'
#' @title Immune Age Figures
#'
#' @param model Result of \code{\link{immune.age.model}}.
#' @param variable,unit Name and unit of the variable.
#' @param group.levels Order of the groups.
#' @param n.features Features shown.
#'
#' @return List of \pkg{ggplot2} objects: predicted (predicted against actual
#'   value), gap (corrected gap of each group), chance and features.
#'
#' @importFrom ggplot2 ggplot aes geom_abline geom_point geom_smooth geom_histogram geom_vline geom_hline geom_col scale_shape_manual
#' @importFrom ggplot2 scale_colour_manual scale_fill_manual labs theme_bw theme element_blank
#' @keywords internal
age.model.figures <- function( model, variable = "age", unit = "", group.levels = NULL, n.features = 20L ) {
    axis <- variable.label( list( variable = variable, unit = unit ) )
    d <- model$predictions
    d$group <- factor( d$group, levels = group.levels %||% unique( d$group ) )
    d$how <- ifelse( d$cross.validated, "cross-validated", "outside the model" )
    p <- model$performance
    known <- d[ is.finite( d$actual ), , drop = FALSE ]
    legend <- function( several ) if ( several ) "legend" else "none"
    shapes <- scale_shape_manual( values = c( `cross-validated` = 16, `outside the model` = 1 ), name = NULL, guide = legend( any( !d$cross.validated ) ) )
    colours <- scale_colour_manual( values = group.colours( levels( d$group ) ), name = NULL, guide = legend( nlevels( d$group ) > 1L ) )
    out <- list( predicted = ggplot( known, aes( x = actual, y = predicted, colour = group ) ) + geom_abline( slope = 1, intercept = 0, linetype = 2, colour = "grey60" ) +
        geom_point( aes( shape = how ), size = 2.4 ) + shapes + colours +
        labs( x = paste( "Actual", axis ), y = paste( "Predicted", axis ),
              title = sprintf( "Mean error %.3g (%.3g when always guessing the mean)", p$mean.error, p$mean.error.baseline ) ) + theme_bw() )
    gaps <- known[ is.finite( known$corrected.gap ), , drop = FALSE ]
    values <- stats::setNames( gaps$corrected.gap, gaps$sample )
    groups <- stats::setNames( as.character( gaps$group ), gaps$sample )
    out$gap <- group.values.figure( values, groups, intersect( levels( d$group ), groups ), y.title = paste( "Corrected gap: predicted minus actual", axis ) ) +
        geom_hline( yintercept = 0, linetype = 2, colour = "grey60" )
    if ( length( model$chance ) )
        out$chance <- ggplot( data.frame( value = model$chance ), aes( x = value ) ) + geom_histogram( bins = 20L, fill = "grey75", colour = "white" ) +
            geom_vline( xintercept = p$mean.error, colour = "#C0392B", linewidth = 1 ) +
            labs( x = "Mean error with the variable shuffled (line: this model)", y = "Shuffles", title = sprintf( "Chance of an error this small: p = %.2g", p$P.Value ) ) + theme_bw()
    f <- utils::head( model$importance[ model$importance$selection > 0, , drop = FALSE ], n.features )
    if ( nrow( f ) ) {
        f$display <- factor( f$label, levels = rev( unique( f$label ) ) )
        f$sign <- ifelse( f$direction >= 0, "rises", "falls" )
        out$features <- ggplot( f, aes( x = selection, y = display, fill = sign ) ) + geom_col( width = 0.7 ) +
            scale_fill_manual( values = c( rises = "#C0392B", falls = "#2E6FB7" ), name = paste( "With", variable ) ) +
            labs( x = "Share of fits keeping the feature", y = NULL ) + theme_bw() + theme( panel.grid.major.y = element_blank() )
    }
    out
}
