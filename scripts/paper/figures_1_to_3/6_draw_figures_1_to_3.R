# Figures 1 to 3 from the OMIP-102 full stains and fluorescence-minus-one (FMO) controls, CD103 knockout chimeras and unstimulated samples.
# Usage: Rscript 6_draw_figures_1_to_3.R <AutoGating package folder> <fig_data.rds> <control_data.rds> <output folder>
args <- commandArgs( TRUE )
suppressMessages( { pkgload::load_all( args[ 1 ], quiet = TRUE ); library( ggplot2 ); library( patchwork ) } )
D <- readRDS( args[ 2 ] ); K <- readRDS( args[ 3 ] ); out <- args[ 4 ]; dir.create( out, showWarnings = FALSE, recursive = TRUE )
control.donor <- "BP0823685"
font <- "Liberation Sans"
ink <- "#222222"; blue <- "#1F5FA8"; grey <- "#8C8C8C"; red <- "#C4452D"; gold <- "#C98A00"; teal <- "#1B7F79"
names.of <- c( PD1 = "PD-1", HLADR = "HLA-DR", `SSC (Violet)-A` = "SSC-A" )
label.of <- function( m ) if ( m %in% names( names.of ) ) names.of[[ m ]] else m
pop.of <- c( `T cell` = "T cells", CD4 = "CD4 T cells", CD8 = "CD8 T cells", `CD4 Treg` = "Tregs", `CD4 Tconv` = "CD4 Tconv", `B cell` = "B cells",
             `ab T cell` = "αβ T cells", NK = "NK cells", DC = "DC", cDC = "cDC", `CD14 Monocyte` = "CD14 monocytes" )

theme_set( theme_classic( base_size = 7, base_family = font ) + theme(
    axis.text = element_text( size = 6, colour = ink ), axis.title = element_text( size = 7, colour = ink ),
    plot.title = element_text( size = 7, colour = ink, hjust = 0, margin = margin( b = 2 ) ), plot.subtitle = element_text( size = 6, colour = "#5A5A5A", hjust = 0, margin = margin( b = 2 ) ),
    axis.line = element_line( linewidth = 0.3 ), axis.ticks = element_line( linewidth = 0.3 ), axis.ticks.length = unit( 1.5, "pt" ),
    legend.text = element_text( size = 6 ), legend.title = element_text( size = 6 ), legend.key.size = unit( 7, "pt" ), legend.background = element_blank(),
    plot.margin = margin( 3, 4, 3, 3 ), plot.tag = element_text( size = 9, face = "bold" ) ) )

raw.label <- c( "-10k", "-1k", "0", "1k", "10k", "100k", "1M" )
scale.of <- function( axis, m, lim ) {
    at <- D$ticks[[ m ]]; edge <- 0.03 * diff( lim ); keep <- at >= lim[ 1 ] + edge & at <= lim[ 2 ] - ifelse( D$raw >= 1e5, 2, 1 ) * edge
    if ( min( diff( at[ 2:4 ] ) ) < 0.065 * diff( lim ) ) keep[ c( 2, 4 ) ] <- FALSE
    ( if ( axis == "x" ) scale_x_continuous else scale_y_continuous )( breaks = at[ keep ], labels = raw.label[ keep ], limits = lim, expand = c( 0, 0 ), oob = scales::oob_keep )
}
range.of <- function( ... ) { r <- range( unlist( lapply( list( ... ), quantile, c( 0.0005, 0.9995 ), names = FALSE ) ) ); r + c( -0.06, 0.06 ) * diff( r ) }
pct <- function( v ) if ( is.na( v ) ) "" else if ( v > 0 && v < 0.1 ) sprintf( "%.2f%%", v ) else if ( v < 10 ) sprintf( "%.1f%%", v ) else sprintf( "%.0f%%", v )
above <- function( x, t ) 100 * mean( x > t )
curve <- function( x, lim, weight = 1 ) { d <- density( x, from = lim[ 1 ], to = lim[ 2 ], n = 512 ); data.frame( x = d$x, y = d$y * weight ) }
act <- function( m, p ) D$act[ D$act$marker == m & D$act$parent == p, ]
thin <- function( x, n = 40000L ) { set.seed( 1 ); if ( NROW( x ) > n ) x[ sample( NROW( x ), n ), , drop = FALSE ] else x }

# Cells coloured by their local number, on a log scale
cells <- function( x, mx, my, lx, ly, bins = 90L ) {
    i <- pmin( pmax( ceiling( ( x[ , mx ] - lx[ 1 ] ) / diff( lx ) * bins ), 1 ), bins ); j <- pmin( pmax( ceiling( ( x[ , my ] - ly[ 1 ] ) / diff( ly ) * bins ), 1 ), bins )
    d <- as.data.frame( table( i = factor( i, 1:bins ), j = factor( j, 1:bins ) ) ); d <- d[ d$Freq > 0, ]
    d$x <- lx[ 1 ] + ( as.integer( d$i ) - 0.5 ) * diff( lx ) / bins; d$y <- ly[ 1 ] + ( as.integer( d$j ) - 0.5 ) * diff( ly ) / bins; d$v <- log10( d$Freq ) / log10( max( d$Freq, 2 ) )
    ggplot( d, aes( x, y ) ) + geom_tile( aes( fill = v ), width = 1.05 * diff( lx ) / bins, height = 1.05 * diff( ly ) / bins ) +
        scale_fill_gradientn( colours = c( "#C9D3E6", "#7FA3D1", "#2F74B5", "#1D8F8A", "#8CBF3F", "#F2D13C" ), guide = "none" ) +
        scale.of( "x", mx, lx ) + scale.of( "y", my, ly ) + labs( x = label.of( mx ), y = label.of( my ) )
}
note <- function( p, x, y, text, hjust = 0, vjust = 0.5, colour = ink )
    p + annotate( "label", x = x, y = y, label = text, hjust = hjust, vjust = vjust, size = 6 / .pt, family = font, colour = colour, fill = alpha( "white", 0.75 ), label.size = 0, label.padding = unit( 1, "pt" ) )
save <- function( p, name, w, h ) ggsave( file.path( out, name ), p, width = w, height = h, units = "mm", dpi = 400, device = ragg::agg_png, bg = "white" )

# ---- Figure 1 ----------------------------------------------------------------------------------------------------
bimodal <- function( m, p, t, title ) {
    x <- D$pooled[[ p ]][ , m ]; control <- D$fmo[[ m ]][[ p ]][ , m ]; lim <- range.of( x ); fit <- fit.mixture( trim.events( x ), 2L ); o <- order( fit$mean )
    parts <- do.call( rbind, lapply( 1:2, function( k ) { v <- seq( lim[ 1 ], lim[ 2 ], length.out = 400 ); data.frame( x = v, y = fit$weight[ o[ k ] ] * dnorm( v, fit$mean[ o[ k ] ], fit$sd[ o[ k ] ] ), k = c( "Fitted negative", "Fitted positive" )[ k ] ) } ) )
    all <- curve( x, lim )
    ggplot() + geom_line( data = parts, aes( x, y, colour = k ), linetype = "22", linewidth = 0.4 ) + geom_line( data = all, aes( x, y ), linewidth = 0.45, colour = ink ) +
        geom_vline( xintercept = t, colour = blue, linewidth = 0.5 ) + scale_colour_manual( values = c( `Fitted negative` = grey, `Fitted positive` = gold ), name = NULL ) +
        scale.of( "x", m, lim ) + scale_y_continuous( expand = expansion( c( 0, 0.05 ) ), breaks = NULL ) + labs( x = label.of( m ), y = "Density", title = title, subtitle = sprintf( "%s positive", pct( above( x, t ) ) ) )
}
bg <- D$gates$b$b[[ 1 ]]
a1 <- ( bimodal( "CD8", "ab T cell", D$gates$cd4$b[[ 1 ]]$threshold.y, "αβ T cells" ) | bimodal( "IgD", "B cell", bg$threshold.y, "B cells" ) |
        bimodal( "KLRG1", "CD8", act( "KLRG1", "CD8" )$t, "CD8 T cells" ) | bimodal( "CXCR3", "CD8", act( "CXCR3", "CD8" )$t, "CD8 T cells" ) ) + plot_layout( guides = "collect" ) & theme( legend.position = "bottom", legend.margin = margin( -4, 0, 0, 0 ) )

k <- act( "KLRG1", "CD8" )$t; sets <- c( list( `Full stains, pooled` = D$pooled$CD8 ), setNames( lapply( D$donors, `[[`, "CD8" ), paste( "Donor", 1:3 ) ), list( `Donor 1 FMO (check only)` = D$fmo$KLRG1$CD8 ) )
ly <- range.of( D$pooled$CD8[ , "KLRG1" ] ); lx <- range.of( D$pooled$CD8[ , "CD3" ] )
b1 <- wrap_plots( lapply( seq_along( sets ), function( i ) {
    x <- sets[[ i ]]; p <- cells( thin( x, 7000L ), "CD3", "KLRG1", lx, ly ) + geom_hline( yintercept = k, colour = blue, linewidth = 0.5 ) + labs( title = names( sets )[ i ], subtitle = if ( i == 1 ) "Threshold calculated here" else "Same threshold applied" )
    p <- note( p, lx[ 1 ] + 0.04 * diff( lx ), ly[ 2 ] - 0.07 * diff( ly ), pct( above( x[ , "KLRG1" ], k ) ) )
    if ( i > 1 ) p + theme( axis.title.y = element_blank(), axis.text.y = element_blank() ) else p } ), nrow = 1 )

tr <- K$cd103$t[[ "CD4 Treg" ]]; treg <- K$cd103$treg; lim <- range.of( treg$v ); at <- K$cd103$ticks; keep <- at > lim[ 1 ] & at < lim[ 2 ] - 0.03 * diff( lim )
two <- function( i, title, sub, fill = "#E4E7EC" ) { x <- treg$v[ i ]; ggplot( curve( x, lim ), aes( x, y ) ) + geom_area( fill = fill ) + geom_line( linewidth = 0.45 ) + geom_vline( xintercept = tr, colour = blue, linewidth = 0.5 ) +
    scale_x_continuous( breaks = at[ keep ], labels = raw.label[ keep ], limits = lim, expand = c( 0, 0 ), oob = scales::oob_keep ) + scale_y_continuous( expand = expansion( c( 0, 0.05 ) ), breaks = NULL ) + labs( x = "CD103", y = "Density", title = title, subtitle = sprintf( "%s: %s positive", sub, pct( above( x, tr ) ) ) ) }
lung <- treg$tissue == "Lung"; ko <- treg$chimera == "CD103 knockout : CD45.1"; first <- treg$side == "CD45.1+"
c1 <- two( TRUE, "Tregs, all samples pooled", "Threshold calculated here" ) | two( lung & ko & first, "Lung, wild-type cells", "Same threshold" ) |
      two( lung & ko & !first, "Lung, CD103 knockout cells", "Same mice, check only", "#F3D9D3" ) | two( lung & !ko & !first, "Lung, wild-type chimeras", "CD45.2 cells, check only" )

rep.t <- act( "KLRG1", "CD4" )$t
one <- function( p ) { x <- D$donors[[ control.donor ]][[ p ]][ , "KLRG1" ]; f <- D$fmo$KLRG1[[ p ]][ , "KLRG1" ]; lim <- range.of( D$donors[[ control.donor ]][[ "ab T cell" ]][ , "KLRG1" ] )
    d <- rbind( cbind( curve( f, lim ), k = "FMO (check only)" ), cbind( curve( x, lim ), k = "Full stain" ) ); own <- threshold.mixture( trim.events( D$pooled[[ p ]][ , "KLRG1" ] ) )
    ggplot() + geom_area( data = d[ d$k == "FMO (check only)", ], aes( x, y, fill = k ) ) + geom_line( data = d[ d$k == "Full stain", ], aes( x, y, colour = k ), linewidth = 0.45 ) + geom_vline( xintercept = rep.t, colour = blue, linewidth = 0.5 ) +
        ( if ( p == "CD4 Treg" ) geom_vline( xintercept = own, colour = red, linewidth = 0.4, linetype = "22" ) ) +
        scale_fill_manual( values = c( `FMO (check only)` = "#D5D9E0" ), name = NULL ) + scale_colour_manual( values = c( `Full stain` = ink ), name = NULL ) + scale.of( "x", "KLRG1", lim ) + scale_y_continuous( expand = expansion( c( 0, 0.05 ) ), breaks = NULL ) +
        labs( x = "KLRG1", y = "Density", title = paste0( pop.of[[ p ]], if ( p == "ab T cell" ) " (threshold source)" else " (copied)" ), subtitle = sprintf( "Full stain %s, FMO %s", pct( above( x, rep.t ) ), pct( above( f, rep.t ) ) ) ) }
d1 <- ( one( "ab T cell" ) | one( "CD4" ) | one( "CD8" ) | one( "CD4 Treg" ) ) + plot_layout( guides = "collect" ) & theme( legend.position = "bottom", legend.margin = margin( -4, 0, 0, 0 ) )
tagged <- function( p, tag ) wrap_elements( full = p ) + labs( tag = tag )
save( tagged( a1, "A" ) / tagged( b1, "B" ) / tagged( c1, "C" ) / tagged( d1, "D" ) + plot_layout( heights = c( 1.1, 1, 0.9, 1.1 ) ), "Figure_1.png", 183, 185 )
cat( sprintf( "Fig 1: Treg own mixture cut leaves %.1f%% of the FMO above\n", above( D$fmo$KLRG1[[ "CD4 Treg" ]][ , "KLRG1" ], threshold.mixture( trim.events( D$pooled[[ "CD4 Treg" ]][ , "KLRG1" ] ) ) ) ) )

# ---- Figure 2 ----------------------------------------------------------------------------------------------------
fr <- c( 0.05, 0.01, 0.001 ); fr.col <- c( `5%` = blue, `1%` = gold, `0.1%` = teal ); shown <- c( "PD1", "CD25", "ICOS", "CCR4" )
f.grid <- 10^seq( log10( 0.0005 ), log10( 0.2 ), length.out = 25 )
measured <- do.call( rbind, lapply( shown, function( m ) { x <- D$donors[[ control.donor ]][[ "T cell" ]][ , m ]; f <- D$fmo[[ m ]][[ "T cell" ]][ , m ]
    data.frame( marker = label.of( m ), f = 100 * f.grid, fmo = vapply( f.grid, function( q ) above( f, threshold.tail( x, q ) ), 0 ) ) } ) )
row.of <- function( m, first ) {
    x <- D$donors[[ control.donor ]][[ "T cell" ]]; v <- x[ , m ]; f <- D$fmo[[ m ]][[ "T cell" ]][ , m ]; lim <- range.of( v ); peak <- negative.peak( v ); low <- v[ v <= peak ]
    t <- vapply( fr, function( q ) threshold.tail( v, q ), 0 ); names( t ) <- names( fr.col ); full <- curve( v, lim ); mirror <- curve( c( low, 2 * peak - low ), lim, 2 * length( low ) / length( v ) ); fm <- curve( f, lim )
    fm$y <- fm$y * max( mirror$y ) / max( fm$y ); cuts <- data.frame( t = t, f = factor( names( t ), names( fr.col ) ) )
    p1 <- ggplot() + geom_area( data = fm, aes( x, y, fill = "FMO (check only)" ) ) + geom_line( data = full, aes( x, y, colour = "Full stain" ), linewidth = 0.45 ) + geom_line( data = mirror, aes( x, y, colour = "Mirrored negative" ), linewidth = 0.45 ) +
        geom_vline( data = cuts, aes( xintercept = t ), colour = fr.col, linewidth = 0.45 ) +
        scale_fill_manual( values = c( `FMO (check only)` = "#D5D9E0" ), name = NULL ) + scale_colour_manual( values = c( `Full stain` = ink, `Mirrored negative` = red ), name = NULL ) +
        scale.of( "x", m, lim ) + scale_y_continuous( expand = expansion( c( 0, 0.05 ) ), breaks = NULL ) + labs( x = label.of( m ), y = "Density" )
    d <- measured[ measured$marker == label.of( m ), ]; at <- data.frame( f = 100 * fr, fmo = vapply( t, function( q ) above( f, q ), 0 ) )
    p2 <- ggplot( d, aes( f, fmo ) ) + geom_abline( slope = 1, intercept = 0, linetype = "22", linewidth = 0.3, colour = grey ) + geom_line( linewidth = 0.45, colour = ink ) + geom_point( data = at, colour = fr.col, size = 1.4 ) +
        scale_x_log10( breaks = c( 0.1, 1, 10 ), labels = c( "0.1", "1", "10" ), limits = c( 0.05, 25 ) ) + scale_y_log10( breaks = c( 0.1, 1, 10 ), labels = c( "0.1", "1", "10" ), limits = c( 0.03, 25 ), oob = scales::oob_keep ) + labs( x = "Tail fraction f (%)", y = "FMO cells above (%)" )
    lx <- range.of( x[ , "CD3" ] ); ly <- lim; p3 <- cells( thin( x ), "CD3", m, lx, ly ) + geom_hline( yintercept = t, colour = fr.col, linewidth = 0.45 )
    for ( q in 1:3 ) p3 <- note( p3, lx[ 2 ] - 0.02 * diff( lx ), ly[ 2 ] - ( 0.05 + 0.1 * ( 3 - q ) ) * diff( ly ), sprintf( "f = %s: %s", names( t )[ q ], pct( above( v, t[ q ] ) ) ), hjust = 1, colour = c( blue, "#8A5F00", teal )[ q ] )
    if ( first ) { p1 <- p1 + labs( title = "Thresholds calculated on the full stain" ); p2 <- p2 + labs( title = "Check: same thresholds on the FMO" ); p3 <- p3 + labs( title = "Full stain cells above each threshold" ) }
    list( p1, p2, p3 ) }
rows <- unlist( lapply( seq_along( shown ), function( i ) row.of( shown[ i ], i == 1 ) ), recursive = FALSE )
a2 <- wrap_plots( rows, ncol = 3, widths = c( 1.25, 0.9, 1 ) ) + plot_layout( guides = "collect" ) & theme( legend.position = "bottom", legend.margin = margin( -4, 0, 0, 0 ) )

pairs <- D$act; pairs$fmo.cut <- pairs$fmo.pos <- pairs$pos <- pairs$left <- NA
for ( i in seq_len( nrow( pairs ) ) ) { m <- pairs$marker[ i ]; p <- pairs$parent[ i ]; f <- D$fmo[[ m ]][[ p ]][ , m ]; v <- D$donors[[ control.donor ]][[ p ]][ , m ]
    pairs$fmo.cut[ i ] <- quantile( f, 0.995 ); pairs$fmo.pos[ i ] <- above( v, pairs$fmo.cut[ i ] ); pairs$pos[ i ] <- above( v, pairs$t[ i ] ); pairs$left[ i ] <- above( f, pairs$t[ i ] ) }
write.csv( pairs[ c( "marker", "parent", "alg", "on", "t", "fmo.cut", "left", "pos", "fmo.pos", "reason" ) ], file.path( out, "cuts_against_fmo.csv" ), row.names = FALSE )
kind <- c( mixture = "Mixture", blend = "Blend", robust_tail = "Tail", positive_tail = "Positive tail", replicate = "Copied from a larger population" ); pairs$kind <- factor( kind[ pairs$alg ], unname( kind ) )
pairs$name <- paste( vapply( pairs$marker, label.of, "" ), pop.of[ pairs$parent ], sep = ", " ); far <- pairs[ abs( pairs$pos - pairs$fmo.pos ) > 15, ]
b2 <- ggplot( pairs, aes( fmo.pos, pos ) ) + geom_abline( slope = 1, intercept = 0, linetype = "22", linewidth = 0.3, colour = grey ) + geom_point( aes( shape = kind, colour = kind ), size = 1.5, stroke = 0.5 ) +
    geom_text( data = far, aes( label = name ), hjust = c( 0.5, 1 )[ 1 + ( far$fmo.pos > 80 ) ], nudge_y = 6, size = 6 / .pt, family = font ) + scale_shape_manual( values = c( 16, 17, 15, 5, 1 ), name = NULL, drop = FALSE ) + scale_colour_manual( values = c( blue, gold, teal, red, ink ), name = NULL, drop = FALSE ) +
    scale_x_continuous( limits = c( 0, 102 ), expand = c( 0.02, 0 ) ) + scale_y_continuous( limits = c( 0, 102 ), expand = c( 0.02, 0 ) ) + labs( x = "Above the FMO 99.5th percentile (%)", y = "Above the calculated gate (%)" ) + theme( legend.position = "right" )

lowest <- 0.01; pairs$shown <- pmax( pairs$left, lowest )
set.seed( 3 ); c2 <- ggplot( pairs, aes( shown, kind, colour = kind, shape = kind ) ) + geom_vline( xintercept = 0.5, linetype = "22", linewidth = 0.3, colour = grey ) + geom_point( size = 1.5, stroke = 0.5, position = position_jitter( height = 0.18, width = 0 ) ) +
    scale_shape_manual( values = c( 16, 17, 15, 5, 1 ), guide = "none", drop = FALSE ) + scale_colour_manual( values = c( blue, gold, teal, red, ink ), guide = "none", drop = FALSE ) + scale_y_discrete( limits = rev( levels( pairs$kind ) ), labels = function( v ) sub( "Copied from a larger population", "Copied", v ) ) +
    scale_x_log10( breaks = c( 0.01, 0.1, 0.5, 1, 5 ), labels = c( "≤0.01", "0.1", "0.5", "1", "5" ), limits = c( 0.008, max( 10, 1.5 * pairs$shown ) ) ) +
    geom_text( data = pairs[ which.max( pairs$left ), ], aes( label = paste0( sub( "PD1", "PD-1", marker ), ", ", sub( "cell$", "cells", parent ) ) ), position = position_nudge( y = 0.32 ), hjust = 0.8, size = 6 / .pt, colour = ink, family = font ) + labs( x = "FMO cells above the full stain gate (%)", y = NULL )
cat( sprintf( "%d gates: FMO above at most 0.5%% in %d, at most 1%% in %d; median difference in %% positive %.1f\n", nrow( pairs ), sum( pairs$left <= 0.5 ), sum( pairs$left <= 1 ), median( pairs$pos - pairs$fmo.pos ) ) )
k <- K$cd103$mice; k <- k[ k$tissue %in% c( "Lung", "Spleen" ) & k$cells >= 50, ]; k$pop <- factor( pop.of[ k$parent ], c( "Tregs", "CD8 T cells", "CD4 Tconv" ) )
k$geno <- factor( ifelse( k$chimera == "CD103 knockout : CD45.1" & k$side == "CD45.1-", "Knockout", "Wild type" ), c( "Knockout", "Wild type" ) )
set.seed( 2 ); d2 <- ggplot( k, aes( pct, geno, colour = geno, shape = geno ) ) + geom_point( size = 1.3, stroke = 0.5, position = position_jitter( height = 0.2, width = 0 ) ) + facet_grid( pop ~ tissue, switch = "y" ) +
    scale_colour_manual( values = c( Knockout = red, `Wild type` = ink ), guide = "none" ) + scale_shape_manual( values = c( Knockout = 16, `Wild type` = 1 ), guide = "none" ) + scale_x_continuous( limits = c( 0, NA ), expand = expansion( c( 0.04, 0.06 ) ) ) +
    labs( x = "Cells above the CD103 gate (%)", y = NULL ) + theme( strip.background = element_blank(), strip.placement = "outside", strip.text = element_text( size = 6, colour = ink ), panel.spacing = unit( 4, "pt" ) )
u <- K$cyto[ K$cyto$parent %in% c( "T cell", "CD8" ), ]; u$pop <- factor( pop.of[ u$parent ], c( "T cells", "CD8 T cells" ) ); u$marker <- factor( sub( "IFNg", "IFNγ", u$marker ), rev( c( "IFNγ", "IL-2", "TNF", "IL-4", "IL-5", "IL-10" ) ) )
u$group <- factor( ifelse( u$kind == "Stimulated", "Stimulated", ifelse( grepl( "Scurfy", u$sample ), "Unstimulated, scurfy", "Unstimulated, control" ) ), c( "Stimulated", "Unstimulated, control", "Unstimulated, scurfy" ) ); u$shown <- pmax( u$pct, lowest )
set.seed( 2 ); e2 <- ggplot( u, aes( shown, marker, colour = group, shape = group, size = group ) ) + geom_vline( xintercept = 0.5, linetype = "22", linewidth = 0.3, colour = grey ) + geom_point( stroke = 0.5, position = position_jitter( height = 0.2, width = 0 ) ) + facet_wrap( ~ pop, nrow = 1 ) +
    scale_colour_manual( values = c( "#A9B1BD", red, red ), name = NULL ) + scale_shape_manual( values = c( 16, 16, 1 ), name = NULL ) + scale_size_manual( values = c( 0.7, 1.5, 1.5 ), name = NULL ) +
    scale_x_log10( breaks = c( 0.01, 0.1, 1, 10, 100 ), labels = c( "≤0.01", "0.1", "1", "10", "100" ), limits = c( 0.008, 130 ) ) + labs( x = "Cells above the gate calculated on the stimulated samples (%)", y = NULL ) +
    theme( strip.background = element_blank(), strip.text = element_text( size = 6, colour = ink ), legend.position = "bottom", legend.margin = margin( -4, 0, 0, 0 ), panel.spacing = unit( 8, "pt" ) )
save( tagged( a2, "A" ) / ( tagged( b2, "B" ) + tagged( c2, "C" ) + plot_layout( widths = c( 1.25, 1 ) ) ) / ( tagged( d2, "D" ) + tagged( e2, "E" ) + plot_layout( widths = c( 1, 1.25 ) ) ) + plot_layout( heights = c( 3, 1.15, 1.15 ) ), "Figure_2.png", 183, 245 )

# ---- Figure 3 ----------------------------------------------------------------------------------------------------
threshold.line <- function( line, at, axis, lim ) {
    v <- seq( lim[ 1 ], lim[ 2 ], length.out = 200 )
    e <- if ( is.null( line ) || !is.matrix( line ) ) rep( at, 200 ) else approx( line[ , 1 ], line[ , 2 ], v, rule = 2 )$y
    if ( axis == "x" ) data.frame( x = e, y = v ) else data.frame( x = v, y = e ) }
cross <- function( g, p, corners, title, sub, x = D$pooled[[ p ]], n = 40000L ) {
    mx <- g$def$gate.marker.x; my <- g$def$gate.marker.y; b <- g$b[[ 1 ]]; full <- D$pooled[[ p ]]; lx <- range.of( full[ , mx ] ); ly <- range.of( full[ , my ] )
    curve.at <- function( k ) { for ( q in g$b ) if ( is.matrix( q[[ k ]] ) ) return( q[[ k ]] ); NULL }
    cx <- curve.at( "curve.x" ); cy <- curve.at( "curve.y" ); X <- threshold.line( cx, b$threshold.x, "x", ly ); Y <- threshold.line( cy, b$threshold.y, "y", lx )
    main <- cells( thin( x, n ), mx, my, lx, ly ) + geom_path( data = X, colour = blue, linewidth = 0.5 ) + geom_path( data = Y, colour = blue, linewidth = 0.5 )
    right <- x[ , mx ] > approx( X$y, X$x, x[ , my ], rule = 2 )$y; up <- x[ , my ] > approx( Y$x, Y$y, x[ , mx ], rule = 2 )$y; share <- c( ll = mean( !right & !up ), lr = mean( right & !up ), ul = mean( !right & up ), ur = mean( right & up ) ) * 100
    pos <- list( ll = c( 0.03, 0.05, 0 ), lr = c( 0.97, 0.05, 1 ), ul = c( 0.03, 0.95, 0 ), ur = c( 0.97, 0.95, 1 ) )
    for ( q in names( corners ) ) main <- note( main, lx[ 1 ] + pos[[ q ]][ 1 ] * diff( lx ), ly[ 1 ] + pos[[ q ]][ 2 ] * diff( ly ), sprintf( "%s %s", corners[[ q ]], pct( share[[ q ]] ) ), hjust = pos[[ q ]][ 3 ] )
    side <- theme( axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(), plot.margin = margin( 0, 0, 0, 0 ) )
    top <- ggplot( curve( x[ , mx ], lx ), aes( x, y ) ) + geom_area( fill = "#E4E7EC" ) + geom_line( linewidth = 0.4 ) + geom_vline( xintercept = b$threshold.x, colour = blue, linewidth = 0.45 ) + scale.of( "x", mx, lx ) + scale_y_continuous( expand = c( 0, 0 ) ) + side + labs( title = title, subtitle = sub )
    rgt <- ggplot( curve( x[ , my ], ly ), aes( y, x ) ) + geom_area( orientation = "y", fill = "#E4E7EC" ) + geom_path( linewidth = 0.4 ) + geom_hline( yintercept = b$threshold.y, colour = blue, linewidth = 0.45 ) + scale.of( "y", my, ly ) + scale_x_continuous( expand = c( 0, 0 ) ) + side
    wrap_elements( full = ( top + plot_spacer() + main + rgt + plot_layout( ncol = 2, widths = c( 4, 1 ), heights = c( 1, 4 ) ) ) & theme( plot.margin = margin( 1, 1, 1, 1 ) ) ) }
G <- D$gates
a3 <- cross( G$tb, "Leukocyte", c( ll = "Other", lr = "B", ul = "T" ), "Leukocytes", "x mixture, y mixture" ) | cross( G$cd4, "ab T cell", c( ll = "DN", lr = "CD4", ul = "CD8" ), "αβ T cells", "x mixture on T cells, y mixture" ) |
      cross( G$b, "B cell", c( ll = "DN", lr = "Switched", ul = "Naive", ur = "MZ" ), "B cells", "x mixture on leukocytes, y mixture" )
b3 <- cross( G$mono, "Non-T non-B", c( ll = "DN", lr = "CD14", ul = "CD16", ur = "Both" ), "Non-T non-B cells", "x tail, y mixture" ) | cross( G$mait, "ab T cell", c( ur = "MAIT" ), "αβ T cells", "x mixture, y tail" ) |
      cross( G$treg, "CD4", c( ul = "Treg" ), "CD4 T cells", "x blend, y blend", x = D$donors[[ control.donor ]]$CD4, n = 30000L ) | cross( G$treg, "CD4", c( ul = "Treg" ), "CD4 T cells, CD25 FMO", "same gate, check only", x = D$fmo$CD25$CD4, n = 30000L )
m <- D$pooled[[ "CD4 Tconv" ]]; b <- G$mem$b[[ 1 ]]; ry <- range.of( m[ , "CD45RA" ] ); rx <- range.of( m[ , "CCR7" ] ); cy <- Filter( is.matrix, lapply( G$mem$b, `[[`, "curve.y" ) ); at <- if ( length( cy ) ) approx( cy[[ 1 ]][ , 1 ], cy[[ 1 ]][ , 2 ], m[ , "CCR7" ], rule = 2 )$y else rep( b$threshold.y, nrow( m ) )
neg <- m[ , "CD45RA" ] <= at
s1 <- ggplot( curve( m[ , "CD45RA" ], ry ), aes( x, y ) ) + geom_area( fill = "#E4E7EC" ) + geom_line( linewidth = 0.4 ) + geom_vline( xintercept = b$threshold.y, colour = blue, linewidth = 0.5 ) + scale.of( "x", "CD45RA", ry ) + scale_y_continuous( expand = expansion( c( 0, 0.05 ) ), breaks = NULL ) + labs( x = "CD45RA", y = "Density", title = "1. Split CD4 Tconv on CD45RA", subtitle = "mixture" )
h <- rbind( cbind( curve( m[ neg, "CCR7" ], rx ), k = "CD45RA−" ), cbind( curve( m[ !neg, "CCR7" ], rx ), k = "CD45RA+" ) )
s2 <- ggplot( h, aes( x, y, colour = k, linetype = k ) ) + geom_line( linewidth = 0.45 ) + geom_vline( xintercept = b$threshold.x, colour = blue, linewidth = 0.5 ) + scale_colour_manual( values = c( `CD45RA−` = ink, `CD45RA+` = grey ), name = NULL ) + scale_linetype_manual( values = c( `CD45RA−` = "solid", `CD45RA+` = "22" ), name = NULL ) +
    scale.of( "x", "CCR7", rx ) + scale_y_continuous( expand = expansion( c( 0, 0.05 ) ), breaks = NULL ) + labs( x = "CCR7", y = "Density", title = "2. Set CCR7 on the CD45RA− cells", subtitle = "mixture" ) + theme( legend.position = c( 0.2, 0.85 ) )
s3 <- cross( G$mem, "CD4 Tconv", c( ll = "EM", lr = "CM", ul = "TEMRA", ur = "Naive" ), "3. Both thresholds", "applied to all CD4 Tconv" )
c3 <- wrap_elements( full = s1 | s2 ) + s3 + plot_layout( widths = c( 2.1, 1 ) )
save( tagged( a3 | cross( G$nk, "NK", c( ul = "Bright", lr = "Dim" ), "NK cells", "x mixture, y mixture" ), "A" ) / tagged( b3, "B" ) / tagged( c3, "C" ) + plot_layout( heights = c( 1, 1, 1 ) ), "Figure_3.png", 183, 170 )
