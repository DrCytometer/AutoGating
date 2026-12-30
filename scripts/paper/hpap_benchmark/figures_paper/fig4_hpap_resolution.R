# fig4_hpap_resolution.R
#
# Figure 4: a FlowJo gating strategy converted into an AutoGating model,
# against FlowSOM and PhenoGraph, on the HPAP cohort.
#
#   A  Populations separated against the number of clusters, per level of
#      the hierarchy (L1 lineages, L2 subsets, L3 activation states within
#      subsets), under two criteria: oracle F1 of at least 0.8, and "owns a
#      cluster" (oracle recall of at least 0.5).  A clustering configuration
#      separates a population when it does so in at least 3 of its seeds.
#      Catch-all populations are not counted.  AutoGating is one point per
#      level, at the number of populations of that level.
#   B  F1 of each L2 population against the FlowJo gating: AutoGating, and
#      FlowSOM, FlowSOM nodes and PhenoGraph at the figure configurations
#      (median over seeds; clusterings with oracle annotation).
#   C  Clusters beyond the largest of each oracle population, in seed 1 of
#      the configurations that 04c_separation.R chose at L2 (first to
#      separate every subset, or the best), by class: batch-driven (one donor or
#      instrument dominates), over-split (no density gap to its nearest
#      cluster of the same label, dip test), distinct, untestable.
#
# The neighbourhood measures are in Supplementary Figure 4
# (figS4_hpap_reliability.R).
#
# Inputs in cfg$out.dir: scores_populations.csv,
# separation/extraneous_summary.csv.
# Output: figures_paper/Fig4.png.
# Run in R from the scripts folder: source( "figures_paper/fig4_hpap_resolution.R" )

source( file.path( "figures_paper", "figure_theme.R" ) )

fig.flowsom    <- list( grid = 10L, k = 40L )
fig.nodes.grid <- 20L
fig.phenograph <- 30L

sp <- fread( file.path( cfg$out.dir, "scores_populations.csv" ) )
sp[ , family := fcase( method == "FlowSOM", "FlowSOM metaclusters",
                       method == "FlowSOM nodes", "FlowSOM nodes",
                       method == "PhenoGraph", "PhenoGraph",
                       default = "AutoGating" ) ]
level.names <- c( L1 = "L1 lineages", L2 = "L2 subsets", L3 = "L3 activation states" )

# ---- A: populations separated ---------------------------------------------------

s <- sp[ !population %in% catch.all ]
per.pop <- s[ , .( f1.pass  = sum( f1 >= 0.8, na.rm = TRUE ) >= min( 3L, .N ),
                   own.pass = sum( recall >= 0.5, na.rm = TRUE ) >= min( 3L, .N ),
                   n.clusters = as.numeric( stats::median( n.clusters ) ) ),
              by = .( family, grid, k, level, population ) ]
sep <- per.pop[ , .( "Oracle F1 \u2265 0.8" = mean( f1.pass ), "Owns a cluster" = mean( own.pass ),
                     n.clusters = as.numeric( stats::median( n.clusters ) ), n.pop = .N ),
                by = .( family, grid, k, level ) ]
sep[ family == "AutoGating", n.clusters := as.numeric( n.pop ) ]
sep <- melt( sep, measure.vars = c( "Oracle F1 \u2265 0.8", "Owns a cluster" ),
             variable.name = "criterion", value.name = "separated" )
sep[ , level := factor( level.names[ level ], level.names ) ]
fwrite( sep, file.path( paper.dir, "Fig4A_separated.csv" ) )

fam.order <- c( "AutoGating", "FlowSOM metaclusters", "FlowSOM nodes", "PhenoGraph" )
pA <- ggplot( sep[ family != "AutoGating" ], aes( n.clusters, separated, colour = family, shape = family ) ) +
    geom_point( size = 1.1, alpha = 0.8, fill = NA ) +
    geom_point( data = sep[ family == "AutoGating" ], size = 2.6, fill = method.colours[[ "AutoGating" ]],
                colour = "black" ) +
    scale_x_log10( breaks = c( 10, 100, 1000 ), labels = c( "10", "100", "1k" ) ) +
    scale_y_continuous( limits = c( 0, 1 ), breaks = c( 0, 0.5, 1 ), labels = c( "0", "50%", "100%" ) ) +
    scale_colour_manual( values = method.colours, limits = fam.order, name = NULL ) +
    scale_shape_manual( values = method.shapes, limits = fam.order, name = NULL ) +
    facet_grid( criterion ~ level ) +
    labs( x = "Clusters (AutoGating: populations in the level)", y = "Populations separated" ) +
    theme_paper() + theme( legend.position = "top", strip.text.y = element_text( size = 7 ),
                           panel.border = element_rect( fill = NA, colour = "grey70" ) )

# ---- B: F1 per L2 population -------------------------------------------------------

lab <- function( d ) d[ , .( f1 = stats::median( f1 ), n.reference = n.reference[ 1 ] ), by = .( population ) ]
b <- rbind(
    cbind( labelling = "AutoGating", lab( sp[ family == "AutoGating" & level == "L2" ] ) ),
    cbind( labelling = sprintf( "FlowSOM %dx%d, k %d", fig.flowsom$grid, fig.flowsom$grid, fig.flowsom$k ),
           lab( sp[ family == "FlowSOM metaclusters" & level == "L2" & grid == fig.flowsom$grid & k == fig.flowsom$k ] ) ),
    cbind( labelling = sprintf( "FlowSOM %dx%d nodes", fig.nodes.grid, fig.nodes.grid ),
           lab( sp[ family == "FlowSOM nodes" & level == "L2" & grid == fig.nodes.grid ] ) ),
    cbind( labelling = sprintf( "PhenoGraph k %d", fig.phenograph ),
           lab( sp[ family == "PhenoGraph" & level == "L2" & k == fig.phenograph ] ) ) )
b <- b[ !population %in% catch.all ]
b[ , labelling := factor( labelling, unique( labelling ) ) ]
pop.order <- b[ labelling == "AutoGating" ][ order( n.reference ) ]
b[ , population := factor( sprintf( "%s (%s)", population, format( n.reference, big.mark = ",", trim = TRUE ) ),
                           sprintf( "%s (%s)", pop.order$population, format( pop.order$n.reference, big.mark = ",", trim = TRUE ) ) ) ]
fwrite( b, file.path( paper.dir, "Fig4B_f1.csv" ) )

pB <- ggplot( b, aes( labelling, population, fill = f1 ) ) +
    geom_tile( colour = "white" ) +
    geom_text( aes( label = sprintf( "%.2f", f1 ), colour = f1 > 0.55 ), size = 2.3 ) +
    scale_colour_manual( values = c( "TRUE" = "white", "FALSE" = "black" ), guide = "none" ) +
    scale_fill_viridis_c( option = "mako", direction = -1, limits = c( 0, 1 ), name = "F1" ) +
    scale_x_discrete( position = "top", labels = function( x ) {
        x <- sub( "^FlowSOM ", "FlowSOM\n", x ); x <- sub( ", k ", "\nk ", x )
        x <- sub( " nodes$", "\nnodes", x ); sub( "^PhenoGraph ", "PhenoGraph\n", x ) } ) +
    labs( x = NULL, y = "L2 population (reference events)" ) +
    theme_paper() + theme( axis.line = element_blank(), axis.ticks = element_blank(),
                           legend.position = "bottom", legend.key.width = grid::unit( 0.6, "cm" ),
                           legend.title.position = "top" )

# ---- C: clusters beyond one per population ---------------------------------------------

ex <- fread( file.path( cfg$out.dir, "separation", "extraneous_summary.csv" ) )[ beyond.largest > 0 & level == "L2" ]
ex[ , label := sprintf( "%s (%d clusters)",
                        fcase( method == "FlowSOM", sprintf( "FlowSOM %dx%d, k %d", grid, grid, k ),
                               method == "FlowSOM nodes", sprintf( "FlowSOM %dx%d nodes", grid, grid ),
                               default = sprintf( "PhenoGraph k %d", k ) ),
                        clusters ) ]
ex <- unique( ex, by = "label" )[ order( clusters ) ]
classes <- c( "batch.driven", "over.split", "distinct", "untestable" )
class.names <- c( batch.driven = "batch-driven", over.split = "over-split", distinct = "distinct", untestable = "untestable" )
e <- melt( ex, id.vars = c( "label", "beyond.largest" ), measure.vars = classes, variable.name = "class", value.name = "n" )
e[ , class := factor( class.names[ as.character( class ) ], rev( class.names ) ) ]
e[ , label := factor( label, ex$label ) ]
fwrite( ex, file.path( paper.dir, "Fig4C_extraneous.csv" ) )
class.colours <- c( "batch-driven" = "#E41A1C", "over-split" = "#FDB462", distinct = "#80B1D3", untestable = "#F0F0F0" )
pE <- ggplot( e, aes( n / beyond.largest, label, fill = class ) ) +
    geom_col( width = 0.7, colour = "grey40", linewidth = 0.2 ) +
    geom_text( data = ex, aes( x = 1.01, y = label, label = beyond.largest ), inherit.aes = FALSE,
               hjust = 0, size = 2.3 ) +
    scale_fill_manual( values = class.colours, breaks = unname( class.names ), name = NULL ) +
    scale_x_continuous( labels = function( x ) paste0( 100 * x, "%" ), limits = c( 0, 1.08 ), breaks = c( 0, 0.5, 1 ) ) +
    labs( x = "Clusters beyond one per population (number at right)", y = NULL,
          title = "L2 configurations separating the most subsets" ) +
    theme_paper() + theme( legend.position = "right" )

# ---- Layout ----------------------------------------------------------------------------

fig <- pA / ( pB + plot_spacer() + plot_layout( widths = c( 1, 0.45 ) ) ) / pE + plot_layout( heights = c( 1, 1.8, 0.6 ) ) +
    plot_annotation( tag_levels = "A" )
save.figure( fig, "Fig4.png", height = 8.8 )
