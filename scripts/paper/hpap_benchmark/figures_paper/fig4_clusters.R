# fig4_clusters.R
#
# Figure 4: how well clusterings named from their markers reproduce the drawn
# populations, what it costs to divide the cells more finely, and how much both methods
# depend on the other samples of an analysis.
#
#   A  Mean F1 against the drawn gates and number of clusters, for every configuration,
#      donors outside training.  Lines: the AutoGating models.
#   B  Clusters per named population.
#   C  Reproducibility, on 21 mouse spleens (../reproducibility): one constant sample is
#      analysed ten times with four changing companions.  Left, cells of the constant
#      sample that change group between two runs; right, Tregs of every sample by genotype.
#   D  Clusters beyond the largest of each name, by class, for cfg$naming.shown.
#
# Inputs: naming/scores_configurations.csv (13_name_clusters.R),
# naming/cost_of_splitting.csv (15_cost_of_splitting.R) and, in cfg$reproducibility.dir,
# reproducibility_pairs.csv and reproducibility_tregs.csv.
# Output: figures_paper/Fig4.png.

source( "figures_paper/figure_theme.R" )

colours <- c( "FlowSOM metaclusters" = "#D95F02", "FlowSOM nodes" = "#B58900", "PhenoGraph" = "#E7298A" )
shapes <- c( "FlowSOM metaclusters" = 21, "FlowSOM nodes" = 24, "PhenoGraph" = 22 )

# ---- A --------------------------------------------------------------------------------

level.names <- c( L1 = "8 lineages", L2 = "20 subsets", L3 = "67 activation states" )
f <- fread( file.path( cfg$out.dir, "naming", "scores_configurations.csv" ) )
f[ , level := factor( level.names[ level ], level.names ) ]
m <- f[ method %in% names( model.lines ) ][ , model := factor( method, names( model.lines ) ) ]
f <- f[ n.clusters > 0 ][ , family := family( method ) ]
pA <- ggplot( f, aes( n.clusters, mean.f1 ) ) +
    geom_hline( data = m, aes( yintercept = mean.f1, linetype = model ), colour = model.colour, linewidth = 0.6 ) +
    geom_point( aes( fill = family, shape = family ), colour = "grey20", stroke = 0.25, size = 1.6 ) +
    facet_wrap( ~ level ) + x.clusters() +
    scale_y_continuous( "Mean F1 against the drawn gates", limits = c( 0, 0.8 ), breaks = seq( 0, 0.8, 0.2 ) ) +
    scale_fill_manual( values = colours ) + scale_shape_manual( values = shapes ) + scale_linetype_manual( values = model.lines ) +
    guides( fill = guide_legend( order = 1, override.aes = list( size = 2 ) ), shape = guide_legend( order = 1 ), linetype = model.guide ) +
    theme_clusters() + theme( legend.position = "bottom", legend.box = "vertical", legend.margin = margin( 1, 0, 0, 0 ) )

# ---- B --------------------------------------------------------------------------------

cost <- fread( file.path( cfg$out.dir, "naming", "cost_of_splitting.csv" ) )
pB <- ggplot( cost[ version == "A" ][ , family := family( method ) ], aes( n.clusters, clusters.per.population, fill = family, shape = family ) ) +
    geom_point( colour = "grey20", stroke = 0.25, size = 1.6 ) + x.clusters() +
    scale_y_log10( "Clusters per named population", breaks = c( 1, 2, 5, 10, 20, 50, 100 ), limits = c( 0.9, 130 ),
        minor_breaks = log.ticks( 1, 130 ), guide = minor ) +
    scale_fill_manual( values = colours, guide = "none" ) + scale_shape_manual( values = shapes, guide = "none" ) + theme_clusters()

# ---- C --------------------------------------------------------------------------------

methods <- c( "AutoGating", "FlowSOM" )
by.method <- function( p ) p +
    geom_point( aes( fill = method, shape = method ), position = position_jitter( width = 0.24, height = 0 ), colour = "grey20", stroke = 0.2, size = 1.1, alpha = 0.7 ) +
    scale_x_discrete( NULL, labels = c( AutoGating = "Auto-\nGating", FlowSOM = "Flow-\nSOM" ) ) +
    scale_fill_manual( values = c( AutoGating = model.colour, FlowSOM = "#D95F02" ), guide = "none" ) +
    scale_shape_manual( values = c( AutoGating = 23, FlowSOM = 21 ), guide = "none" ) + theme_clusters()
set.seed( 1 )
r <- fread( file.path( cfg$reproducibility.dir, "reproducibility_pairs.csv" ) )[ varied == "companions" ]
r[ , `:=`( method = factor( method, methods ), sample = factor( constant_sample, c( "wild type", "scurfy" ), c( "Wild-type sample", "Scurfy sample" ) ) ) ]
pC1 <- by.method( ggplot( r, aes( method, cells_changing_group_pct ) ) ) +
    stat_summary( fun = median, geom = "crossbar", width = 0.7, linewidth = 0.35 ) + facet_wrap( ~ sample ) +
    scale_y_continuous( "Cells that change group\nbetween two runs (%)", limits = c( 0, NA ) ) +
    theme( plot.tag.location = "plot", plot.tag.position = c( -0.24, 0.985 ) )

v <- fread( file.path( cfg$reproducibility.dir, "reproducibility_tregs.csv" ) )
v[ , `:=`( method = factor( method, methods ), genotype = factor( ifelse( scurfy, "Scurfy mice", "Mice with Tregs" ), c( "Mice with Tregs", "Scurfy mice" ) ),
           shown = pmax( tregs_pct_of_cd4, 0.01 ) ) ]
pC2 <- by.method( ggplot( v, aes( method, shown ) ) + geom_hline( yintercept = 1, colour = "grey40", linewidth = 0.35, linetype = "22" ) ) +
    facet_wrap( ~ genotype ) +
    scale_y_log10( "Tregs (% of CD4 T cells)", breaks = c( 0.01, 0.1, 1, 10, 100 ), labels = c( "<0.01", "0.1", "1", "10", "100" ), limits = c( 0.008, 120 ),
        minor_breaks = log.ticks( 0.01, 120 ), guide = minor ) +
    theme( plot.tag = element_blank() )

# ---- D --------------------------------------------------------------------------------

shown <- as.data.table( cfg$naming.shown )
class.names <- c( batch.driven = "Batch-driven", over.split = "Over-split", distinct = "Distinct", untestable = "Too few cells" )
d <- melt( merge( shown, cost, by = c( "method", "grid", "k", "version" ) ), id.vars = c( "label", "beyond.largest" ), measure.vars = names( class.names ),
           variable.name = "class", value.name = "share" )
d[ , `:=`( class = factor( class.names[ as.character( class ) ], rev( class.names ) ), label = factor( label, rev( shown$label ) ) ) ]
pD <- ggplot( d, aes( share, label, fill = class ) ) + geom_col( width = 0.7, colour = "grey30", linewidth = 0.2 ) +
    geom_text( data = unique( d[ , .( label, beyond.largest ) ] ), aes( 1.02, label, label = ifelse( beyond.largest >= 1000, sprintf( "%.1fk", beyond.largest / 1000 ), beyond.largest ) ),
               inherit.aes = FALSE, hjust = 0, size = 7 / .pt ) +
    scale_x_continuous( "Clusters beyond one per name (number at right)", labels = scales::percent, limits = c( 0, 1.14 ), breaks = seq( 0, 1, 0.25 ), expand = c( 0, 0 ) ) +
    scale_fill_manual( values = c( "Batch-driven" = "#A63603", "Over-split" = "#FDAE6B", "Distinct" = "#6BAED6", "Too few cells" = "white" ), breaks = unname( class.names ) ) +
    labs( y = NULL ) + theme_clusters() +
    theme( legend.position = "top", legend.key.width = grid::unit( 0.34, "cm" ), panel.grid.major.y = element_blank(), axis.ticks.y = element_blank() )

fig <- free( pA ) / free( ( pB | pC1 | pC2 ) + plot_layout( widths = c( 0.8, 1, 1 ) ) ) / pD + plot_layout( heights = c( 1.15, 1, 0.75 ) ) +
    plot_annotation( tag_levels = list( c( "A", "B", "C", "", "D" ) ) )
save.figure( fig, "Fig4.png", height = 200 / 25.4 )
