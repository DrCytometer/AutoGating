# fig_models.R
#
# The three AutoGating models of the HPAP benchmark side by side: built from the
# marker names, converted from the FlowJo workspace, and converted and then reviewed
# gate by gate.
#
#   A  Mean F1 against the drawn gates per level of the hierarchy, donors outside
#      training, with the best setting of each clustering (oracle annotation).
#      "All": the populations of hpap_levels.csv and hpap_activation.csv.
#      "Shared": those that the marker-names model also has.
#   B  F1 of every shared L2 population, donors outside training.
#   C  Published disease findings recovered (same direction, p <= 0.05), among the
#      populations that all three models have.
#   D  Cells whose L2 label changes when a model is trained again on other cells of the
#      same donors, or on other donors: one point per pair of trainings.
#
# Inputs: <out.dir>/automated/summary (summary.R).
# Output: Fig_models.png in the same folder.

source( file.path( "figures_paper", "figure_theme.R" ) )
paper.dir <- file.path( cfg$out.dir, "automated", "summary" )
tab <- function( f ) fread( file.path( paper.dir, f ) )

models <- c( "names only" = "Marker names", "converted" = "FlowJo converted", "reviewed" = "Converted, user edited" )
of.method <- c( "AutoGating, names only" = models[[ 1L ]], "AutoGating, converted" = models[[ 2L ]],
                "AutoGating, converted and reviewed" = models[[ 3L ]], "FlowSOM" = "FlowSOM metaclusters",
                "FlowSOM nodes" = "FlowSOM nodes", "PhenoGraph" = "PhenoGraph" )
colours <- c( stats::setNames( c( "#66C2A5", "#1B9E77", "#00563F" ), models ),
              method.colours[ c( "FlowSOM metaclusters", "FlowSOM nodes", "PhenoGraph", "FlowJo" ) ], "Authors' table" = "#A6761D" )
shapes <- c( stats::setNames( c( 21, 23, 22 ), models ), method.shapes[ c( "FlowSOM metaclusters", "FlowSOM nodes", "PhenoGraph" ) ] )
shapes[ 4:6 ] <- c( 1, 2, 6 )
other <- function( d ) if ( any( d$group == "other donors" ) ) d[ group == "other donors" ] else d

# ---- A: mean F1 ---------------------------------------------------------------------------

a <- other( tab( "scores.csv" ) )
a[ , method := factor( of.method[ method ], rev( of.method ) ) ]
a[ , panel := factor( ifelse( set == "all", "All", "Shared" ) ) ]
a[ , level := sprintf( "%s (%d)", level, max( round( populations ) ) ), by = .( panel, level ) ]
pA <- ggplot( a, aes( mean.f1, method, colour = method, fill = method, shape = method ) ) +
    geom_point( size = 1.8 ) +
    facet_wrap( ~ panel + level, nrow = 1, labeller = function( l ) list( paste( l$panel, l$level, sep = "\n" ) ) ) +
    scale_colour_manual( values = colours, guide = "none" ) + scale_fill_manual( values = colours, guide = "none" ) +
    scale_shape_manual( values = shapes, guide = "none" ) +
    scale_x_continuous( limits = c( 0, 1 ), breaks = c( 0, 0.5, 1 ), labels = c( "0", "0.5", "1" ) ) +
    labs( x = "Mean F1 against the drawn gates (number of populations in brackets)", y = NULL ) +
    theme_paper() + theme( panel.border = element_rect( fill = NA, colour = "grey70" ), panel.grid.major.y = element_line( colour = "grey92" ) )

# ---- B: F1 per L2 population ----------------------------------------------------------------

b <- other( tab( "populations_shared.csv" ) )[ level == "L2" ]
b[ , method := factor( of.method[ method ], of.method ) ]
b[ , population := factor( population, unique( population[ order( cells ) ] ) ) ]
pB <- ggplot( b, aes( method, population, fill = f1 ) ) +
    geom_tile( colour = "white" ) +
    geom_text( aes( label = sprintf( "%.2f", f1 ), colour = f1 > 0.55 ), size = 2.2 ) +
    scale_colour_manual( values = c( "TRUE" = "white", "FALSE" = "black" ), guide = "none" ) +
    scale_fill_viridis_c( option = "mako", direction = -1, limits = c( 0, 1 ), name = "F1" ) +
    scale_x_discrete( position = "top", labels = function( x ) gsub( ", | ", "\n", x ) ) +
    labs( x = NULL, y = NULL ) +
    theme_paper() + theme( axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "right" )

# ---- C: published findings --------------------------------------------------------------------

r <- tab( "recovery_shared.csv" )[ published > 0 ]
name <- c( models, "FlowJo" = "FlowJo", "authors, same test" = "Authors' table" )
r[ , gating := factor( name[ gating ], rev( name ) ) ]
r[ , pool := factor( sprintf( "%s (of %d)", pool, published ), unique( sprintf( "%s (of %d)", pool, published ) ) ) ]
pC <- ggplot( r, aes( recovered, gating, fill = gating ) ) +
    geom_col( width = 0.7 ) + geom_text( aes( label = recovered ), hjust = -0.3, size = 2.3 ) +
    facet_wrap( ~ pool, nrow = 1 ) +
    scale_fill_manual( values = colours, guide = "none" ) +
    scale_x_continuous( expand = expansion( mult = c( 0, 0.2 ) ) ) +
    labs( x = "Published findings recovered", y = NULL ) + theme_paper()

# ---- D: stability -------------------------------------------------------------------------------

d <- tab( "stability.csv" )[ model.b != "production" ]
d[ , model := factor( models[ model ], models ) ]
d[ , what := factor( ifelse( comparison == "between event draws", "Other cells", "Other donors" ) ) ]
pD <- ggplot( d, aes( model, changed, fill = model, shape = model ) ) +
    geom_point( size = 1.6, alpha = 0.8, position = position_jitter( width = 0.12, height = 0, seed = 1 ) ) +
    facet_wrap( ~ what, nrow = 1 ) +
    scale_fill_manual( values = colours, guide = "none" ) + scale_shape_manual( values = shapes, guide = "none" ) +
    scale_x_discrete( labels = function( x ) gsub( ", | ", "\n", x ) ) +
    scale_y_continuous( labels = function( x ) paste0( 100 * x, "%" ), limits = c( 0, NA ) ) +
    labs( x = NULL, y = "Cells changing L2 label" ) + theme_paper()

fig <- pA / pB / ( ( pC | pD ) + plot_layout( widths = c( 1.4, 1 ) ) ) + plot_layout( heights = c( 0.8, 2.1, 0.9 ) ) +
    plot_annotation( tag_levels = "A" )
save.figure( fig, "Fig_models.png", height = 8 )
