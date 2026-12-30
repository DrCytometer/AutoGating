# figS5_batch_shift.R
#
# Supplementary Figure 5: differences in frequency between the two main
# instruments, on the same donors (12_batch_shift.R).
#
#   A  Absolute shift of the features of each method in spleen (difference
#      between the instruments' medians, logit), as cumulative fractions.
#      Band: 95% of 1,000 permutations of the instrument over the donors
#      within disease group; dashed, their median.  Gating methods and the
#      authors' table: % of parent; clusterings: % of CD45+.
#   B  Absolute shift of each population in spleen, AutoGating against FlowJo;
#      the populations that differed between the authors' two main
#      researchers are marked.
#   C  95th percentile of the absolute shift divided by its permutation
#      median, all features as % of CD45+, per tissue.  Dashed: no batch
#      effect.
#
# Inputs in cfg$out.dir/batch: shift_permutations.rds, shift_features.csv,
# shift_summary.csv.
# Output: figures_paper/FigS5.png.
# Run in R from the scripts folder: source( "figures_paper/figS5_batch_shift.R" )

source( file.path( "figures_paper", "figure_theme.R" ) )

fig.flowsom    <- list( grid = 10L, k = 40L )
fig.nodes.grid <- 20L
fig.phenograph <- 30L
batch.dir <- file.path( cfg$out.dir, "batch" )

labellings <- c( "Authors", "FlowJo", "AutoGating",
                 sprintf( "FlowSOM %dx%d, k %d", fig.flowsom$grid, fig.flowsom$grid, fig.flowsom$k ),
                 sprintf( "FlowSOM %dx%d nodes", fig.nodes.grid, fig.nodes.grid ), sprintf( "PhenoGraph k %d", fig.phenograph ) )
colours <- stats::setNames( method.colours[ c( "Authors, mixed model", "FlowJo", "AutoGating", "FlowSOM metaclusters", "FlowSOM nodes", "PhenoGraph" ) ], labellings )
shapes <- stats::setNames( c( 21, 22, 23, 21, 24, 25 ), labellings )
label.of <- function( d ) factor( fcase(
    d$method %in% labellings[ 1:3 ], d$method,
    d$method == "FlowSOM" & d$grid == fig.flowsom$grid & d$k == fig.flowsom$k, labellings[ 4 ],
    d$method == "FlowSOM nodes" & d$grid == fig.nodes.grid, labellings[ 5 ],
    d$method == "PhenoGraph" & d$k == fig.phenograph, labellings[ 6 ] ), labellings )

# ---- A: shifts over their permutation band ---------------------------------------------

q <- as.data.table( readRDS( file.path( batch.dir, "shift_permutations.rds" ) ) )[ contrast == "instrument" & pool == "Spleen" ]
q[ , labelling := label.of( q ) ]
q <- q[ !is.na( labelling ) & denominator == ifelse( method %in% labellings[ 1:3 ], "parent", "CD45+" ) ]
pA <- ggplot( q, aes( y = prob ) ) +
    geom_ribbon( aes( xmin = lower, xmax = upper ), fill = "grey85", orientation = "y" ) +
    geom_path( aes( x = permutation ), linetype = "dashed", colour = "grey40", linewidth = 0.3 ) +
    geom_path( aes( x = observed, colour = labelling ), linewidth = 0.6 ) +
    scale_colour_manual( values = colours, guide = "none" ) +
    scale_x_continuous( trans = "sqrt", breaks = c( 0.1, 0.5, 1, 2, 4 ) ) +
    scale_y_continuous( breaks = c( 0, 0.5, 1 ), labels = c( "0", "50%", "100%" ) ) +
    facet_wrap( ~ labelling, nrow = 2 ) +
    labs( x = "Absolute shift between instruments (logit)", y = "Features", title = "Spleen" ) +
    theme_paper() + theme( panel.border = element_rect( fill = NA, colour = "grey70" ) )

# ---- B: AutoGating against FlowJo ------------------------------------------------------

f <- fread( file.path( batch.dir, "shift_features.csv" ) )[ contrast == "instrument" & pool == "Spleen" & denominator == "parent" ]
b <- merge( f[ method == "FlowJo", .( feature, sensitive, flowjo = abs( shift ) ) ],
            f[ method == "AutoGating", .( feature, autogating = abs( shift ) ) ], by = "feature" )
marked <- RColorBrewer::brewer.pal( 9, "Set1" )[ 1 ]
pB <- ggplot( b[ order( sensitive ) ], aes( flowjo, autogating ) ) +
    geom_abline( slope = 1, intercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.3 ) +
    geom_point( aes( colour = sensitive, size = sensitive ), shape = 16, alpha = 0.7 ) +
    scale_colour_manual( values = c( "FALSE" = "grey50", "TRUE" = marked ), name = NULL,
                         labels = c( "FALSE" = "Other populations", "TRUE" = "Differed between researchers" ) ) +
    scale_size_manual( values = c( "FALSE" = 0.8, "TRUE" = 1.5 ), guide = "none" ) +
    scale_x_continuous( trans = "sqrt", breaks = c( 0.1, 0.5, 1, 2, 4 ) ) + scale_y_continuous( trans = "sqrt", breaks = c( 0.1, 0.5, 1, 2, 4 ) ) +
    labs( x = "Absolute shift, FlowJo (logit)", y = "Absolute shift, AutoGating (logit)", title = "Spleen, % of parent" ) +
    theme_paper() + theme( legend.position = "bottom" )

# ---- C: excess per method and tissue ---------------------------------------------------

s <- fread( file.path( batch.dir, "shift_summary.csv" ) )[ contrast == "instrument" & stratum == "all" & statistic == "q95.abs" & denominator == "CD45+" ]
s[ , labelling := label.of( s ) ]
s <- s[ !is.na( labelling ) ]
s[ , pool := factor( pool, c( "Spleen", "PBMC", "pLN", "mLN" ) ) ]
pC <- ggplot( s, aes( pool, excess, colour = labelling, shape = labelling ) ) +
    geom_hline( yintercept = 1, linetype = "dashed", colour = "grey60", linewidth = 0.3 ) +
    geom_point( aes( fill = labelling ), size = 1.6, position = position_dodge( width = 0.7 ) ) +
    scale_colour_manual( values = colours, name = NULL ) +
    scale_fill_manual( values = colours, name = NULL ) +
    scale_shape_manual( values = shapes, name = NULL ) +
    scale_y_continuous( limits = c( 0, NA ) ) +
    guides( colour = guide_legend( ncol = 2 ), fill = guide_legend( ncol = 2 ), shape = guide_legend( ncol = 2 ) ) +
    labs( x = NULL, y = "95th percentile of shift / permutation", title = "Excess over permutation, % of CD45+" ) +
    theme_paper() + theme( legend.position = "bottom" )

fig <- ( wrap_elements( full = pA ) + theme( plot.tag = element_text( size = 9, face = "bold" ) ) ) / ( pB | pC ) + plot_layout( heights = c( 1.1, 1 ) ) + plot_annotation( tag_levels = "A" )
save.figure( fig, "FigS5.png", height = 7 )
