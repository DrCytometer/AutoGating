# figS4_hpap_reliability.R
#
# Supplementary Figure 4: measures of the HPAP comparison that do not assume
# the reference gating is right (04b_knn_consistency.R, 04c_separation.R,
# 11_retraining_stability.R).
#
#   A  Neighbourhood discordance of each L1 population in each labelling:
#      share of its cells with at least 70% of their 30 nearest neighbours
#      (23 markers) carrying one other label.
#   B  Cells on which FlowJo and AutoGating disagree, by what the
#      neighbourhood tests say of them.
#   C  Stability: fraction of scoring cells whose L2 label changes between
#      two runs (median and range over the 10 pairs of 5 runs).  Clusterings:
#      two seeds, oracle labels, against the number of clusters.
#      AutoGating: two models trained on another draw of events, or on other
#      donors, at the number of L2 populations.
#
# Inputs in cfg$out.dir: knn_consistency.csv, knn_islands.csv,
# separation/stability.csv, separation/stability_autogating.csv (AutoGating
# is left out of C without it).
# Output: figures_paper/FigS4.png.
# Run in R from the scripts folder: source( "figures_paper/figS4_hpap_reliability.R" )

source( file.path( "figures_paper", "figure_theme.R" ) )

fig.flowsom    <- list( grid = 10L, k = 40L )
fig.phenograph <- 30L
sep.dir <- file.path( cfg$out.dir, "separation" )
family.of <- function( m ) fcase( m == "FlowSOM", "FlowSOM metaclusters", default = m )
fam.colours <- c( method.colours, Authors = method.colours[[ "Authors, mixed model" ]] )
fam.shapes <- c( method.shapes, Authors = 21 )

# ---- A: neighbourhood discordance ------------------------------------------------------

kc <- fread( file.path( cfg$out.dir, "knn_consistency.csv" ) )[ level == "L1" & population != "All" ]
kc[ , family := fcase( grepl( "^FlowSOM", labelling ), "FlowSOM metaclusters",
                       grepl( "^PhenoGraph", labelling ), "PhenoGraph", default = labelling ) ]
pops <- kc[ labelling == "FlowJo" ][ order( cells ), population ]
kc <- kc[ population %in% c( pops, "Outside anchor" ) ]
kc[ , population := factor( population, c( "Outside anchor", pops ) ) ]
pA <- ggplot( kc, aes( discordant, population, colour = family, shape = family ) ) +
    geom_point( size = 1.6, fill = NA, position = position_dodge( width = 0.6 ) ) +
    scale_colour_manual( values = method.colours, name = NULL,
                         labels = c( "FlowSOM metaclusters" = sprintf( "FlowSOM %dx%d, k %d", fig.flowsom$grid, fig.flowsom$grid, fig.flowsom$k ),
                                     "PhenoGraph" = sprintf( "PhenoGraph k %d", fig.phenograph ) ) ) +
    scale_shape_manual( values = method.shapes, name = NULL,
                        labels = c( "FlowSOM metaclusters" = sprintf( "FlowSOM %dx%d, k %d", fig.flowsom$grid, fig.flowsom$grid, fig.flowsom$k ),
                                    "PhenoGraph" = sprintf( "PhenoGraph k %d", fig.phenograph ) ) ) +
    scale_x_continuous( labels = function( x ) paste0( 100 * x, "%" ), limits = c( 0, NA ) ) +
    labs( x = "Cells discordant with neighbours", y = NULL, title = "L1 labels" ) +
    guides( colour = guide_legend( ncol = 2 ), shape = guide_legend( ncol = 2 ) ) +
    theme_paper() + theme( legend.position = "bottom" )

# ---- B: FlowJo/AutoGating disagreements ------------------------------------------------

ki <- fread( file.path( cfg$out.dir, "knn_islands.csv" ) )
d <- ki[ , .( cells = sum( cells ) ), by = .( level, verdict ) ]
verdicts <- c( "left behind by FlowJo", "left behind by AutoGating", "continuum", "distinct", "untestable" )
d[ , verdict := factor( verdict, rev( verdicts ) ) ]
verdict.colours <- stats::setNames( c( "#7570B3", "#1B9E77", "#BDBDBD", "#636363", "#F0F0F0" ), verdicts )
pB <- ggplot( d, aes( cells / 1000, level, fill = verdict ) ) +
    geom_col( width = 0.65, colour = "grey40", linewidth = 0.2 ) +
    scale_fill_manual( values = verdict.colours, breaks = verdicts, name = NULL ) +
    labs( x = "Disagreeing cells (thousands)", y = NULL, title = "FlowJo vs AutoGating" ) +
    guides( fill = guide_legend( ncol = 2 ) ) +
    theme_paper() + theme( legend.position = "bottom" )

# ---- C: stability ----------------------------------------------------------------------

stb <- fread( file.path( sep.dir, "stability.csv" ) )
stb[ , family := family.of( method ) ]
ag.file <- file.path( sep.dir, "stability_autogating.csv" )
stb.ag <- if ( file.exists( ag.file ) ) fread( ag.file ) else stb[ 0 ]
stb.ag[ , `:=`( family = rep( "AutoGating", .N ), label = sub( "^AutoGating, ", "", method ) ) ]
pC <- ggplot( stb, aes( k, median.changed, colour = family, shape = family ) ) +
    geom_linerange( aes( ymin = min.changed, ymax = max.changed ), linewidth = 0.3, alpha = 0.6 ) +
    geom_point( size = 1.1, fill = NA ) +
    geom_linerange( data = stb.ag, aes( ymin = min.changed, ymax = max.changed ), linewidth = 0.5 ) +
    geom_point( data = stb.ag, size = 2.2, fill = method.colours[[ "AutoGating" ]] ) +
    geom_text( data = stb.ag, aes( label = label ), hjust = 0, nudge_x = 0.06, size = 2.3, show.legend = FALSE ) +
    scale_x_log10( breaks = c( 10, 100, 1000 ), labels = c( "10", "100", "1k" ) ) +
    scale_y_continuous( labels = function( x ) paste0( 100 * x, "%" ) ) +
    scale_colour_manual( values = fam.colours, name = NULL ) +
    scale_shape_manual( values = fam.shapes, name = NULL ) +
    labs( x = "Clusters (AutoGating: L2 populations)", y = "Cells changing L2 label between runs", title = "Stability between runs" ) +
    theme_paper() + theme( legend.position = "inside", legend.position.inside = c( 0.75, 0.85 ) )

# ---- Layout ----------------------------------------------------------------------------

fig <- ( pA | ( pB / pC ) ) + plot_layout( widths = c( 1, 1.15 ) ) + plot_annotation( tag_levels = "A" )
save.figure( fig, "FigS4.png", height = 5.6 )

