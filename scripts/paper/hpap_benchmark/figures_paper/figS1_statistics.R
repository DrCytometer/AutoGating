# figS1_statistics.R
#
# Supplementary Figure 1: differential abundance on the HPAP cohort with the same model
# for every method (07_statistics.R).
#
#   A  Tissue contrast pLN against spleen, within donor: effect (log odds
#      ratio) of each of the authors' populations from FlowJo and from
#      AutoGating counts against the effect from the authors' own
#      frequencies, with the Spearman correlation.
#   B  Agreement with the published analysis, free of any significance
#      cut-off: Spearman correlation, over all populations and the three
#      disease contrasts of each tissue, between each gating method's effect
#      and the authors' published difference in trimmed means.
#   C  Published findings recovered, as consistency with the published
#      analysis rather than accuracy (the authors' pLN p-values are inflated
#      by treating each sample as a data point; Supplementary Table 4,
#      tableS4_pvalue_excess.R): populations of the authors' Fig. 2a set
#      with a contrast in the same direction at p <= 0.05.  Clusterings
#      (seed 1, every configuration, both denominators) against their number
#      of clusters; gating methods and the authors' table (their test, and
#      the common model, which is the realistic ceiling) as labelled lines.
#      Shaded band: 95th percentile of the number recovered by the gating
#      methods with disease labels permuted over donors (08_power.R).
#   D  Published pLN findings recovered when n donors per group are drawn
#      (100 draws; mean and interquartile range), for the authors' table,
#      FlowJo and AutoGating, with the permutation 95th percentile.  This
#      uses 08's donor-level test, so its full-cohort counts differ slightly
#      from C, which uses 07's mixed model.
#
# Inputs in cfg$out.dir: stats/autogating.csv, stats/flowjo.csv,
# stats/authors_mixed.csv, stats_recovery.csv,
# power/permutation_recovery.csv, power/subsampling_recovery.csv.
# Output: figures_paper/FigS1.png.
# Run in R from the scripts folder: source( "figures_paper/figS1_statistics.R" )

source( file.path( "figures_paper", "figure_theme.R" ) )

fig.flowsom    <- list( grid = 10L, k = 40L )
fig.phenograph <- 30L
tissue.design  <- "tissue:pLN-Spleen"

family.of <- function( m ) fcase( m == "FlowSOM", "FlowSOM metaclusters", default = m )

# ---- A: tissue contrast against the authors' table ---------------------------------

st <- function( f ) fread( file.path( cfg$out.dir, "stats", f ) )
auth <- st( "authors_mixed.csv" )[ design == tissue.design, .( feature, authors = estimate ) ]
a <- rbind( st( "flowjo.csv" ), st( "autogating.csv" ) )[ design == tissue.design, .( method, feature, estimate ) ]
a <- merge( a, auth, by = "feature" )[ is.finite( estimate ) & is.finite( authors ) ]
rho <- a[ , .( rho = stats::cor( estimate, authors, method = "spearman" ), n = .N ), by = method ]
fwrite( rho, file.path( paper.dir, "FigS1A_correlation.csv" ) )
a[ , method := factor( method, c( "FlowJo", "AutoGating" ) ) ]
rho[ , method := factor( method, levels( a$method ) ) ]
lim <- range( c( a$estimate, a$authors ) )
pA <- ggplot( a, aes( authors, estimate, colour = method ) ) +
    geom_abline( slope = 1, intercept = 0, colour = "grey70", linewidth = 0.3 ) +
    geom_hline( yintercept = 0, colour = "grey85", linewidth = 0.3 ) +
    geom_vline( xintercept = 0, colour = "grey85", linewidth = 0.3 ) +
    geom_point( size = 0.7, alpha = 0.7 ) +
    geom_text( data = rho, aes( x = lim[ 1 ], y = lim[ 2 ],
                                label = sprintf( "\u03c1 = %.2f\nn = %d", rho, n ) ),
               hjust = 0, vjust = 1, size = 2.5, colour = "black" ) +
    scale_colour_manual( values = method.colours, guide = "none" ) +
    coord_equal( xlim = lim, ylim = lim ) +
    facet_wrap( ~ method ) +
    labs( x = "Authors' frequencies: log odds ratio", y = "Counts: log odds ratio",
          title = "Spleen vs pLN, within donor" ) +
    scale_x_continuous( breaks = c( -2.5, 0, 2.5 ) ) +
    theme_paper() + theme( panel.spacing.x = grid::unit( 0.5, "cm" ) )

# ---- B: effect correlation with the published differences ------------------------

rc <- fread( file.path( cfg$out.dir, "stats_recovery.csv" ) )[
    method %in% c( "Authors, mixed model", "FlowJo", "AutoGating" ) & pool %in% c( "pLN", "mLN", "Spleen" ) ]
rc[ , method := factor( method, c( "Authors, mixed model", "FlowJo", "AutoGating" ) ) ]
rc[ , pool := factor( pool, c( "pLN", "mLN", "Spleen" ) ) ]
fwrite( rc[ , .( method, pool, effect.correlation ) ], file.path( paper.dir, "FigS1B_effect_correlation.csv" ) )
pB <- ggplot( rc, aes( pool, effect.correlation, fill = method ) ) +
    geom_col( position = position_dodge( width = 0.8 ), width = 0.75 ) +
    scale_fill_manual( values = method.colours, name = NULL,
                       labels = c( "Authors, mixed model" = "Authors' table, common model" ) ) +
    scale_y_continuous( limits = c( 0, 1.05 ), breaks = c( 0, 0.5, 1 ) ) +
    labs( x = NULL, y = "Spearman \u03c1 with published differences",
          title = "Disease contrasts, all populations" ) +
    theme_paper() + theme( legend.position = "bottom", legend.direction = "vertical" )

# ---- C: published findings recovered ------------------------------------------------

rec <- fread( file.path( cfg$out.dir, "stats_recovery.csv" ) )[ pool %in% c( "pLN", "mLN" ) ]
rec[ , family := family.of( method ) ]
rec <- rec[ order( match( pool, c( "pLN", "mLN" ) ) ) ]
rec[ , pool := factor( sprintf( "%s (of %d)", pool, published ), unique( sprintf( "%s (of %d)", pool, published ) ) ) ]
clus <- rec[ family %in% c( "FlowSOM metaclusters", "FlowSOM nodes", "PhenoGraph" ) ]
gate <- rec[ family %in% c( "FlowJo", "AutoGating", "Authors, mixed model", "Authors, published test" ) ]
fwrite( rec, file.path( paper.dir, "FigS1B_recovered.csv" ) )
# Labels of the gated lines, spread so that they do not overlap.
spread <- function( y, gap ) { o <- order( y ); z <- y[ o ]
    for ( i in seq_along( z )[ -1 ] ) z[ i ] <- max( z[ i ], z[ i - 1 ] + gap ); y[ o ] <- z; y }
gate[ , label.y := spread( recovered, 0.075 * max( published ) ), by = pool ]
gate[ , label := fcase( family == "Authors, published test", "Authors' test",
                        family == "Authors, mixed model", "Authors, model", default = family ) ]
perm <- fread( file.path( cfg$out.dir, "power", "permutation_recovery.csv" ) )[
    method %in% c( "Authors", "FlowJo", "AutoGating" ) & pool %in% c( "pLN", "mLN" ),
    .( q95 = max( q95.recovered ) ), by = pool ]
perm[ , pool := factor( levels( rec$pool )[ match( pool, sub( " .*", "", levels( rec$pool ) ) ) ], levels( rec$pool ) ) ]
x.max <- max( clus$n.clusters, na.rm = TRUE )
pC <- ggplot( clus, aes( n.clusters, recovered, colour = family, shape = family ) ) +
    geom_rect( data = perm, aes( xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = q95 ), inherit.aes = FALSE,
               fill = "grey90" ) +
    geom_hline( data = gate, aes( yintercept = recovered, colour = family ), linewidth = 0.5, show.legend = FALSE ) +
    geom_text( data = gate, aes( x = x.max * 1.4, y = label.y, label = label, colour = family ),
               hjust = 0, size = 2.4, inherit.aes = FALSE, show.legend = FALSE ) +
    geom_point( size = 1.1, fill = NA, alpha = 0.85 ) +
    scale_x_log10( breaks = c( 10, 100, 1000 ), labels = c( "10", "100", "1k" ), expand = expansion( mult = c( 0.05, 0.05 ) ) ) +
    coord_cartesian( clip = "off" ) +
    scale_colour_manual( values = method.colours, breaks = c( "FlowSOM metaclusters", "FlowSOM nodes", "PhenoGraph" ), name = NULL ) +
    scale_shape_manual( values = method.shapes, breaks = c( "FlowSOM metaclusters", "FlowSOM nodes", "PhenoGraph" ), name = NULL ) +
    facet_wrap( ~ pool, scales = "free_y" ) +
    expand_limits( y = 0 ) +
    labs( x = "Clusters (both denominators)", y = "Published findings recovered", title = "Consistency with the published analysis" ) +
    theme_paper() + theme( legend.position = "bottom", panel.spacing.x = grid::unit( 1.5, "cm" ),
                           plot.margin = margin( 5.5, 45, 5.5, 5.5 ) )

# ---- D: published findings recovered with fewer donors ----------------------------------

sr <- fread( file.path( cfg$out.dir, "power", "subsampling_recovery.csv" ) )[
    method %in% c( "Authors", "FlowJo", "AutoGating" ) & pool == "pLN" ]
sr[ , method := factor( fifelse( method == "Authors", "Authors, mixed model", method ),
                        c( "Authors, mixed model", "FlowJo", "AutoGating" ) ) ]
pe <- fread( file.path( cfg$out.dir, "power", "permutation_recovery.csv" ) )[
    method %in% c( "Authors", "FlowJo", "AutoGating" ) & pool == "pLN", max( q95.recovered ) ]
fwrite( sr, file.path( paper.dir, "FigS1D_subsampling.csv" ) )
pE <- ggplot( sr, aes( n, mean.recovered, colour = method ) ) +
    annotate( "rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = pe, fill = "grey90" ) +
    geom_linerange( aes( ymin = q25.recovered, ymax = q75.recovered ), position = position_dodge( width = 0.5 ),
                    linewidth = 0.4 ) +
    geom_line( position = position_dodge( width = 0.5 ), linewidth = 0.4 ) +
    geom_point( aes( shape = method ), position = position_dodge( width = 0.5 ), size = 1.4, fill = "white" ) +
    scale_colour_manual( values = method.colours, name = NULL,
                         labels = c( "Authors, mixed model" = "Authors' table" ) ) +
    scale_shape_manual( values = c( "Authors, mixed model" = 21, FlowJo = 22, AutoGating = 23 ), name = NULL,
                        labels = c( "Authors, mixed model" = "Authors' table" ) ) +
    scale_x_continuous( breaks = sort( unique( sr$n ) ) ) +
    expand_limits( y = 0 ) +
    labs( x = "Donors per group", y = "Published pLN findings recovered (of 34)",
          title = "Fewer donors" ) +
    theme_paper() + theme( legend.position = "right" )

top <- ( pA | pB ) + plot_layout( widths = c( 1.5, 1 ) )
fig <- top / ( ( pC | pE ) + plot_layout( widths = c( 1.4, 1 ) ) ) + plot_layout( heights = c( 1.1, 1 ) ) +
    plot_annotation( tag_levels = "A" )
save.figure( fig, "FigS1.png", height = 6.0 )
