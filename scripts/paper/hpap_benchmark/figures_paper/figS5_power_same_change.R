# figS5_power_same_change.R
#
# Supplementary Figure 5: the cells of one manually gated subset are doubled in half of
# the donors, the same cells for every method, and how often a method detects a rise
# (adjusted p <= 0.05) in the population of that name, over all 20 subsets.
#
# Input: naming/power_same_change.csv (16_power_same_change.R).
# Output: figures_paper/FigS5.png.

source( "figures_paper/figure_theme.R" )

power <- fread( file.path( cfg$out.dir, "naming", "power_same_change.csv" ) )[ fold == 2 ]
drawn <- power[ method == "Drawn gates" ]$detected
fig <- power.plot( power[ n.clusters > 0, .( n.clusters, found = detected, way ) ], power[ n.clusters == 0, .( model = method, found = detected ) ],
                   "Doubled manually gated\nsubsets detected (p \u2264 0.05)" ) +
    geom_hline( yintercept = drawn, colour = "grey40", linewidth = 0.6 ) +
    annotate( "text", x = 4, y = drawn, label = "Manual gates", hjust = 0, vjust = -0.5, size = 7 / .pt, colour = "grey25" ) +
    scale_y_continuous( labels = scales::percent, limits = c( 0, 0.22 ) )
save.figure( fig, "FigS5.png", height = 88 / 25.4, width = 100 / 25.4 )
