# figS6_power_own_population.R
#
# Supplementary Figure 6: the population that each method itself calls by a name is
# doubled in half of the donors, and how often the method detects it (adjusted
# p <= 0.05).
#
# Inputs: naming/cost_of_splitting.csv and naming/power_own_population.csv
# (15_cost_of_splitting.R).  Output: figures_paper/FigS6.png.

source( "figures_paper/figure_theme.R" )

cost <- fread( file.path( cfg$out.dir, "naming", "cost_of_splitting.csv" ) )[ version == "A" ]
own <- fread( file.path( cfg$out.dir, "naming", "power_own_population.csv" ) )[ fold == 2 & method %in% names( model.lines ) ]
fig <- power.plot( rbind( cost[ , .( n.clusters, found = detected.merged.2, way = "population" ) ], cost[ , .( n.clusters, found = detected.single.2, way = "each cluster" ) ] ),
                   own[ , .( found = mean( merged ) ), by = .( model = method ) ],
                   "Doublings of the method's\nown population detected (p \u2264 0.05)" ) +
    scale_y_continuous( labels = scales::percent, limits = c( 0, 1 ) )
save.figure( fig, "FigS6.png", height = 85 / 25.4, width = 100 / 25.4 )
