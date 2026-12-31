# figure_theme.R
#
# Shared theme, palettes and file output for the manuscript figures of the
# HPAP comparison (Figure 4 and Supplementary Figures 1 to 6).
# Sourced by each figure script; sources compare_config.R for the output
# folder unless `cfg$out.dir` is already set.
#
# Figures are drawn at their printed size (183 mm, a full page width) with
# the smallest text at 7 pt, and written as PNG at 400 dpi to
# cfg$out.dir/figures_paper.

if ( !exists( "cfg" ) || is.null( cfg$out.dir ) ) source( "compare_config.R" )
suppressPackageStartupMessages( {
    library( data.table )
    library( ggplot2 )
    library( patchwork )
} )

paper.dir <- file.path( cfg$out.dir, "figures_paper" )
dir.create( paper.dir, showWarnings = FALSE, recursive = TRUE )

page.width <- 183 / 25.4      # inches

# One colour per method, used in every figure (RColorBrewer Dark2).
method.colours <- c(
    "AutoGating"              = "#1B9E77",
    "FlowJo"                  = "#7570B3",
    "FlowSOM metaclusters"    = "#D95F02",
    "FlowSOM nodes"           = "#E6AB02",
    "PhenoGraph"              = "#E7298A",
    "Authors, published test" = "#666666",
    "Authors, mixed model"    = "#A6761D" )
method.shapes <- c( "AutoGating" = 23, "FlowJo" = 22, "FlowSOM metaclusters" = 21,
                    "FlowSOM nodes" = 24, "PhenoGraph" = 25,
                    "Authors, published test" = 4, "Authors, mixed model" = 3 )

# Tissue pools (RColorBrewer Set2).
pool.colours  <- c( pLN = "#66C2A5", mLN = "#FC8D62", Spleen = "#8DA0CB", PBMC = "#E78AC3" )

theme_paper <- function( base = 8 ) {
    theme_classic( base_size = base ) +
        theme( axis.text = element_text( size = 7, colour = "black" ),
               axis.title = element_text( size = base ),
               legend.text = element_text( size = 7 ),
               legend.title = element_text( size = 7 ),
               legend.key.size = grid::unit( 0.32, "cm" ),
               legend.background = element_blank(),
               strip.background = element_blank(),
               strip.text = element_text( size = base ),
               plot.title = element_text( size = base, hjust = 0 ),
               plot.tag = element_text( size = base + 1, face = "bold" ),
               panel.grid = element_blank() )
}

#' Writes a figure at its printed width; height in inches.
save.figure <- function( p, name, height, width = page.width ) {
    f <- file.path( paper.dir, name )
    ragg::agg_png( f, width = width, height = height, units = "in", res = 400 )
    print( p )
    grDevices::dev.off()
    message( "Written ", f )
    invisible( f )
}

# ---- Figure 4 and the power simulations (Supplementary Figures 5 and 6) ---------------

#' Clustering method by its name in naming/ (13_name_clusters.R).
family <- function( m ) fcase( m == "FlowSOM", "FlowSOM metaclusters", m == "FlowSOM nodes", "FlowSOM nodes", default = "PhenoGraph" )
model.colour <- "#1B7F61"
model.lines <- c( "AutoGating, marker names" = "solid", "AutoGating, converted" = "dotted", "AutoGating, converted and edited" = "longdash" )
model.guide <- guide_legend( order = 2, keywidth = grid::unit( 0.8, "cm" ) )

theme_clusters <- function() theme_paper() +
    theme( legend.title = element_blank(), legend.key.height = grid::unit( 0.34, "cm" ), legend.spacing.y = grid::unit( 0, "cm" ),
           axis.minor.ticks.length = rel( 0.6 ), panel.grid.major.y = element_line( colour = "grey92", linewidth = 0.3 ) )

# Logarithmic axes have the ticks between the labels.
log.ticks <- function( from, to ) { t <- as.vector( outer( 1:9, 10 ^ ( -3:4 ) ) ); t[ t >= from * 0.999 & t <= to * 1.001 ] }
minor <- guide_axis( minor.ticks = TRUE )
x.clusters <- function() scale_x_log10( "Number of clusters", breaks = c( 5, 20, 100, 500, 2500 ), labels = c( "5", "20", "100", "500", "2.5k" ),
    limits = c( 4, 3200 ), minor_breaks = log.ticks( 4, 3200 ), guide = minor )

#' Share of simulated changes found, against the number of clusters: `p` has n.clusters,
#' found and way ("population" or "each cluster"), `models` has model and found.
power.plot <- function( p, models, y ) {
    series <- c( population = "Clusters with the same name, tested together", "each cluster" = "Each cluster tested alone, at least one detected" )
    p <- p[ , .( n.clusters, found, test = factor( series[ way ], series ) ) ]
    models <- models[ model %in% names( model.lines ), .( model = factor( model, names( model.lines ) ), found ) ]
    ggplot( p, aes( n.clusters, found ) ) +
        geom_hline( data = models, aes( yintercept = found, linetype = model ), colour = model.colour, linewidth = 0.6 ) +
        geom_point( aes( fill = test, shape = test ), colour = "grey20", stroke = 0.3, size = 1.6 ) + x.clusters() + labs( y = y ) +
        scale_fill_manual( values = c( "#2C5985", "white" ) ) + scale_shape_manual( values = c( 21, 23 ) ) + scale_linetype_manual( values = model.lines ) +
        guides( fill = guide_legend( order = 1 ), shape = guide_legend( order = 1 ), linetype = model.guide ) + theme_clusters() +
        theme( legend.position = "top", legend.direction = "vertical", legend.box = "vertical", legend.box.just = "left",
               legend.justification = "left", legend.margin = margin( 0, 0, 0, 0 ) )
}

# Catch-all labels of the reference hierarchy, left out of the
# "populations separated" counts.
catch.all <- c( "Other", "T other", "NK other", "DC other", "B CD27-" )
