# figure_theme.R
#
# Shared theme, palettes and file output for the manuscript figures of the
# HPAP comparison (Figures 4 to 6 and Supplementary Figures 3 and 4).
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

# Tissue pools (RColorBrewer Set2) and spike-in levels (Blues).
pool.colours  <- c( pLN = "#66C2A5", mLN = "#FC8D62", Spleen = "#8DA0CB", PBMC = "#E78AC3" )
level.colours <- c( "100" = "#9ECAE1", "1000" = "#4292C6", "10000" = "#08519C" )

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

# Catch-all labels of the reference hierarchy, left out of the
# "populations separated" counts.
catch.all <- c( "Other", "T other", "NK other", "DC other", "B CD27-" )
