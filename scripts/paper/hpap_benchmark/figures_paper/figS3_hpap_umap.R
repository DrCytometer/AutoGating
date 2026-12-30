# figS3_hpap_umap.R
#
# Supplementary Figure 3: the four labellings of the HPAP scoring events on
# one UMAP (200,000 events, equal numbers per sample): FlowJo and AutoGating
# L2 populations, FlowSOM metaclusters (10x10 grid, k 40) and PhenoGraph
# clusters (k 30).  Assembles the panels that 05_figures.R writes
# (figures/umap_<labelling>.png), so run 05 first.
#
# Output: figures_paper/FigS3.png.
# Run in R from the scripts folder: source( "figures_paper/figS3_hpap_umap.R" )

source( file.path( "figures_paper", "figure_theme.R" ) )

panels <- c( FlowJo = "umap_FlowJo.png", AutoGating = "umap_AutoGating.png",
             FlowSOM = "umap_FlowSOM.png", PhenoGraph = "umap_PhenoGraph.png" )
img <- lapply( panels, function( f ) png::readPNG( file.path( cfg$out.dir, "figures", f ) ) )
plots <- lapply( img, function( im ) ggplot() + annotation_raster( im, 0, dim( im )[ 2 ], 0, dim( im )[ 1 ] ) +
    coord_fixed( xlim = c( 0, dim( im )[ 2 ] ), ylim = c( 0, dim( im )[ 1 ] ), expand = FALSE ) + theme_void() )
fig <- wrap_plots( plots, ncol = 2 ) + plot_annotation( tag_levels = "A" ) &
    theme( plot.tag = element_text( size = 9, face = "bold" ) )
save.figure( fig, "FigS3.png", height = 6.6 )
