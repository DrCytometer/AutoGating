# 05_figures.R
#
# Figures of the comparison, written to cfg$out.dir/figures:
#
#   umap_<labelling>.png   UMAP of the scoring events (cfg$umap.events,
#                          equal numbers per sample), coloured by the FlowJo
#                          and AutoGating labels at cfg$figure.level, the
#                          FlowSOM metaclusters (cfg$figure.flowsom) and the
#                          PhenoGraph clusters (cfg$figure.phenograph).
#                          Cluster numbers are printed at their median UMAP
#                          position.
#   mst_<labelling>.png    minimum spanning tree of each labelling: one node
#                          per population or cluster at its median marker
#                          profile, sized by events.  Gated populations take
#                          their own colour; clusters take the colour of the
#                          reference population holding most of their cells.
#   resolution_curves.png  mean F1 against number of clusters, per level
#                          (from scores_summary.csv); clusterings as median
#                          and range over seeds, AutoGating as a dashed line.
#   population_f1.png      F1 of every population at cfg$figure.level and of
#                          the pre-registered activation states, for
#                          AutoGating and the figure clusterings
#                          (cfg$figure.flowsom grid and k, cfg$figure.phenograph
#                          k; median and range over seeds).  Populations are
#                          ordered by reference events; pre-registered ones
#                          are marked with an asterisk.
#
# The UMAP layout is cached in cfg$out.dir/umap.rds; delete it to recompute.
# Gating labels share one palette; FlowSOM and PhenoGraph clusters each get
# their own.  Catch-all labels and events outside the anchor are grey.
#
# Run in R from the compare folder after 04_score.R:
#   source( "05_figures.R" )

source( "compare_config.R" )
library( ggplot2 )

fig.dir <- file.path( cfg$out.dir, "figures" )
dir.create( fig.dir, showWarnings = FALSE )
levels.tab <- utils::read.csv( file.path( cfg$compare.dir, cfg$levels.file ),
                               stringsAsFactors = FALSE, check.names = FALSE )
lv <- cfg$figure.level

samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )$sample
score.set <- read.score.set( cfg, samples )
x <- score.set$expr[ , cfg$cluster.markers, drop = FALSE ]
ref <- if ( "flowjo.L1" %in% names( score.set$labels ) ) "flowjo" else "autogating"
ref.label <- score.set$labels[[ paste0( ref, ".", lv ) ]]

fs <- readRDS( file.path( cfg$out.dir, "flowsom", sprintf( "grid%d_seed%d.rds",
                          cfg$figure.flowsom$grid, cfg$figure.flowsom$seed ) ) )
pg <- readRDS( file.path( cfg$out.dir, "phenograph", sprintf( "k%d_seed%d.rds",
                          cfg$figure.phenograph$k, cfg$figure.phenograph$seed ) ) )

labellings <- list(
    AutoGating = score.set$labels[[ paste0( "autogating.", lv ) ]],
    FlowSOM    = as.character( fs$meta[[ as.character( cfg$figure.flowsom$k ) ]][ fs$nodes ] ),
    PhenoGraph = as.character( pg$clusters ) )
if ( ref == "flowjo" )
    labellings <- c( list( FlowJo = score.set$labels[[ paste0( "flowjo.", lv ) ]] ), labellings )
gated <- c( "FlowJo", "AutoGating" )

pop.colours <- label.colours( levels.tab, lv )
cluster.colours <- function( cl, offset ) {
    ids <- sort( unique( as.integer( cl ) ) )
    stats::setNames( qualitative.colours( length( ids ), offset ), ids )
}
colours <- list( FlowJo = pop.colours, AutoGating = pop.colours,
                 FlowSOM = cluster.colours( labellings$FlowSOM, 17L ),
                 PhenoGraph = cluster.colours( labellings$PhenoGraph, 41L ) )

save.png <- function( p, name, width = 7, height = 6 ) {
    ragg::agg_png( file.path( fig.dir, name ), width = width, height = height,
                   units = "in", res = 300 )
    print( p )
    grDevices::dev.off()
}


# ---- UMAP -------------------------------------------------------------------------

umap.file <- file.path( cfg$out.dir, "umap.rds" )
if ( file.exists( umap.file ) ) {
    um <- readRDS( umap.file )
} else {
    set.seed( cfg$seed )
    per.sample <- floor( cfg$umap.events / length( samples ) )
    rows <- sort( unlist( lapply( split( seq_along( score.set$sample ), score.set$sample ), function( i )
        if ( length( i ) > per.sample ) sample( i, per.sample ) else i ) ) )
    t.umap <- system.time(
        xy <- uwot::umap( x[ rows, , drop = FALSE ], n_neighbors = cfg$umap.neighbors,
                          min_dist = cfg$umap.min.dist, n_threads = parallel::detectCores(),
                          seed = cfg$seed ) )[[ "elapsed" ]]
    um <- list( rows = rows, xy = xy, seconds = t.umap )
    saveRDS( um, umap.file )
}

for ( m in names( labellings ) ) {
    d <- data.frame( x = um$xy[ , 1 ], y = um$xy[ , 2 ], group = labellings[[ m ]][ um$rows ] )
    p <- ggplot( d, aes( x, y, colour = group ) ) +
        scattermore::geom_scattermore( pointsize = 1.2, pixels = c( 1600, 1600 ) ) +
        scale_colour_manual( values = colours[[ m ]], drop = TRUE ) +
        labs( x = "UMAP 1", y = "UMAP 2", colour = NULL, title = m ) +
        theme_bw() + theme( panel.grid = element_blank() )
    if ( m %in% gated ) {
        p <- p + guides( colour = guide_legend( override.aes = list( size = 2.5 ), ncol = 1 ) ) +
            theme( legend.key.height = grid::unit( 0.38, "cm" ), legend.text = element_text( size = 7 ) )
    } else {
        centres <- stats::aggregate( cbind( x, y ) ~ group, d, stats::median )
        p <- p + geom_text( data = centres, aes( label = group ), colour = "black", size = 2.5 ) +
            theme( legend.position = "none" )
    }
    save.png( p, sprintf( "umap_%s.png", m ), width = if ( m %in% gated ) 9 else 7 )
}


# ---- Minimum spanning trees ---------------------------------------------------------

for ( m in names( labellings ) ) {
    keep <- labellings[[ m ]] != outside.label
    tree <- group.mst( x[ keep, , drop = FALSE ], labellings[[ m ]][ keep ], seed = cfg$seed )
    nodes <- tree$nodes
    nodes$colour.group <- if ( m %in% gated ) nodes$group else {
        best <- oracle.labels( labellings[[ m ]][ keep ], ref.label[ keep ] )
        best[ match( nodes$group, labellings[[ m ]][ keep ] ) ]
    }
    p <- ggplot() +
        geom_segment( data = tree$edges, aes( x, y, xend = xend, yend = yend ), colour = "grey60" ) +
        geom_point( data = nodes, aes( x, y, size = n, fill = colour.group ), shape = 21, colour = "grey30" ) +
        geom_text( data = nodes, aes( x, y, label = group ), size = 2.2, vjust = -1.4 ) +
        scale_fill_manual( values = pop.colours, name = paste( "Reference", lv ) ) +
        scale_size_area( max_size = 9, guide = "none" ) +
        labs( title = sprintf( "%s (%d nodes)", m, nrow( nodes ) ) ) +
        theme_void() + guides( fill = guide_legend( override.aes = list( size = 3 ), ncol = 1 ) ) +
        theme( legend.key.height = grid::unit( 0.38, "cm" ), legend.text = element_text( size = 7 ) )
    save.png( p, sprintf( "mst_%s.png", m ), width = 10, height = 8 )
}


# ---- Resolution curves --------------------------------------------------------------

sm <- utils::read.csv( file.path( cfg$out.dir, "scores_summary.csv" ), stringsAsFactors = FALSE )
clus <- sm[ sm$method != "AutoGating", ]
agg <- do.call( rbind, lapply( split( clus, paste( clus$method, clus$grid, clus$k, clus$level ) ), function( d )
    data.frame( method = d$method[ 1 ], grid = d$grid[ 1 ], k = d$k[ 1 ], level = d$level[ 1 ],
                n.clusters = stats::median( d$n.clusters ), f1 = stats::median( d$mean.f1 ),
                lo = min( d$mean.f1 ), hi = max( d$mean.f1 ) ) ) )
method.colours <- stats::setNames( RColorBrewer::brewer.pal( 4, "Dark2" ),
                                   c( "AutoGating", "FlowSOM", "FlowSOM nodes", "PhenoGraph" ) )
p <- ggplot( agg, aes( n.clusters, f1, colour = method ) ) +
    geom_linerange( aes( ymin = lo, ymax = hi ) ) +
    geom_point( size = 1.5 ) +
    scale_x_log10() +
    scale_colour_manual( values = method.colours ) +
    facet_wrap( ~ level ) +
    labs( x = "Clusters", y = "Mean F1 (oracle annotation)", colour = NULL ) +
    theme_bw() + theme( panel.grid.minor = element_blank() )
ag <- sm[ sm$method == "AutoGating", ]
if ( nrow( ag ) )
    p <- p + geom_hline( data = ag, aes( yintercept = mean.f1, linetype = "AutoGating" ),
                         colour = method.colours[[ "AutoGating" ]] ) +
        scale_linetype_manual( values = c( AutoGating = "dashed" ), name = NULL ) +
        guides( colour = guide_legend( order = 1 ), linetype = guide_legend( order = 2 ) )
save.png( p, "resolution_curves.png", width = 10, height = 4 )


# ---- F1 per population ----------------------------------------------------------------

sp <- utils::read.csv( file.path( cfg$out.dir, "scores_populations.csv" ), stringsAsFactors = FALSE )
sp <- sp[ ( sp$level == lv | ( sp$level == "L3" & sp$preregistered ) ) &
          ( sp$method == "AutoGating" |
            ( sp$method == "FlowSOM" & sp$grid %in% cfg$figure.flowsom$grid & sp$k %in% cfg$figure.flowsom$k ) |
            ( sp$method == "PhenoGraph" & sp$k %in% cfg$figure.phenograph$k ) ), ]
sp$method[ sp$method == "FlowSOM" ] <- sprintf( "FlowSOM (grid %d, k %d)",
                                                cfg$figure.flowsom$grid, cfg$figure.flowsom$k )
sp$method[ sp$method == "PhenoGraph" ] <- sprintf( "PhenoGraph (k %d)", cfg$figure.phenograph$k )
pf <- do.call( rbind, lapply( split( sp, paste( sp$method, sp$level, sp$population ) ), function( d )
    data.frame( method = d$method[ 1 ], level = d$level[ 1 ], population = d$population[ 1 ],
                n.reference = d$n.reference[ 1 ], preregistered = d$preregistered[ 1 ],
                f1 = stats::median( d$f1 ), lo = min( d$f1 ), hi = max( d$f1 ) ) ) )
pf$panel <- ifelse( pf$level == lv, paste( lv, "populations" ), "Pre-registered L3" )
pf$label <- sprintf( "%s%s (%s)", pf$population, ifelse( pf$preregistered, " *", "" ),
                     format( pf$n.reference, big.mark = ",", trim = TRUE ) )
pop.order <- unique( pf[ order( pf$n.reference ), c( "label", "n.reference" ) ] )$label
pf$label <- factor( pf$label, levels = pop.order )
pf.colours <- stats::setNames( method.colours[ c( "AutoGating", "FlowSOM", "PhenoGraph" ) ],
                               c( "AutoGating", unique( grep( "^FlowSOM", pf$method, value = TRUE ) ),
                                  unique( grep( "^PhenoGraph", pf$method, value = TRUE ) ) ) )
p <- ggplot( pf, aes( f1, label, colour = method ) ) +
    geom_linerange( aes( xmin = lo, xmax = hi ), position = position_dodge( width = 0.6 ) ) +
    geom_point( size = 1.6, position = position_dodge( width = 0.6 ) ) +
    scale_colour_manual( values = pf.colours ) +
    scale_x_continuous( limits = c( 0, 1 ) ) +
    facet_grid( panel ~ ., scales = "free_y", space = "free_y" ) +
    labs( x = "F1 against reference (clusterings: oracle annotation)", y = "Reference population (events)",
          colour = NULL ) +
    theme_bw() + theme( panel.grid.minor = element_blank(), legend.position = "bottom",
                        axis.text.y = element_text( size = 7 ), strip.text.y = element_text( size = 7 ) )
save.png( p, "population_f1.png", width = 8, height = 2.5 + 0.17 * length( pop.order ) )
message( "Figures written to ", fig.dir )
