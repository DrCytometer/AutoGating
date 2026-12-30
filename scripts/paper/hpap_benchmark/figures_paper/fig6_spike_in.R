# fig6_spike_in.R
#
# Figure 6: spike-in sensitivity.
#
# Spleen into pLN (09_spike_in.R): each non-diabetic donor's own spleen cells
# are added in silico to the same donor's head pLN sample, 100, 1,000 or
# 10,000 events, selected by FlowJo gate as viable CD45+ cells, CD4 T cells
# or CD4 Tem PD-1+ cells.
# Count level (10_spike_counts.R): a target population of each donor's head
# pLN is multiplied by a fold of 1.25 to 5; targets are CD4 Tem HLA-DR+,
# CD4 memory HLA-DR+ CD38+ and CD4 mTfh by FlowJo gate, and CD4 Tem HLA-DR+
# also as the best-matching FlowSOM metacluster and as a neighbourhood.
#
# Two designs per spike:
#   paired: each donor's recipient events are split into two random halves,
#           one half spiked; spiked against unspiked halves within donor.
#   rotation: 7 spiked against 8 unspiked donors, 100 random splits.
#
#   A  Paired, spleen into pLN: fraction of the added cells lying in features
#      called increased (q <= 0.05), by spike level.
#   B  Rotation, spleen into pLN: features called increased per split, with
#      the spike minus the same splits without it.
#   C  Paired, count level: fraction of the target's added events lying in
#      features called increased, by fold.
#   D  As C, CD4 Tem HLA-DR+ defined by gate, metacluster and neighbourhood.
#
# Gated populations as % of CD45+, FlowSOM features as % of CD45+. FlowSOM:
# median and range over grids 10, 14 and 20 and 3 seeds (nodes), and also
# k = 20 and 40 (metaclusters).
#
# Inputs in cfg$out.dir: spike/summary_runs.csv, spike_counts/summary_runs.csv.
# Outputs in figures_paper: Fig6.png and the plotted values (Fig6_*.csv).
# Run in R from the scripts folder: source( "figures_paper/fig6_spike_in.R" )

source( file.path( "figures_paper", "figure_theme.R" ) )

families <- c( "AutoGating", "FlowJo", "FlowSOM nodes", "FlowSOM metaclusters" )
arm.names <- c( CD45 = "Viable CD45+", CD4 = "CD4 T", TemPD1.gate = "CD4 Tem PD-1+" )
target.names <- c( TemHLADR = "CD4 Tem HLA-DR+", MemHLADRCD38 = "CD4 memory\nHLA-DR+ CD38+",
                   mTfh = "CD4 mTfh" )
bracket.names <- c( TemHLADR = "Gate", TemHLADR.metacluster = "Metacluster",
                    TemHLADR.neighbourhood = "Neighbourhood" )

read.runs <- function( folder ) {
    d <- fread( file.path( cfg$out.dir, folder, "summary_runs.csv" ) )[ denominator == "CD45+" ]
    d[ , family := fifelse( method == "FlowSOM",
                            fifelse( grepl( "_nodes$", clustering ), "FlowSOM nodes", "FlowSOM metaclusters" ),
                            method ) ]
    d[ , excess := hits - background.hits ]
    d
}
summarise.runs <- function( d, by ) {
    d[ , .( recall = median( paired.recall ), recall.lo = min( paired.recall ), recall.hi = max( paired.recall ),
            excess = median( excess ), excess.lo = min( excess ), excess.hi = max( excess ),
            false.calls = median( paired.false ), configurations = .N ), by = c( "family", by ) ]
}

spike <- read.runs( "spike" )[ arm %in% names( arm.names ) ]
s9 <- summarise.runs( spike, c( "arm", "level" ) )
s9[ , arm := factor( arm.names[ arm ], arm.names ) ]
s9[ , family := factor( family, families ) ]

counts <- read.runs( "spike_counts" )
s10 <- summarise.runs( counts, c( "target", "fold" ) )
s10[ , family := factor( family, families ) ]
s10.targets <- s10[ target %in% names( target.names ) ][ , panel := factor( target.names[ target ], target.names ) ]
s10.bracket <- s10[ target %in% names( bracket.names ) ][ , panel := factor( bracket.names[ target ], bracket.names ) ]

fwrite( s9, file.path( paper.dir, "Fig6AB_spleen_into_pLN.csv" ) )
fwrite( s10, file.path( paper.dir, "Fig6CD_count_level.csv" ) )

dodge <- position_dodge( width = 0.18 )
fam.scales <- list(
    scale_colour_manual( values = method.colours[ families ], breaks = families, name = NULL, drop = FALSE ),
    scale_fill_manual( values = method.colours[ families ], breaks = families, name = NULL, drop = FALSE ),
    scale_shape_manual( values = method.shapes[ families ], breaks = families, name = NULL, drop = FALSE ) )
recall.plot <- function( d, x, xlab, title, log.x ) {
    p <- ggplot( d, aes( .data[[ x ]], recall, colour = family, fill = family, shape = family, group = family ) ) +
        geom_line( position = dodge, linewidth = 0.4 ) +
        geom_linerange( aes( ymin = recall.lo, ymax = recall.hi ), position = dodge, linewidth = 0.35 ) +
        geom_point( position = dodge, size = 1.4, stroke = 0.4 ) +
        facet_wrap( ~ panel, nrow = 1 ) +
        scale_y_continuous( labels = scales::percent, limits = c( 0, 1 ) ) +
        fam.scales + labs( x = xlab, y = "Added cells in features\ncalled increased", title = title ) +
        theme_paper()
    if ( log.x ) p + scale_x_log10( breaks = c( 100, 1000, 10000 ), labels = c( "100", "1,000", "10,000" ) )
    else p + scale_x_continuous( trans = "log2", breaks = c( 1.25, 1.5, 2, 3, 5 ), labels = c( "1.25", "1.5", "2", "3", "5" ) )
}

donors <- fread( file.path( cfg$out.dir, "spike", "donors.csv" ) )
pA <- recall.plot( copy( s9 )[ , panel := arm ], "level", "Spleen cells added per pLN sample",
                   "Spleen into pLN, paired halves", TRUE ) +
    geom_text( data = data.table( panel = factor( arm.names[ "TemPD1.gate" ], arm.names ), level = 10000, recall = 1,
                                  label = paste( donors[ n.source.TemPD1.gate >= 10000, .N ], "donors" ) ),
               aes( level, recall, label = label ), inherit.aes = FALSE, size = 2.5, hjust = 1 )
pB <- ggplot( s9, aes( factor( level, c( 100, 1000, 10000 ), c( "100", "1,000", "10,000" ) ), excess,
                       colour = family, fill = family, shape = family ) ) +
    geom_hline( yintercept = 0, colour = "grey60", linewidth = 0.3 ) +
    geom_linerange( aes( ymin = excess.lo, ymax = excess.hi ), position = position_dodge( width = 0.6 ), linewidth = 0.35 ) +
    geom_point( position = position_dodge( width = 0.6 ), size = 1.4, stroke = 0.4, show.legend = FALSE ) +
    facet_wrap( ~ arm, nrow = 1 ) + fam.scales + guides( colour = "none", fill = "none", shape = "none" ) +
    labs( x = "Spleen cells added per pLN sample", y = "Extra features called\nper split",
          title = "Spleen into pLN, 7 spiked vs 8 unspiked donors" ) +
    theme_paper()
pC <- recall.plot( s10.targets, "fold", "Fold change of the target", "Count level, paired halves", FALSE )
pD <- recall.plot( s10.bracket, "fold", "Fold change of the target",
                   "Count level, paired halves: CD4 Tem HLA-DR+ defined by", FALSE )

# Shows: Spike-in sensitivity: added cells recovered in features called increased, by spike size, for AutoGating, FlowJo, FlowSOM nodes and metaclusters; between-donor splits find nothing above background.
# Methods:
# 1. Spike tables from 09_spike_in.R (own-donor spleen into head pLN, 15 ND donors) and 10_spike_counts.R (count-level folds of pLN targets).
# 2. Paired design: recipient events split into random halves, one half spiked, edgeR quasi-likelihood F test within donor, BH q <= 0.05.
# 3. Recall: share of added cells in features called increased; gated populations and FlowSOM features as % of CD45+.
# 4. FlowSOM: median and min-max over grids 10/14/20 and 3 seeds (nodes), with k 20 and 40 (metaclusters).
# 5. Rotation: features called per split with the spike minus the same 100 splits without it.
p <- ( pA / pB / pC / pD ) + plot_layout( guides = "collect" ) +
    plot_annotation( tag_levels = "A" ) & theme( legend.position = "bottom" )
save.figure( p, "Fig6.png", height = 9.2 )

