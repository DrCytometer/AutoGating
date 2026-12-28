# time_qc_hpap_test.R
#
# Time QC (qc.time) on a selection of HPAP lineage files (Golden et al.
# 2025, BD Symphony), one figure per file: SSC-A, FSC-A, four markers and
# the flow rate along the acquisition, with the bin medians and the bins
# removed shaded, plus a table of what was removed and why.  Each file is
# checked with both signal statistics ("quantiles" and "median"; see the
# header of qc_time.R), one figure each.  time_qc_bins.csv holds every
# bin of every file: its largest signal shift (and the channel), and which
# checks flagged it, for choosing time.qc.param$min.shift.
#
# hpap.dir is the Clustering_comparison folder (paths in hpap_experiment.csv
# are relative to it); bench.dir holds hpap_panel.csv and
# hpap_experiment.csv.  Set hpap.samples to choose other files.
# Then:
#   source( "scripts/time_qc_hpap_test.R" )
# Figures and time_qc_hpap.csv are written to out.dir.

# Folder that holds the package and the test data; set AUTOGATING_DEV_DIR if
# this is not the folder above the working directory.
pkg.dir   <- file.path( Sys.getenv( "AUTOGATING_DEV_DIR", ".." ), "AutoGating-sandbox" )
if ( !exists( "bench.dir" ) )
    bench.dir <- file.path( Sys.getenv( "AUTOGATING_DEV_DIR", ".." ), "ag_flowsom_benchmark/hpap" )
if ( !exists( "hpap.dir" ) )
    hpap.dir <- "/Volumes/T7/IMMPROVE paper/Clustering_comparison"
if ( !exists( "out.dir" ) )
    out.dir <- file.path( bench.dir, "time_qc" )
if ( !exists( "hpap.samples" ) )
    hpap.samples <- c( "HPAP030_PBMC", "HPAP030_Spleen", "HPAP071_Spleen", "HPAP122_Head_pLN",
                       "HPAP042_PBMC", "HPAP148_Spleen", "HPAP131_Spleen", "HPAP043_MES_mLN" )
if ( !exists( "qc.time" ) )
    suppressPackageStartupMessages( devtools::load_all( pkg.dir, quiet = TRUE ) )
library( ggplot2 )

shown <- c( "SSC-A", "FSC-A", "CD45", "LiveDead", "CD3", "CD19" )
removed.colour <- "#E41A1C"   # RColorBrewer Set1
median.colour  <- "#377EB8"
dir.create( out.dir, recursive = TRUE, showWarnings = FALSE )


# ---- Experiment of the selected files ------------------------------------------

expt <- utils::read.csv( file.path( bench.dir, "hpap_experiment.csv" ), stringsAsFactors = FALSE )
expt <- expt[ match( hpap.samples, expt$sample ), c( "filename", "sample" ) ]
if ( anyNA( expt$sample ) )
    stop( "Not in hpap_experiment.csv: ", paste( hpap.samples[ is.na( expt$sample ) ], collapse = ", " ) )
expt$gate.calculation <- c( TRUE, rep( FALSE, nrow( expt ) - 1L ) )
expt.file <- file.path( out.dir, "experiment.csv" )
utils::write.csv( expt, expt.file, row.names = FALSE )

ap <- get.autogating.param( "symphony", data.dir = hpap.dir,
                            panel.filename = file.path( bench.dir, "hpap_panel.csv" ),
                            experiment.filename = expt.file, events.per.sample = 1000L,
                            figure.training = FALSE )
fcs.setup <- setup.autogating( ap )
ap <- fcs.setup$ap
channels <- c( fcs.setup$fcs.marker.scatter, fcs.setup$fcs.marker.lineage, fcs.setup$fcs.marker.activation )


# ---- Time QC and a figure per file -----------------------------------------------

summaries <- list()
bin.tables <- list()
for ( s in fcs.setup$fcs.sample ) for ( statistic in c( "quantiles", "median" ) ) {
    if ( statistic == "quantiles" ) d <- read.sample.events( fcs.setup, s )
    param <- ap$time.qc.param
    param$signal <- statistic
    q <- qc.time( d, channels, "Time", param )
    summaries[[ paste( s, statistic ) ]] <- cbind( sample = s, signal = statistic, q$summary,
                                                   stringsAsFactors = FALSE )
    b <- q$bins
    if ( nrow( b ) == 0L ) next
    bin.tables[[ paste( s, statistic ) ]] <- cbind( sample = s, signal.statistic = statistic,
                                                    bin = seq_len( nrow( b ) ), b, stringsAsFactors = FALSE )

    bin <- rep( seq_len( nrow( b ) ), b$last.event - b$first.event + 1L )
    mid <- ( b$first.event + b$last.event ) / 2
    medians <- do.call( rbind, lapply( shown, function( ch ) data.frame(
        panel = ch, event = mid, value = vapply( split( d[ , ch ], bin ), stats::median, numeric( 1 ) ) ) ) )
    t <- d[ , "Time" ]
    duration <- c( t[ b$first.event[ -1L ] ], t[ nrow( d ) ] ) - t[ b$first.event ]
    rate <- ( b$last.event - b$first.event + 1L ) / duration
    rate[ !is.finite( rate ) | rate <= 0 ] <- NA
    medians <- rbind( medians, data.frame( panel = "Events per 1,000 Time units", event = mid,
                                           value = 1000 * rate ) )
    medians$panel <- factor( medians$panel, levels = c( shown, "Events per 1,000 Time units" ) )

    keep.n <- min( nrow( d ), 20000L )
    pick <- sort( sample.int( nrow( d ), keep.n ) )
    events <- do.call( rbind, lapply( shown, function( ch ) data.frame(
        panel = ch, event = pick, value = d[ pick, ch ] ) ) )
    events$panel <- factor( events$panel, levels = levels( medians$panel ) )
    shade <- b[ b$removed, c( "first.event", "last.event" ) ]

    sm <- q$summary
    title <- sprintf( "%s, %s: %s events, %.1f%% removed (signal %.1f%%, rate %.1f%%, consecutive %.1f%%); %d bins of %d",
                      s, statistic, format( sm$n.events, big.mark = "," ), 100 * sm$fraction.removed,
                      100 * sm$fraction.signal, 100 * sm$fraction.rate, 100 * sm$fraction.consecutive,
                      sm$n.bins, sm$events.per.bin )
    p <- ggplot() +
        geom_rect( data = shade, aes( xmin = first.event, xmax = last.event, ymin = -Inf, ymax = Inf ),
                   fill = removed.colour, alpha = 0.25 ) +
        geom_point( data = events, aes( event, value ), size = 0.05, alpha = 0.15, colour = "grey40" ) +
        geom_line( data = medians, aes( event, value ), colour = median.colour, linewidth = 0.4 ) +
        facet_wrap( ~ panel, ncol = 1, scales = "free_y", strip.position = "left" ) +
        labs( x = "Event (acquisition order)", y = NULL, title = title,
              subtitle = if ( nzchar( sm$message ) ) sm$message else NULL ) +
        theme_bw( base_size = 9 ) +
        theme( strip.placement = "outside", strip.background = element_blank(),
               plot.title = element_text( size = 8 ) )
    ggsave( file.path( out.dir, paste0( "time_qc_", s, "_", statistic, ".png" ) ), p,
            width = 9, height = 10, dpi = 150 )
}

summary.tbl <- do.call( rbind, summaries )
rownames( summary.tbl ) <- NULL
utils::write.csv( summary.tbl, file.path( out.dir, "time_qc_hpap.csv" ), row.names = FALSE )
utils::write.csv( do.call( rbind, bin.tables ), file.path( out.dir, "time_qc_bins.csv" ), row.names = FALSE )
print( summary.tbl[ , c( "sample", "signal", "n.events", "fraction.removed", "fraction.signal", "fraction.rate",
                         "fraction.consecutive", "n.bins", "time.monotonic", "message" ) ], digits = 3 )
cat( "Figures in", out.dir, "\n" )
