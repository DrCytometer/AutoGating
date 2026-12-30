# 01_gate_events.R
#
# Gates every sample of the comparison with the trained AutoGating model
# and, when a FlowJo workspace is set in compare_config.R, with its gates as
# drawn (one gate set for all samples), on the same event matrix after time
# QC.  Then keeps the events every method will see:
#
#   - anchor events: the viable CD45+ population of cfg$anchor.source;
#   - up to cfg$events.per.sample of them (FlowSOM is mapped onto these);
#   - a nested subset of cfg$score.per.sample (PhenoGraph, scoring, figures).
#
# Writes, in cfg$out.dir:
#   events/<sample>.rds   expression of the kept events (all marker channels,
#                         display scale), the scoring flag, the L1 and L2
#                         labels of both gatings, and the activation calls of
#                         both gatings on the scoring events;
#   counts_autogating.csv, counts_flowjo.csv
#                         population tables of the whole sample
#                         (population.table()), for the statistics;
#   events_summary.csv    events read, after time QC, in the anchor, kept,
#                         and AutoGating compute time per sample.
#
# Samples whose events file exists are skipped (delete it to redo one).
# Run in R from the compare folder:
#   source( "01_gate_events.R" )

source( "compare_config.R" )
if ( cfg$install.autogating ) devtools::install( cfg$pkg.dir, upgrade = FALSE, quiet = TRUE )
library( AutoGating )

ctx <- setup.comparison( cfg )
dir.create( file.path( cfg$out.dir, "events" ), showWarnings = FALSE )
if ( cfg$anchor.source == "flowjo" && is.null( ctx$flowjo ) )
    stop( "anchor.source is 'flowjo' but no FlowJo workspace was imported." )

markers <- c( ctx$fcs.setup$fcs.marker.lineage, ctx$fcs.setup$fcs.marker.activation )
fj.map <- ctx$flowjo$populations

set.seed( cfg$seed )
sample.seeds <- stats::setNames( sample.int( .Machine$integer.max, nrow( ctx$samples ) ),
                                 ctx$samples$sample )

process.sample <- function( s ) {
    g <- gate.sample.events( ctx, s )
    n <- nrow( g$data )

    anchor <- if ( cfg$anchor.source == "flowjo" )
        population.rows( g$flowjo, cfg$anchor.flowjo, fj.map ) else
        population.rows( g$autogating, cfg$anchor.autogating )

    set.seed( sample.seeds[[ s ]] )
    keep <- anchor[ sort( sample.int( length( anchor ), min( length( anchor ), cfg$events.per.sample ) ) ) ]
    score <- logical( length( keep ) )
    score[ sample.int( length( keep ), min( length( keep ), cfg$score.per.sample ) ) ] <- TRUE

    labels <- data.frame( row.names = NULL,
        autogating.L1 = level.labels( g$autogating, ctx$levels, "L1", "autogating", n )[ keep ],
        autogating.L2 = level.labels( g$autogating, ctx$levels, "L2", "autogating", n )[ keep ],
        stringsAsFactors = FALSE )
    if ( !is.null( g$flowjo ) ) {
        labels$flowjo.L1 <- level.labels( g$flowjo, ctx$levels, "L1", "flowjo", n, fj.map )[ keep ]
        labels$flowjo.L2 <- level.labels( g$flowjo, ctx$levels, "L2", "flowjo", n, fj.map )[ keep ]
    }

    ev <- list(
        sample = s,
        expr = g$data[ keep, markers, drop = FALSE ],
        score = score,
        labels = labels,
        act.autogating = activation.calls( g$autogating, ctx$activation, "autogating", keep[ score ] ),
        act.flowjo = if ( !is.null( g$flowjo ) )
            activation.calls( g$flowjo, ctx$activation, "flowjo", keep[ score ], fj.map ),
        counts.autogating = cbind( sample = s, population.table( ctx$model$gate.definitions, g$autogating, n ),
                                   stringsAsFactors = FALSE ),
        counts.flowjo = if ( !is.null( g$flowjo ) )
            cbind( sample = s, population.table( ctx$flowjo$gate.definitions, g$flowjo, n ),
                   stringsAsFactors = FALSE ),
        summary = data.frame( sample = s, n.read = g$n.read, n.after.qc = n,
                              n.anchor = length( anchor ), n.kept = length( keep ),
                              n.score = sum( score ),
                              seconds.autogating = g$seconds.autogating )
    )
    saveRDS( ev, sample.file( cfg, s ) )
    message( sprintf( "%s: %d events, %d anchor, %d kept", s, n, length( anchor ), length( keep ) ) )
    invisible( NULL )
}

todo <- ctx$samples$sample[ !file.exists( sample.file( cfg, ctx$samples$sample ) ) ]
for ( s in todo ) process.sample( s )

# ---- Tables over all samples ----------------------------------------------------

collect <- function( key ) do.call( rbind, lapply( ctx$samples$sample, function( s )
    readRDS( sample.file( cfg, s ) )[[ key ]] ) )
utils::write.csv( collect( "summary" ), file.path( cfg$out.dir, "events_summary.csv" ), row.names = FALSE )
utils::write.csv( collect( "counts.autogating" ), file.path( cfg$out.dir, "counts_autogating.csv" ),
                  row.names = FALSE )
if ( !is.null( ctx$flowjo ) )
    utils::write.csv( collect( "counts.flowjo" ), file.path( cfg$out.dir, "counts_flowjo.csv" ),
                      row.names = FALSE )
utils::write.csv( ctx$samples, file.path( cfg$out.dir, "samples.csv" ), row.names = FALSE )
message( "Done: ", nrow( ctx$samples ), " samples." )
