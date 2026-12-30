# 01b_relabel_events.R
#
# Relabels the kept events of 01_gate_events.R with new gatings and keeps the
# event set, so the FlowSOM and PhenoGraph results (02, 03), which follow the
# event order, stay valid.  Needs the rows added by 01a_freeze_event_rows.R.
#
# For each sample: reads every event of the FCS file, gates them with the
# AutoGating model cfg$model.file and with the FlowJo gates of
# cfg$flowjo.workspace as drawn, and replaces in events/<sample>.rds the L1
# and L2 labels, the activation calls and the counts.  Expression, rows and
# scoring flags are kept.
#
# The model is converted from the same FlowJo workspace
# (hpap/convert_flowjo_model.R), so both gatings take the FlowJo population
# paths of hpap_levels.csv and hpap_activation.csv: FlowJo's through the
# workspace import, the model's through cfg$population.map.
#
# Labels come from gating all events of the file, because the kept events were
# chosen after the earlier version's time QC and some may fall outside the
# current one.  Counts come from gating the events left by the current time
# QC, as in 01.
#
# Writes the same tables as 01 (events_summary.csv, counts_autogating.csv,
# counts_flowjo.csv).  Events files already relabelled with the current model
# and workspace are skipped.  cfg$relabel.workers samples are done at the same
# time, so the gating time of a sample is that of a busy computer.
#
# Run in R from the scripts folder:
#   source( "01b_relabel_events.R" )

source( "compare_config.R" )
if ( cfg$install.autogating ) devtools::install( cfg$pkg.dir, upgrade = FALSE, quiet = TRUE )
library( AutoGating )

ctx <- setup.comparison( cfg )
if ( is.null( ctx$flowjo ) ) stop( "01b_relabel_events.R needs cfg$flowjo.workspace." )

pop.map <- utils::read.csv( file.path( cfg$hpap.dir, cfg$population.map ), stringsAsFactors = FALSE )
if ( !all( pop.map$present ) )
    message( "FlowJo populations missing from the model: ",
             paste( pop.map$flowjo.path[ !pop.map$present ], collapse = "; " ) )
ag.map <- stats::setNames( pop.map$model.key, pop.map$flowjo.path )[ pop.map$present ]
fj.map <- ctx$flowjo$populations
markers <- c( ctx$fcs.setup$fcs.marker.lineage, ctx$fcs.setup$fcs.marker.activation )
# The model and workspace files are identified by their contents, so a retrained
# model under the same file name relabels every sample.
model.path <- file.path( cfg$hpap.dir, cfg$model.file )
stamp <- c( model = cfg$model.file, workspace = basename( cfg$flowjo.workspace ),
            model.md5 = unname( tools::md5sum( model.path ) ),
            workspace.md5 = unname( tools::md5sum( cfg$flowjo.workspace ) ) )

gate.autogating <- function( d ) {
    app <- ctx$model$application
    run.gating( ctx$model$gate.definitions, d, reference = ctx$model$trained.boundaries,
                modes = app$mode.per.gate, default.mode = app$default.mode,
                drift.limit = app$drift.limit, drift.action = app$drift.action,
                transforms = ctx$transforms )
}

relabel <- function( s ) {
    f <- sample.file( cfg, s )
    ev <- readRDS( f )
    if ( is.null( ev$rows ) ) stop( sprintf( "%s has no rows: run 01a_freeze_event_rows.R first.", s ) )
    if ( identical( ev$labelled.with, stamp ) ) return( invisible( NULL ) )

    fs <- ctx$fcs.setup
    d <- read.sample.events( fs, s )
    n <- nrow( d )
    keep <- ev$rows
    if ( max( keep ) > n ) stop( sprintf( "%s: stored rows exceed the %d events of the file.", s, n ) )
    score.rows <- keep[ ev$score ]

    # Events after time QC, as read.sample.qc() selects them.
    qc.rows <- seq_len( n )
    if ( isTRUE( ctx$ap$time.qc ) ) {
        qc.channels <- c( fs$fcs.marker.scatter, fs$fcs.marker.lineage, fs$fcs.marker.activation )
        time.ch <- fs$fcs.panel$antigen[ fs$fcs.panel.time.idx ][ 1L ]
        qc.rows <- which( qc.time( d, qc.channels, if ( is.na( time.ch ) ) NULL else time.ch,
                                   ctx$ap$time.qc.param )$keep )
    }

    ag.all <- gate.autogating( d )
    fj.all <- run.gating( ctx$flowjo$gate.definitions, d, transforms = ctx$transforms )
    d.qc <- d[ qc.rows, , drop = FALSE ]
    t.ag <- system.time( ag.qc <- gate.autogating( d.qc ) )[[ "elapsed" ]]
    fj.qc <- run.gating( ctx$flowjo$gate.definitions, d.qc, transforms = ctx$transforms )

    ev$labels <- data.frame( row.names = NULL,
        autogating.L1 = level.labels( ag.all, ctx$levels, "L1", "flowjo", n, ag.map )[ keep ],
        autogating.L2 = level.labels( ag.all, ctx$levels, "L2", "flowjo", n, ag.map )[ keep ],
        flowjo.L1     = level.labels( fj.all, ctx$levels, "L1", "flowjo", n, fj.map )[ keep ],
        flowjo.L2     = level.labels( fj.all, ctx$levels, "L2", "flowjo", n, fj.map )[ keep ],
        stringsAsFactors = FALSE )
    ev$act.autogating <- activation.calls( ag.all, ctx$activation, "flowjo", score.rows, ag.map )
    ev$act.flowjo     <- activation.calls( fj.all, ctx$activation, "flowjo", score.rows, fj.map )
    ev$counts.autogating <- cbind( sample = s, population.table( ctx$model$gate.definitions, ag.qc, nrow( d.qc ) ),
                                   stringsAsFactors = FALSE )
    ev$counts.flowjo <- cbind( sample = s, population.table( ctx$flowjo$gate.definitions, fj.qc, nrow( d.qc ) ),
                               stringsAsFactors = FALSE )

    # Largest change in the stored expression of the kept events under the
    # current transforms (0 when the transforms are unchanged).
    ev$summary$n.read <- n
    ev$summary$n.after.qc <- nrow( d.qc )
    ev$summary$n.kept.outside.qc <- sum( !( keep %in% qc.rows ) )
    ev$summary$expr.max.change <- max( abs( d[ keep, markers, drop = FALSE ] - ev$expr ) )
    ev$summary$seconds.autogating <- t.ag
    ev$labelled.with <- stamp
    # Written beside the old file first, so an interruption leaves a whole file.
    new <- paste0( f, ".new" )
    saveRDS( ev, new )
    if ( !file.rename( new, f ) ) stop( "Could not replace ", f )
    message( sprintf( "%s: relabelled %d kept events (%d outside the current time QC)",
                      s, length( keep ), ev$summary$n.kept.outside.qc ) )
    invisible( NULL )
}

workers <- min( cfg$relabel.workers, nrow( ctx$samples ) )
if ( workers > 1L ) {
    cl <- parallel::makeCluster( workers, outfile = file.path( cfg$out.dir, "relabel_workers.log" ) )
    parallel::clusterExport( cl, c( "cfg", "ctx", "ag.map", "fj.map", "markers", "stamp", "gate.autogating", "sample.file",
                                    "outside.label", "population.rows", "level.labels", "activation.calls" ) )
    parallel::clusterEvalQ( cl, library( AutoGating ) )
    message( sprintf( "Relabelling %d samples on %d workers (progress in relabel_workers.log)", nrow( ctx$samples ), workers ) )
    parallel::parLapplyLB( cl, ctx$samples$sample, relabel, chunk.size = 1L )
    parallel::stopCluster( cl )
} else for ( s in ctx$samples$sample ) relabel( s )

# ---- Tables over all samples, as in 01 ------------------------------------------

collect <- function( key ) do.call( rbind, lapply( ctx$samples$sample, function( s )
    readRDS( sample.file( cfg, s ) )[[ key ]] ) )
utils::write.csv( collect( "summary" ), file.path( cfg$out.dir, "events_summary.csv" ), row.names = FALSE )
utils::write.csv( collect( "counts.autogating" ), file.path( cfg$out.dir, "counts_autogating.csv" ),
                  row.names = FALSE )
utils::write.csv( collect( "counts.flowjo" ), file.path( cfg$out.dir, "counts_flowjo.csv" ),
                  row.names = FALSE )
message( "Done: ", nrow( ctx$samples ), " samples." )
