# 01a_freeze_event_rows.R
#
# Records, in each events/<sample>.rds written by 01_gate_events.R, the rows
# of the FCS file that its kept events came from.  With them the event set
# can be kept when the gating changes (01b_relabel_events.R), so the FlowSOM
# and PhenoGraph results, which follow the event order, stay valid.
#
# Must run with the AutoGating version and settings that wrote the events
# files.  It repeats 01's selection (time QC, AutoGating anchor, seeded
# sampling) and adds the rows only when they give back the stored expression
# exactly.  FlowJo gates are not needed.
#
# Adds to each events file:
#   rows   row in the FCS file (all events, before time QC) of each kept event.
# Writes cfg$out.dir/event_rows_check.csv: sample, kept events, whether the
# rows reproduce the stored expression.
# Samples whose events file already has rows are skipped.
#
# Run in R from the scripts folder, before updating AutoGating:
#   source( "01a_freeze_event_rows.R" )

# The events were selected with the earlier hand-built model.
cfg <- list( flowjo.workspace = NULL, model.file = "hpap_lineage_trained.agmodel" )
source( "compare_config.R" )
if ( cfg$install.autogating ) devtools::install( cfg$pkg.dir, upgrade = FALSE, quiet = TRUE )
library( AutoGating )
if ( cfg$anchor.source != "autogating" )
    stop( "The events were selected with an AutoGating anchor; set anchor.source = \"autogating\"." )

ctx <- setup.comparison( cfg )
markers <- c( ctx$fcs.setup$fcs.marker.lineage, ctx$fcs.setup$fcs.marker.activation )

# Seeds exactly as in 01_gate_events.R.
set.seed( cfg$seed )
sample.seeds <- stats::setNames( sample.int( .Machine$integer.max, nrow( ctx$samples ) ),
                                 ctx$samples$sample )

check <- list()
for ( s in ctx$samples$sample ) {
    f <- sample.file( cfg, s )
    ev <- readRDS( f )
    if ( !is.null( ev$rows ) ) next

    # Events after time QC, as read.sample.qc() selects them, with their rows.
    fs <- ctx$fcs.setup
    d <- read.sample.events( fs, s )
    qc.rows <- seq_len( nrow( d ) )
    if ( isTRUE( ctx$ap$time.qc ) ) {
        qc.channels <- c( fs$fcs.marker.scatter, fs$fcs.marker.lineage, fs$fcs.marker.activation )
        time.ch <- fs$fcs.panel$antigen[ fs$fcs.panel.time.idx ][ 1L ]
        qc.rows <- which( qc.time( d, qc.channels, if ( is.na( time.ch ) ) NULL else time.ch,
                                   ctx$ap$time.qc.param )$keep )
    }

    # Anchor and kept events, as in gate.sample.events() and 01.
    app <- ctx$model$application
    res <- run.gating( ctx$model$gate.definitions, d[ qc.rows, , drop = FALSE ],
                       reference = ctx$model$trained.boundaries,
                       modes = app$mode.per.gate, default.mode = app$default.mode,
                       drift.limit = app$drift.limit, drift.action = app$drift.action,
                       transforms = ctx$transforms )
    anchor <- population.rows( res, cfg$anchor.autogating )
    set.seed( sample.seeds[[ s ]] )
    keep <- anchor[ sort( sample.int( length( anchor ), min( length( anchor ), cfg$events.per.sample ) ) ) ]
    rows <- qc.rows[ keep ]

    ok <- identical( d[ rows, markers, drop = FALSE ], ev$expr )
    if ( ok ) {
        ev$rows <- rows
        saveRDS( ev, f )
    }
    check[[ s ]] <- data.frame( sample = s, n.kept = length( rows ), n.stored = nrow( ev$expr ), match = ok )
    message( sprintf( "%s: %d kept events, %s", s, length( rows ), if ( ok ) "rows added" else "NO MATCH" ) )
}

if ( length( check ) ) {
    check <- do.call( rbind, check )
    utils::write.csv( check, file.path( cfg$out.dir, "event_rows_check.csv" ), row.names = FALSE )
    message( sprintf( "Done: %d of %d samples matched.", sum( check$match ), nrow( check ) ) )
    if ( !all( check$match ) )
        warning( "Some samples did not reproduce their stored events; see event_rows_check.csv." )
}
