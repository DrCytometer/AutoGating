# gate_samples.R
#
# Reads every sample once and gates it with the two automated models and with all
# their retrained versions (train_automated_models.R).  Writes for each model
#   events/<sample>.rds             the scoring cells of the benchmark, their drawn labels
#                                   and the labels, activation calls and counts of the
#                                   model, in the layout of 01b_relabel_events.R
#   retraining/gating/<sample>.rds  the same labels, calls and counts under every
#                                   retrained version, as 11_retraining_stability.R
#                                   writes them
#   events_summary.csv, counts_autogating.csv, counts_flowjo.csv
#
# The drawn labels and counts are those of the benchmark run.  Only the scoring cells
# are kept, which is all that the later scripts read.  For the names-only model the
# drawn labels are those of names_only_levels.csv, where some drawn populations are
# taken together, and so are the drawn activation states of activation_names_only.csv.
#
# The trained boundaries are the same for every sample, so gating all events once
# gives both the labels and, on the events that pass the time QC, the counts.  The
# gating time is that of all events, scaled to the events that pass.
#
# Samples already done with the same models are skipped.  Started by run_automated_models.R.

source( "automated_functions.R" )
library( AutoGating )
cfg <- benchmark.config()
source( "compare_functions.R" )
main <- main.dir( cfg )

models <- lapply( stats::setNames( nm = arms ), function( arm ) {
    own <- utils::modifyList( cfg, arm.settings( cfg, arm ) )
    re.dir <- file.path( own$out.dir, own$retrain.folder )
    for ( d in c( file.path( own$out.dir, "events" ), file.path( re.dir, "gating" ) ) ) dir.create( d, recursive = TRUE, showWarnings = FALSE )
    ctx <- setup.comparison( utils::modifyList( own, list( flowjo.workspace = "" ) ) )
    app <- ctx$model$application
    if ( !all( c( app$default.mode, unlist( app$mode.per.gate ) ) == "fixed" ) ) stop( arm, ": a gate of this model is not fixed after training." )
    pop.map <- utils::read.csv( file.path( own$hpap.dir, own$population.map ), stringsAsFactors = FALSE )
    file <- c( production = file.path( own$hpap.dir, own$model.file ),
               vapply( stats::setNames( nm = c( names( own$retrain.seeds ), names( own$retrain.donors ) ) ), function( m )
                   file.path( re.dir, "models", paste0( m, ".agmodel" ) ), "" ) )
    list( ctx = ctx, dir = own$out.dir, re.dir = re.dir, model.file = own$model.file,
          map = stats::setNames( pop.map$model.key, pop.map$flowjo.path )[ pop.map$present ],
          stamp = stats::setNames( unname( tools::md5sum( file ) ), names( file ) ),
          trained = lapply( file, function( f ) remap.model( read.agmodel( f, ctx$fcs.setup$fcs.panel ), ctx$transforms )$model ) )
} )
setup <- models$converted$ctx[ c( "fcs.setup", "ap" ) ]
markers <- c( setup$fcs.setup$fcs.marker.lineage, setup$fcs.setup$fcs.marker.activation )

# Drawn labels and activation states at the levels of the names-only model.
together <- utils::read.csv( "names_only_levels.csv", stringsAsFactors = FALSE )
drawn.labels <- function( lab, level ) {
    tab <- together[ together$level == level, ]
    ref <- strsplit( tab$reference, ";", fixed = TRUE )
    out <- rep( tab$label, lengths( ref ) )[ match( lab, unlist( ref ) ) ]
    ifelse( lab == outside.label, outside.label, ifelse( is.na( out ), "Other", out ) )
}

drawn.states <- function( calls, activation ) {
    joined <- lapply( strsplit( activation$reference, ";", fixed = TRUE ), function( s ) rowSums( calls[ , s, drop = FALSE ] ) > 0 )
    names( joined ) <- activation$label
    joined <- do.call( cbind, joined )
    cbind( calls, joined[ , setdiff( colnames( joined ), colnames( calls ) ), drop = FALSE ] )
}

save.whole <- function( x, f ) {
    saveRDS( x, paste0( f, ".new" ) )
    if ( !file.rename( paste0( f, ".new" ), f ) ) stop( "Could not write ", f )
}

gate.sample <- function( s ) {
    old <- readRDS( event.file( main, s ) )
    gating.file <- function( m ) file.path( m$re.dir, "gating", basename( event.file( main, s ) ) )
    stamps <- lapply( models, function( m ) c( model = m$model.file, model.md5 = m$stamp[[ "production" ]], workspace.md5 = old$labelled.with[[ "workspace.md5" ]] ) )
    done <- vapply( names( models ), function( a ) { m <- models[[ a ]]
        file.exists( event.file( m$dir, s ) ) && identical( readRDS( event.file( m$dir, s ) )$labelled.with, stamps[[ a ]] ) &&
            file.exists( gating.file( m ) ) && identical( readRDS( gating.file( m ) )$stamp, m$stamp ) }, NA )
    if ( all( done ) ) return( invisible( NULL ) )

    fs <- setup$fcs.setup
    d <- read.sample.events( fs, s )
    n <- nrow( d )
    rows <- old$rows[ old$score ]
    if ( n != old$summary$n.read ) stop( sprintf( "%s: %d events, but %d in the benchmark run.", s, n, old$summary$n.read ) )
    shift <- max( abs( d[ rows, markers, drop = FALSE ] - old$expr[ old$score, markers, drop = FALSE ] ) )
    if ( shift > old$summary$expr.max.change + 1e-6 ) stop( sprintf( "%s: stored and current values differ by %.3f.", s, shift ) )
    in.qc <- rep( TRUE, n )
    if ( isTRUE( setup$ap$time.qc ) ) {
        time.ch <- fs$fcs.panel$antigen[ fs$fcs.panel.time.idx ][ 1L ]
        in.qc <- qc.time( d, c( fs$fcs.marker.scatter, markers ), if ( is.na( time.ch ) ) NULL else time.ch, setup$ap$time.qc.param )$keep
    }
    if ( sum( in.qc ) != old$summary$n.after.qc ) stop( sprintf( "%s: the time QC keeps other events than in the benchmark run.", s ) )
    position <- integer( n )
    position[ rows ] <- seq_along( rows )

    for ( a in names( models )[ !done ] ) {
        m <- models[[ a ]]; ctx <- m$ctx
        out <- list( sample = s, stamp = m$stamp, counts = list(), L1 = list(), L2 = list(), calls = list(),
                     scored = old$labels$flowjo.L1[ old$score ] != outside.label )
        for ( v in names( m$trained ) ) {
            seconds <- system.time( res <- run.gating( m$trained[[ v ]]$gate.definitions, d, reference = m$trained[[ v ]]$trained.boundaries,
                                                       default.mode = "fixed", transforms = ctx$transforms ) )[[ "elapsed" ]]
            res <- add.combined( res, ctx$combined )
            cells <- list( events = lapply( res$events, lapply, function( i ) { p <- position[ i ]; p[ p > 0L ] } ) )
            out$counts[[ v ]] <- unlist( lapply( names( res$events ), function( g )
                vapply( stats::setNames( res$events[[ g ]], paste( g, names( res$events[[ g ]] ), sep = "/" ) ), function( i ) sum( in.qc[ i ] ), 0L ) ) )
            out$L1[[ v ]] <- level.labels( cells, ctx$levels, "L1", "flowjo", length( rows ), m$map )
            out$L2[[ v ]] <- level.labels( cells, ctx$levels, "L2", "flowjo", length( rows ), m$map )
            out$calls[[ v ]] <- activation.calls( cells, ctx$activation, "flowjo", seq_along( rows ), m$map )
            if ( v == "production" ) {
                qc <- list( events = lapply( res$events, lapply, function( i ) i[ in.qc[ i ] ] ),
                            parent.events = lapply( res$parent.events, function( i ) i[ in.qc[ i ] ] ) )
                counts <- cbind( sample = s, population.table( combined.definitions( m$trained$production$gate.definitions, ctx$combined ), qc, sum( in.qc ) ),
                                 stringsAsFactors = FALSE )
                own.seconds <- seconds * sum( in.qc ) / n
            }
        }
        drawn <- old$labels[ old$score, c( "flowjo.L1", "flowjo.L2" ) ]
        states <- old$act.flowjo
        if ( a == "names_only" ) {
            states <- drawn.states( states, ctx$activation )
            for ( lv in c( "L1", "L2" ) ) drawn[[ paste0( "flowjo.", lv ) ]] <- drawn.labels( drawn[[ paste0( "flowjo.", lv ) ]], lv )
            # The benchmark run labelled the same cells with this model.
            before <- readRDS( file.path( main, "names_only", basename( event.file( main, s ) ) ) )
            for ( lv in c( "L1", "L2" ) ) if ( !identical( sub( "^Other$", outside.label, out[[ lv ]]$production ), before[[ lv ]] ) )
                stop( sprintf( "%s: %s labels of the names-only model differ from the benchmark run.", s, lv ) )
        }
        summary <- old$summary
        summary$seconds.autogating <- own.seconds
        save.whole( list( sample = s, expr = old$expr[ old$score, , drop = FALSE ], rows = rows, score = rep( TRUE, length( rows ) ),
                          labels = data.frame( autogating.L1 = out$L1$production, autogating.L2 = out$L2$production, drawn, row.names = NULL, stringsAsFactors = FALSE ),
                          act.autogating = out$calls$production, act.flowjo = states, counts.autogating = counts,
                          counts.flowjo = old$counts.flowjo, summary = summary, labelled.with = stamps[[ a ]] ), event.file( m$dir, s ) )
        save.whole( out, gating.file( m ) )
    }
    message( s )
    invisible( NULL )
}

samples <- utils::read.csv( file.path( main, "samples.csv" ), stringsAsFactors = FALSE )$sample
workers <- min( length( samples ), sessions.for( each.gb = 2.5, usual = cfg$relabel.workers, most = 14L ) )
message( length( samples ), " samples, ", sum( lengths( lapply( models, `[[`, "trained" ) ) ), " models, ", workers, " samples at a time (progress in gating.log)" )
if ( workers > 1L ) {
    cl <- parallel::makeCluster( workers, outfile = file.path( automated.dir( cfg ), "gating.log" ) )
    parallel::clusterExport( cl, c( "cfg", "setup", "models", "main", "markers", "together", "drawn.labels", "drawn.states", "save.whole" ) )
    parallel::clusterEvalQ( cl, { library( AutoGating ); source( "automated_functions.R" ); source( "compare_functions.R" ) } )
    parallel::parLapplyLB( cl, samples, gate.sample, chunk.size = 1L )
    parallel::stopCluster( cl )
} else for ( s in samples ) gate.sample( s )

for ( m in models ) {
    ev <- lapply( samples, function( s ) readRDS( event.file( m$dir, s ) )[ c( "summary", "counts.autogating", "counts.flowjo" ) ] )
    collect <- function( key, name ) utils::write.csv( do.call( rbind, lapply( ev, `[[`, key ) ), file.path( m$dir, name ), row.names = FALSE )
    collect( "summary", "events_summary.csv" ); collect( "counts.autogating", "counts_autogating.csv" ); collect( "counts.flowjo", "counts_flowjo.csv" )
}
message( "Done." )
