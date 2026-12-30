# gating_functions.R
#
# Functions shared by names_only_model.R and donor_groups.R:
# the training events and drawn gates, labels of a gating model at the levels of
# hpap_levels.csv, and scores against the drawn gates.
#
# Scores.  Recall is the share of the drawn population that the model finds, F1
# the harmonic mean of recall and precision.  A population is "kept" when its
# recall is at least 0.5.

outside <- "Outside anchor"

#' The settings of compare_config.R, without changing the calling environment.
benchmark.config <- function() {
    env <- new.env( parent = globalenv() )
    sys.source( "compare_config.R", envir = env )
    env$cfg
}

level.tables <- function( cfg ) list(
    levels = utils::read.csv( file.path( cfg$compare.dir, "hpap_levels.csv" ), stringsAsFactors = FALSE, check.names = FALSE ),
    activation = utils::read.csv( file.path( cfg$compare.dir, "hpap_activation.csv" ), stringsAsFactors = FALSE, check.names = FALSE ) )

#' Training events of the converted model, on the display scale, with the drawn gates.
training.data <- function( cfg, events.per.sample ) {
    ap <- get.autogating.param(
        cytometer = "symphony", data.dir = file.path( cfg$hpap.dir, "_train_subsample" ),
        panel.filename = file.path( cfg$hpap.dir, "hpap_panel.csv" ),
        experiment.filename = file.path( cfg$hpap.dir, "hpap_training_experiment.csv" ),
        events.per.sample = events.per.sample, figure.dir = tempfile(), figure.training = FALSE )
    fcs.setup <- setup.autogating( ap )
    ap <- fcs.setup$ap
    ts <- utils::getFromNamespace( "training.set", "AutoGating" )( fcs.setup, ap )
    transforms <- ap$transform.params
    transforms <- transforms[ lengths( transforms ) > 0L ]
    imported <- import.flowjo.workspace( cfg$flowjo.workspace, fcs.setup, ap, source = cfg$flowjo.group )
    list( ap = ap, fcs.setup = fcs.setup, transforms = transforms, data = ts$data,
          sample = as.character( fcs.setup$fcs.event.sample[ ts$rows ] ),
          gates = imported$gate.definitions, map = unlist( imported$populations ) )
}

#' Trained model file on the transforms of the data.
load.model <- function( path, fcs.setup, transforms )
    remap.model( read.agmodel( path, fcs.setup$fcs.panel ), transforms )$model

apply.model <- function( model, data, transforms ) {
    app <- model$application
    run.gating( model$gate.definitions, data, reference = model$trained.boundaries,
                modes = app$mode.per.gate, default.mode = app$default.mode,
                drift.limit = app$drift.limit, drift.action = app$drift.action, transforms = transforms )
}

#' FlowJo path -> "gate/population" of a converted model, from its population map.
#' The two columns are recognised by what they hold.
read.population.map <- function( path, flowjo.paths ) {
    tab <- utils::read.csv( path, stringsAsFactors = FALSE, check.names = FALSE )
    hits <- vapply( tab, function( v ) sum( as.character( v ) %in% flowjo.paths ), numeric( 1 ) )
    p <- which.max( hits )
    if ( !hits[ p ] ) stop( "No column of ", path, " holds the FlowJo paths of the workspace." )
    # Keys are the text column with a slash in most rows that is not a list of paths.
    slash <- vapply( tab, function( v ) mean( grepl( "^[^/]+/[^/]", v ) ), numeric( 1 ) )
    slash[ hits > 0.5 * max( hits ) ] <- 0
    k <- which.max( slash )
    if ( slash[ k ] < 0.5 ) stop( "No column of ", path, " holds the populations of the model." )
    ok <- !is.na( tab[[ k ]] ) & nzchar( tab[[ k ]] )
    stats::setNames( as.character( tab[[ k ]] )[ ok ], tab[[ p ]][ ok ] )
}

#' Events of a ";"-separated list of populations; NULL when none exists.
rows.of <- function( events, map, keys ) {
    r <- lapply( trimws( strsplit( keys, ";", fixed = TRUE )[[ 1L ]] ), function( key ) {
        k <- unname( map[ key ] )
        if ( is.na( k ) ) return( NULL )
        events[[ sub( "/.*$", "", k ) ]][[ sub( "^[^/]*/", "", k ) ]]
    } )
    if ( all( vapply( r, is.null, logical( 1 ) ) ) ) NULL else unique( unlist( r ) )
}

#' Label of every event at one level: the first label whose populations hold it.
labels.at <- function( events, map, levels, level, n ) {
    tab <- levels[ levels$level == level, ]
    lab <- rep( NA_character_, n )
    for ( i in seq_len( nrow( tab ) ) ) {
        r <- rows.of( events, map, tab$flowjo[ i ] )
        lab[ r[ is.na( lab[ r ] ) ] ] <- tab$label[ i ]
    }
    lab[ is.na( lab ) ] <- outside
    lab
}

one.score <- function( level, population, truth, called ) {
    tp <- sum( truth & called )
    data.frame( level = level, population = population, cells = sum( truth ),
                recall = if ( any( truth ) ) tp / sum( truth ) else NA_real_,
                precision = if ( any( called ) ) tp / sum( called ) else NA_real_,
                f1 = if ( any( truth ) ) 2 * tp / ( sum( truth ) + sum( called ) ) else NA_real_,
                stringsAsFactors = FALSE )
}

# Labels that only collect the rest of a parent.
rest.labels <- c( "Other", "T other", "NK other", "DC other", outside )

#' Scores of a gating against the drawn gates, on the cells inside the drawn CD45+ gate.
score.gating <- function( events, map, drawn, drawn.map, tables, n ) {
    out <- list(); ref <- list()
    for ( lv in c( "L1", "L2" ) ) {
        ref[[ lv ]] <- labels.at( drawn, drawn.map, tables$levels, lv, n )
        own <- labels.at( events, map, tables$levels, lv, n )
        inside <- ref[[ lv ]] != outside
        for ( p in setdiff( unique( tables$levels$label[ tables$levels$level == lv ] ), rest.labels ) )
            out[[ length( out ) + 1L ]] <- one.score( lv, p, ref[[ lv ]] == p, own == p & inside )
    }
    act <- tables$activation
    for ( i in seq_len( nrow( act ) ) ) {
        truth <- rows.of( drawn, drawn.map, act$flowjo[ i ] )
        if ( is.null( truth ) ) next
        inside <- ref[[ act$parent.level[ i ] ]] == act$parent[ i ]
        out[[ length( out ) + 1L ]] <- one.score( "L3", act$label[ i ], seq_len( n ) %in% truth & inside,
                                                  seq_len( n ) %in% rows.of( events, map, act$flowjo[ i ] ) & inside )
    }
    do.call( rbind, out )
}

#' Mean F1, populations with F1 of 0.8 or more, and populations kept, per level.
summarise.scores <- function( scores, by, min.cells = 20L ) {
    scores <- scores[ scores$cells >= min.cells, ]
    parts <- split( scores, scores[ c( by, "level" ) ], drop = TRUE )
    out <- do.call( rbind, lapply( parts, function( d ) data.frame(
        d[ 1L, c( by, "level" ), drop = FALSE ], populations = nrow( d ), mean.f1 = round( mean( d$f1 ), 3 ),
        f1.at.least.0.8 = sum( d$f1 >= 0.8 ), kept = sum( d$recall >= 0.5 ), stringsAsFactors = FALSE ) ) )
    rownames( out ) <- NULL
    out[ do.call( order, unname( out[ c( "level", by ) ] ) ), ]
}
