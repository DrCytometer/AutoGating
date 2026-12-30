# run_automated_models.R
#
# The HPAP benchmark for the two AutoGating models that need no review of single
# gates: the drawn gates converted by AutoGating as they come out, and the model built
# from the marker names.  Run it from this folder after the benchmark of the reviewed
# model (scripts 01 to 12, names_only_model.R, donor_groups.R):
#
#   Rscript run_automated_models.R
#
# After a stop or a restart of the computer the same command goes on where it was.
# --list, in a second terminal, shows the steps and which are done.
#
# The models are trained and retrained side by side, every sample is then read once
# and gated with all of them, and the scores, statistics and figures of the two
# models are made at the same time.  The spike-in is made for the reviewed model only.
#
# The results of the reviewed model are only read.  Reused from them: the FlowSOM and
# PhenoGraph clusterings, the drawn labels and counts, the tests of the clusterings,
# the FlowJo gates and the authors' table.
#
# Everything new goes to
#   <out.dir>/automated/converted, names_only   results of each model, in the layout
#                                               of <out.dir>
#   <out.dir>/automated/summary                 the models side by side (summary.R)
#   <hpap>/automated                            the two trained models and their maps

args <- commandArgs( trailingOnly = TRUE )
source( "automated_functions.R" )
say <- function( ... ) message( format( Sys.time(), "%d %b %H:%M  " ), ... )
stop.here <- function( ... ) { message( "\nSTOPPED. ", ... ); quit( save = "no", status = 1L ) }
# Settings in `cfg`, when this script is sourced with one, apply to every step.
given <- if ( exists( "cfg" ) ) cfg else list()
cfg <- benchmark.config()
main <- main.dir( cfg ); out <- automated.dir( cfg )

# ---- Steps ------------------------------------------------------------------------------

dir.create( file.path( out, "logs" ), recursive = TRUE, showWarnings = FALSE )
#' The results of the benchmark run that do not depend on the gating model.
copy.shared <- function() {
    copy <- function( from, to ) {
        dir.create( dirname( to ), recursive = TRUE, showWarnings = FALSE )
        if ( !file.copy( from, to, overwrite = TRUE, copy.date = TRUE ) ) stop.here( "Could not copy ", from )
    }
    inside <- function( folder, pattern ) file.path( folder, list.files( file.path( main, folder ), pattern ) )
    files <- c( "samples.csv", "sample_batch.csv", "phenograph_knn.rds", inside( "flowsom", "\\.rds$" ), inside( "phenograph", "\\.rds$" ),
                file.path( "stats", c( "authors_published.csv", "authors_mixed.csv", "flowjo.csv", "cluster_targets.csv" ) ),
                inside( "stats", "^(flowsom|phenograph)_.*\\.csv$" ),
                "umap.rds" )
    missing <- files[ !file.exists( file.path( main, files ) ) ]
    if ( length( missing ) ) stop.here( "Not found in ", main, ": ", paste( missing, collapse = ", " ) )
    for ( arm in arms ) for ( f in files ) copy( file.path( main, f ), file.path( arm.dir( cfg, arm ), f ) )
    # Scores per donor group read the names-only labels beside the converted model.
    for ( f in inside( "names_only", "\\.rds$" ) ) copy( file.path( main, f ), file.path( arm.dir( cfg, "converted" ), f ) )
    TRUE
}

rscript <- file.path( R.home( "bin" ), if ( .Platform$OS.type == "windows" ) "Rscript.exe" else "Rscript" )
log.of <- function( step ) file.path( out, "logs", paste0( gsub( "[^A-Za-z0-9._-]+", "_", step ), ".log" ) )
done.dir <- file.path( out, "steps_done" )
dir.create( done.dir, showWarnings = FALSE )
done.of <- function( step ) file.path( done.dir, paste0( gsub( "[^A-Za-z0-9._-]+", "_", step ), ".txt" ) )

#' Run one step unless it is done, and note its time; TRUE when it is done.  `run` is a
#' function, or the name of a script, which gets an R process of its own with the
#' settings of the model.
do.step <- function( step ) {
    if ( file.exists( done.of( step$name ) ) ) return( TRUE )
    start <- Sys.time()
    if ( is.function( step$run ) ) ok <- isTRUE( step$run() ) else {
        file <- tempfile( fileext = ".R" ); messages <- tempfile()
        settings <- if ( is.null( step$arm ) ) given else utils::modifyList( given, arm.settings( cfg, step$arm ) )
        writeLines( c( paste( "cfg <-", paste( deparse( settings ), collapse = "\n" ) ),
                       if ( startsWith( step$run, "figures_paper" ) ) "source( 'compare_config.R' )", sprintf( "source( %s )", deparse( step$run ) ) ), file )
        # A port of its own for the parallel sessions of every step that runs at the same time.
        Sys.setenv( R_PARALLEL_PORT = 11200L + step$number )
        status <- suppressWarnings( system2( rscript, shQuote( normalizePath( file, "/" ) ), stdout = log.of( step$name ), stderr = messages ) )
        if ( file.exists( messages ) ) file.append( log.of( step$name ), messages )
        ok <- status == 0L
    }
    if ( ok ) writeLines( sprintf( "%s, %.1f min", format( Sys.time(), "%Y-%m-%d %H:%M" ), as.numeric( difftime( Sys.time(), start, units = "mins" ) ) ), done.of( step$name ) )
    ok
}
do.steps <- function( lane ) { for ( step in lane ) if ( !do.step( step ) ) return( step$name ); "" }

# ---- Steps in order: each row waits for the one before, the lanes of a row run side by side ----

chain <- c( "04 score" = "04_score.R", "07 statistics" = "07_statistics.R", "04c separation" = "04c_separation.R", "05 figures" = "05_figures.R",
            "11 stability" = "11_retraining_stability.R", "12 batch shift" = "12_batch_shift.R", "fig4" = "figures_paper/fig4_hpap_resolution.R",
            "figS3" = "figures_paper/figS3_hpap_umap.R", "figS5" = "figures_paper/figS5_batch_shift.R" )
of.arm <- function( arm, scripts ) lapply( names( scripts ), function( s ) list( name = paste0( arm, ": ", s ), run = scripts[[ s ]], arm = arm ) )
rows <- list(
    list( list( list( name = "copy shared results", run = copy.shared ),
                list( name = "models", run = "train_automated_models.R" ), list( name = "gate samples", run = "gate_samples.R" ) ) ),
    c( lapply( arms, of.arm, chain ), lapply( arms, of.arm, c( "04b neighbours" = "04b_knn_consistency.R" ) ),
       list( of.arm( "converted", c( "donor groups" = "donor_groups.R" ) ) ) ),
    lapply( arms, of.arm, c( "08 power" = "08_power.R", "fig5" = "figures_paper/fig5_hpap_statistics.R", "figS4" = "figures_paper/figS4_hpap_reliability.R" ) ),
    list( list( list( name = "summary", run = "summary.R" ), list( name = "figure of the models", run = "figures_paper/fig_models.R" ) ) ) )
number <- 0L
rows <- lapply( rows, lapply, lapply, function( step ) { number <<- number + 1L; step$number <- number; step } )

if ( "--list" %in% args ) {
    for ( step in unlist( unlist( rows, recursive = FALSE ), recursive = FALSE ) )
        cat( sprintf( "%-24s  %s\n", if ( file.exists( done.of( step$name ) ) ) readLines( done.of( step$name ) ) else "", step$name ) )
    quit( save = "no" )
}
for ( lanes in rows ) {
    if ( length( lanes ) == 1L ) {
        failed <- ""
        for ( step in lanes[[ 1L ]] ) if ( failed == "" && !file.exists( done.of( step$name ) ) ) { say( step$name ); if ( !do.step( step ) ) failed <- step$name }
    } else {
        say( "Both models side by side: ", paste( unique( sub( "^[^:]*: ", "", vapply( unlist( lanes, recursive = FALSE ), `[[`, "", "name" ) ) ), collapse = ", " ) )
        cl <- parallel::makeCluster( length( lanes ) )
        parallel::clusterExport( cl, c( "cfg", "given", "rscript", "out", "done.dir", "log.of", "done.of", "do.step", "arm.settings", "arm.dir", "automated.dir", "main.dir" ) )
        failed <- unlist( parallel::parLapplyLB( cl, lanes, do.steps, chunk.size = 1L ) )
        parallel::stopCluster( cl )
    }
    for ( f in failed[ failed != "" ] ) message( "\nStep \"", f, "\" failed. Last lines of ", log.of( f ), ":\n  ",
        paste( utils::tail( if ( file.exists( log.of( f ) ) ) readLines( log.of( f ), warn = FALSE ), 12L ), collapse = "\n  " ) )
    if ( any( failed != "" ) ) stop.here( "The same command goes on from here." )
}
say( "All steps are done. Tables and figure: ", file.path( out, "summary" ) )
