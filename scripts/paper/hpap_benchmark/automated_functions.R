# automated_functions.R
#
# Folders and settings of the two automated models of the HPAP benchmark:
# "converted" (the drawn gates converted, no review edits) and "names_only"
# (built from the marker names).  Used by run_automated_models.R and its scripts.

arms <- c( "converted", "names_only" )

#' The settings of compare_config.R, without changing the calling environment.
benchmark.config <- function() {
    env <- new.env( parent = globalenv() )
    sys.source( "compare_config.R", envir = env )
    env$cfg
}

#' Results of the finished benchmark run, which are only read.
main.dir <- function( cfg ) cfg$out.dir

#' Results of the automated models, and of one of them.
automated.dir <- function( cfg ) file.path( cfg$out.dir, "automated" )
arm.dir <- function( cfg, arm ) file.path( automated.dir( cfg ), arm )

#' Settings of a model, as overrides for compare_config.R.  The scripts of the two
#' models run at the same time, so each takes half of the parallel sessions.
arm.settings <- function( cfg, arm ) c(
    list( test.workers = max( 1L, cfg$test.workers %/% 2L ), score.workers = max( 1L, cfg$score.workers %/% 2L ),
          install.autogating = FALSE, out.dir = arm.dir( cfg, arm ),
          model.file = file.path( "automated", paste0( arm, ".agmodel" ) ),
          population.map = file.path( "automated", paste0( arm, "_populations.csv" ) ) ),
    if ( arm == "converted" ) list( clustering.scores = file.path( main.dir( cfg ), "scores_populations.csv" ) ) else
        list( levels.file = "levels_names_only.csv", activation.file = "activation_names_only.csv" ) )

event.file <- function( dir, s ) file.path( dir, "events", paste0( gsub( "[^A-Za-z0-9._+-]+", "_", s ), ".rds" ) )

#' Free memory of the computer in GB; NA when it cannot be read.
free.memory <- function() {
    kb <- tryCatch( suppressWarnings( if ( .Platform$OS.type == "windows" )
        as.numeric( utils::tail( trimws( system2( "powershell", c( "-NoProfile", "-Command", shQuote( "(Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory", type = "cmd" ) ),
                                                  stdout = TRUE, stderr = FALSE ) ), 1L ) ) else
        as.numeric( gsub( "[^0-9]", "", grep( "^MemAvailable", readLines( "/proc/meminfo" ), value = TRUE ) ) ) ), error = function( e ) NA_real_ )
    if ( length( kb ) == 1L && is.finite( kb ) ) kb / 2^20 else NA_real_
}

#' Parallel R sessions for tasks that need `each.gb` of memory: as many as fit in 80%
#' of the free memory, leaving two processor cores, at most `most`; `usual` when the
#' free memory is not known.
sessions.for <- function( each.gb, usual, most ) {
    free <- free.memory()
    if ( is.na( free ) ) return( usual )
    max( 1L, min( most, parallel::detectCores() - 2L, floor( 0.8 * free / each.gb ) ) )
}
