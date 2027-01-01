# display_events.R
#
# A sample of the events of each gated file, kept with the population each
# event was gated into, so that a population can be looked at again after a
# run without reading the FCS files.  run.autogating() writes one file per
# sample to <statistics.dir>/display_events (ap$display.events events each,
# default 20,000; 0 keeps none).  A file holds the channels the gates use,
# on the display scale, and the rows of every population.
#
# Events pooled from several samples get an equal share from each sample, so
# a sample with many events does not decide what a group looks like.


display.events.folder <- "display_events"

# Parameters of the gate figures kept with a run's display events.
display.param <- c( "figure.max.events", "density.grid.n", "bandwidth.factor", "figure.point.size",
                    "figure.text.size", "figure.width", "figure.label.size", "figure.label.alpha" )


#' Display events of one gated sample
#'
#' @title Display Record
#'
#' @param gate.defs List of gate definitions.
#' @param result Gating result (\code{\link{run.gating}}).
#' @param data Event matrix the result refers to.
#' @param channels Channels kept.
#' @param n.max Most events kept.
#' @param seed Seed of the subsample.
#'
#' @return List with events (matrix), populations (population key -> rows
#'   of events) and n.total (events gated).
#'
#' @keywords internal
display.record <- function( gate.defs, result, data, channels, n.max = 20000L, seed = 0L ) {
    n <- nrow( data )
    rows <- if ( n > n.max ) sort( seeded.call( seed, function() sample.int( n, n.max ) ) ) else seq_len( n )
    position <- integer( n )
    position[ rows ] <- seq_along( rows )
    populations <- list()
    for ( g in ordered.gate.defs( gate.defs ) ) {
        events <- result$events[[ g$gate.name ]]
        for ( p in names( events ) ) {
            at <- position[ events[[ p ]] ]
            populations[[ population.key( g$gate.name, p ) ]] <- sort( at[ at > 0L ] )
        }
    }
    events <- signif( data[ rows, intersect( channels, colnames( data ) ), drop = FALSE ], 5L )
    rownames( events ) <- NULL
    list( events = events, populations = populations, n.total = n )
}


#' Channels the gate figures need
#' @title Gate Figure Channels
#' @param gate.defs List of gate definitions.
#' @param boundaries Trained boundaries (gate name -> entries).
#' @return Character vector.
#' @keywords internal
display.channels <- function( gate.defs, boundaries ) {
    by.name <- gates.by.name( gate.defs )
    out <- lapply( gate.defs, function( g ) {
        g.eff <- effective.gate.def( g, by.name )
        b <- boundaries[[ g$gate.name ]]
        c( gate.channels( g.eff ), if ( length( b ) ) figure.channels( g.eff, b ) )
    } )
    unique( unlist( out ) )
}


#' Whether the display events of a run can be read
#' @title Display Events Available
#' @param gating Result of \code{\link{run.autogating}}.
#' @param dir Statistics directory of the run (default: where the run wrote
#'   it).
#' @return Logical.
#' @keywords internal
has.display.events <- function( gating, dir = NULL ) {
    d <- gating$display
    !is.null( d ) && length( d$files ) > 0L &&
        all( file.exists( file.path( dir %||% d$dir, display.events.folder, d$files ) ) )
}


#' Events of the parents of populations, pooled over samples
#'
#' @title Pooled Populations
#'
#' @description
#' The display events of each population's parent population, pooled over
#' the samples with an equal share of each (a seeded subsample).  The events
#' of a sample are read once for all populations.  In a run with gates for each
#' batch, the samples of one batch are pooled (\code{\link{drawn.batch}}).
#'
#' @param gating Result of \code{\link{run.autogating}}.
#' @param keys Population keys (\code{"gate/population"}).
#' @param samples Samples to pool.
#' @param dir Statistics directory of the run (default: where the run wrote
#'   it).
#' @param max.events Most events in all of one population.
#' @param seed Seed of the subsamples.
#' @param progress Function of a fraction, or \code{NULL}.
#'
#' @return List named by key of lists with events (matrix with the channels
#'   of the gate), fractions (share of the pooled events in each population
#'   of the gate), samples (those with events) and, in a run with gates for
#'   each batch, batch; \code{NULL} for a population without events.
#'
#' @keywords internal
pooled.populations <- function( gating, keys, samples, dir = NULL, max.events = 100000L, seed = 0L, progress = NULL ) {
    d <- gating$display
    samples <- intersect( samples, names( d$files ) )
    shown <- drawn.batch( gating, samples )
    model <- gating$model
    if ( !is.null( shown ) && length( samples ) ) {
        samples <- shown$samples
        model <- gating$models[[ shown$batch ]]
    }
    out <- stats::setNames( vector( "list", length( keys ) ), keys )
    if ( length( samples ) == 0L ) return( out )
    gates <- gates.by.name( model$gate.definitions )
    plans <- lapply( stats::setNames( nm = keys ), function( key ) {
        gate <- gates[[ parse.population.key( key, gates )[ 1L ] ]]
        boundary <- model$trained.boundaries[[ gate$gate.name ]]
        full <- effective.gate.def( gate, gates )
        list( parent = if ( has.value( gate$parent.gate ) ) population.key( gate$parent.gate, gate$parent.popul %||% "" ),
              populations = names( gate$populations ), siblings = population.key( gate$gate.name, names( gate$populations ) ),
              channels = unique( c( gate.channels( full ), if ( length( boundary ) ) figure.channels( full, boundary ) ) ) )
    } )
    share <- max( 1L, as.integer( max.events ) %/% length( samples ) )
    chunks <- lapply( seq_along( samples ), function( i ) {
        rec <- readRDS( file.path( dir %||% d$dir, display.events.folder, d$files[[ samples[ i ] ]] ) )
        if ( !is.null( progress ) ) progress( i / length( samples ) )
        lapply( plans, function( p ) {
            rows <- if ( is.null( p$parent ) ) seq_len( nrow( rec$events ) ) else rec$populations[[ p$parent ]]
            if ( length( rows ) > share )
                rows <- sort( rows[ seeded.call( seed, function() sample.int( length( rows ), share ) ) ] )
            list( events = rec$events[ rows, intersect( p$channels, colnames( rec$events ) ), drop = FALSE ],
                  inside = vapply( p$siblings, function( k ) sum( rows %in% rec$populations[[ k ]] ), numeric( 1 ) ) )
        } )
    } )
    for ( j in seq_along( plans ) ) {
        own <- lapply( chunks, `[[`, j )
        n <- vapply( own, function( ch ) nrow( ch$events ), numeric( 1 ) )
        if ( sum( n ) == 0 ) next
        out[[ j ]] <- list( events = do.call( rbind, lapply( own, `[[`, "events" ) ),
                                fractions = stats::setNames( Reduce( `+`, lapply( own, `[[`, "inside" ) ) / sum( n ), plans[[ j ]]$populations ),
                                samples = samples[ n > 0 ], batch = shown$batch )
    }
    out
}


#' Events of a population's parent, pooled over samples
#' @title Pooled Population
#' @param key Population key.
#' @inheritParams pooled.populations
#' @return The entry of \code{\link{pooled.populations}} for \code{key}.
#' @keywords internal
pooled.population <- function( gating, key, samples, dir = NULL, max.events = 100000L, seed = 0L )
    pooled.populations( gating, key, samples, dir, max.events, seed )[[ 1L ]]
