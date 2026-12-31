# sample_qc.R
#
# Quality of each gated sample from two measures: the fraction of its events
# removed by time QC (disturbances in the flow) and the fraction of viable
# cells.  Their product, the usable fraction, is the share of acquired
# events that are viable cells from stable flow.  A sample is flagged when a
# measure passes a fixed limit or, with enough samples, lies far from the
# rest of the cohort (robust z-score, median and MAD, on the bad side only).


#' Sample QC from time QC and viability
#'
#' @title Sample QC
#'
#' @description
#' For each sample gated by \code{\link{run.autogating}}: the fraction
#' removed by time QC (\code{\link{qc.time}}; 0 when time QC was off), the
#' fraction of viable cells (the viable population over its parent), and
#' the usable fraction, (1 - removed) x viable.  Flags:
#' \describe{
#'   \item{\code{time.qc}}{more than \code{ap$time.qc.param$flag.removed}
#'     removed;}
#'   \item{\code{time.qc.review}}{the signal still shifts and a second cut is
#'     proposed (\code{\link{review.time.qc}});}
#'   \item{\code{viability}}{fewer than \code{ap$sample.qc.param$flag.viable}
#'     viable;}
#'   \item{\code{<measure>.outlier}}{with at least
#'     \code{ap$sample.qc.param$min.samples} samples, more than
#'     \code{ap$sample.qc.param$outlier.mad} MADs from the cohort median, on
#'     the bad side (more removed, fewer viable, less usable).}
#' }
#' The table is written to \code{ap$sample.qc.filename} in
#' \code{ap$statistics.dir}.
#'
#' @param gating Result of \code{\link{run.autogating}}.
#' @param ap Autogating parameter object.
#' @param panel Optional panel, to recognise the viability dye (see
#'   \code{\link{anchor.population}}).
#' @param viable Key \code{"gate/population"} of the viable population;
#'   default the anchor population when its gate is on a viability dye.
#'
#' @return \code{data.frame}, one row per sample: sample, n.events (in the
#'   file), n.kept (after time QC), fraction.removed, viable (population
#'   key), n.viable, n.viable.parent, fraction.viable, fraction.usable and
#'   flag (flags joined by ";", \code{NA} when none).
#'
#' @export
sample.qc <- function( gating, ap, panel = NULL, viable = NULL ) {
    param <- ap$sample.qc.param
    pt <- gating$population.table
    gate.defs <- gating$model$gate.definitions

    if ( is.null( viable ) ) {
        anchor <- anchor.population( gate.defs, panel )
        gate <- if ( is.null( anchor ) ) NULL else gates.by.name( gate.defs )[[ sub( "/.*$", "", anchor ) ]]
        if ( !is.null( gate ) && length( viability.channels( referenced.channels( gate ), panel ) ) )
            viable <- anchor
        else
            message( "No gate on a viability dye was found; pass viable = \"gate/population\" for the viability measures." )
    }

    samples <- unique( pt$sample )
    root <- pt[ pt$parent.key == "root", , drop = FALSE ]
    n.kept <- root$n.parent[ match( samples, root$sample ) ]
    qc <- gating$time.qc
    n.events <- if ( is.null( qc ) ) n.kept else qc$n.events[ match( samples, qc$sample ) ]
    v <- if ( is.null( viable ) ) pt[ 0L, , drop = FALSE ] else pt[ pt$key == viable, , drop = FALSE ]
    n.viable <- v$n.events[ match( samples, v$sample ) ]
    n.viable.parent <- v$n.parent[ match( samples, v$sample ) ]

    out <- data.frame( sample = samples, n.events = n.events, n.kept = n.kept,
                       fraction.removed = 1 - n.kept / n.events,
                       viable = if ( is.null( viable ) ) NA_character_ else viable,
                       n.viable = n.viable, n.viable.parent = n.viable.parent,
                       fraction.viable = n.viable / n.viable.parent, stringsAsFactors = FALSE )
    out$fraction.usable <- ( 1 - out$fraction.removed ) * out$fraction.viable

    flags <- list()
    add <- function( name, hit ) {
        hit[ is.na( hit ) ] <- FALSE
        flags[[ name ]] <<- hit
    }
    add( "time.qc", out$fraction.removed > ap$time.qc.param$flag.removed )
    add( "time.qc.review", if ( is.null( qc$second.cut ) ) rep( FALSE, nrow( out ) )
                           else qc$second.cut[ match( samples, qc$sample ) ] %in% "proposed" )
    add( "viability", out$fraction.viable < param$flag.viable )
    outlier <- function( x, sign ) {
        ok <- is.finite( x )
        if ( sum( ok ) < param$min.samples ) return( rep( FALSE, length( x ) ) )
        s <- stats::mad( x[ ok ] )
        if ( s == 0 ) return( rep( FALSE, length( x ) ) )
        sign * ( x - stats::median( x[ ok ] ) ) / s > param$outlier.mad
    }
    add( "time.qc.outlier", outlier( out$fraction.removed, 1 ) )
    add( "viability.outlier", outlier( out$fraction.viable, -1 ) )
    add( "usable.outlier", outlier( out$fraction.usable, -1 ) )
    flags <- do.call( cbind, flags )
    out$flag <- apply( flags, 1L, function( r ) if ( any( r ) ) paste( colnames( flags )[ r ], collapse = ";" )
                                              else NA_character_ )

    dir.create( ap$statistics.dir, recursive = TRUE, showWarnings = FALSE )
    utils::write.csv( out, file.path( ap$statistics.dir, ap$sample.qc.filename ), row.names = FALSE )
    message( sprintf( "Sample QC: %d of %d sample(s) flagged; see %s.", sum( !is.na( out$flag ) ),
                      nrow( out ), ap$sample.qc.filename ) )
    out
}
