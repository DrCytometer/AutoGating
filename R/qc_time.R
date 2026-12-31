# qc_time.R
#
# Cleanup of each sample before gating: events acquired while the flow was
# disturbed (clogs, bubbles, a change in flow rate or in signal) are
# removed, so that every population, and the root count its frequencies are
# calculated from, comes from the stable part of the acquisition.  The
# method follows the published descriptions of PeacoQC (Emmaneel et al.,
# Cytometry A 2022) and flowAI (Monaco et al., Bioinformatics 2016):
#
#   1. Events are split, in acquisition order, into consecutive bins of
#      max(min.events.per.bin, ceiling(n / max.bins)) events; the remainder
#      joins the last bin.
#   2. Signal, for each scatter and fluorescence channel, by one of two
#      statistics per bin (param$signal):
#        "quantiles"  the fraction of the bin's events above each of the
#                     channel's quartiles over the whole sample (default);
#        "median"     the bin median.
#      A bin is flagged when, on any channel, a statistic lies more than
#      `mad` MADs from the median of that statistic over all bins and also
#      differs from it by more than `min.shift` (display units for the
#      median, a fraction of events for the quartiles).  The MAD shrinks
#      with the events per bin, so without the floor a large file loses
#      shifts too small to matter that a small file keeps.  The bin
#      median jumps between modes when a channel is split about evenly
#      between two populations (debris and cells on SSC, CD45- and CD45+),
#      so it flags stable bins there; the quartile fractions change smoothly
#      with the mixture and do not.
#   3. Flow rate, when the sample has a Time channel: the log of each bin's
#      events per unit time, against its running median over
#      `rate.window` bins, flagged when the difference lies more than `mad`
#      MADs out and is larger than two ticks of the clock explain.  Some
#      cytometers record Time in steps of 10 ms, and a bin then spans only a
#      few ticks: rounding alone changes its duration by a tick or two,
#      which is not a change in flow.  The tick is the smallest difference
#      between neighbouring time stamps.  A brief change (clog, bubble,
#      surge) is flagged; a lasting one, such as the flow rate set
#      differently part way through the acquisition, becomes the running
#      median and is not.  A bin in which Time restarts (its duration is
#      not positive, e.g. acquisitions joined in one file) is not checked
#      for rate; small decreases between neighbouring events (time stamps
#      slightly out of order) do not matter at the scale of a bin.
#   4. Runs of fewer than `consecutive.bins` unflagged bins lying between
#      flagged bins are removed as well.
#
# Simplifications in this version: bins do not overlap (PeacoQC overlaps
# them by half), quartile fractions or bin medians stand in for PeacoQC's
# density peaks, and there is no isolation tree (PeacoQC) or changepoint
# step (flowAI).


#' Remove disturbances in the flow over time
#'
#' @title Time QC
#'
#' @description
#' Finds the events acquired while the flow or the signal was disturbed
#' (see the file header of \code{qc_time.R} for the method).  Run on every
#' event of one sample, in acquisition order, on the display scale (e.g.
#' \code{\link{read.sample.events}}).  Differences in flow rate that the
#' resolution of the Time channel explains are ignored.  With
#' \code{ap$time.qc}, \code{\link{setup.autogating}} and
#' \code{\link{run.autogating}} apply it to every sample before gating.
#'
#' @param data Event matrix of one sample, in acquisition order, columns
#'   named by channel.
#' @param channels Channels whose signal is checked (scatter and
#'   fluorescence).
#' @param time.channel Time channel (raw units), or \code{NULL}: no
#'   flow-rate check.
#' @param param Settings: \code{max.bins}, \code{min.events.per.bin},
#'   \code{min.bins} (fewer bins: no events removed), \code{signal}
#'   ("quantiles" or "median"), \code{mad}, \code{min.shift},
#'   \code{rate.window},
#'   \code{consecutive.bins} and \code{flag.removed} (fraction removed above
#'   which the sample is flagged); default \code{ap$time.qc.param} of
#'   \code{\link{get.autogating.param}}.
#'
#' @return List with
#'   \describe{
#'     \item{\code{keep}}{Logical, one per event.}
#'     \item{\code{summary}}{One-row \code{data.frame}: n.events,
#'       n.removed, fraction.removed, the fraction of events in bins flagged
#'       by each check (fraction.signal, fraction.rate,
#'       fraction.consecutive; a bin can be flagged by more than one),
#'       n.bins, events.per.bin, time.monotonic (Time never decreases;
#'       \code{NA} without a Time channel), flag ("time.qc" when more than \code{flag.removed} is
#'       removed, else \code{NA}) and message.}
#'     \item{\code{bins}}{\code{data.frame}, one row per bin: first.event,
#'       last.event, shift (largest difference of a signal statistic from
#'       its median over all bins) and shift.channel (its channel), signal,
#'       rate, consecutive and removed.}
#'   }
#'
#' @export
qc.time <- function( data, channels, time.channel = NULL,
                     param = get.autogating.param.minimal()$time.qc.param ) {
    n <- nrow( data )
    per.bin <- max( as.integer( param$min.events.per.bin ), ceiling( n / param$max.bins ) )
    n.bins <- n %/% per.bin
    summary <- data.frame( n.events = n, n.removed = 0L, fraction.removed = 0,
                           fraction.signal = 0, fraction.rate = 0, fraction.consecutive = 0,
                           n.bins = n.bins, events.per.bin = per.bin, time.monotonic = NA,
                           flag = NA_character_, message = "", stringsAsFactors = FALSE )
    if ( n.bins < param$min.bins ) {
        summary$message <- sprintf( "Too few events for time QC (%d bins of %d); no events removed.",
                                    n.bins, per.bin )
        return( list( keep = rep( TRUE, n ), summary = summary, bins = data.frame() ) )
    }
    bin <- pmin( ( seq_len( n ) - 1L ) %/% per.bin + 1L, n.bins )
    first <- ( seq_len( n.bins ) - 1L ) * per.bin + 1L
    last <- c( first[ -1L ] - 1L, n )

    outlying <- function( v, floor = 0 ) {
        ok <- is.finite( v )
        s <- stats::mad( v[ ok ] )
        if ( !is.finite( s ) || s == 0 ) return( rep( FALSE, length( v ) ) )
        !ok | abs( v - stats::median( v[ ok ] ) ) > max( param$mad * s, floor )
    }
    min.shift <- param$min.shift %||% 0
    shift <- numeric( n.bins )
    shift.channel <- rep( NA_character_, n.bins )
    check.signal <- function( v, ch ) {
        d <- abs( v - stats::median( v ) )
        larger <- d > shift
        shift[ larger ] <<- d[ larger ]
        shift.channel[ larger ] <<- ch
        outlying( v, min.shift )
    }

    whole <- seq_len( ( n.bins - 1L ) * per.bin )
    bin.n <- c( rep( per.bin, n.bins - 1L ), n - first[ n.bins ] + 1L )
    signal <- logical( n.bins )
    for ( ch in channels ) {
        v <- data[ , ch ]
        if ( identical( param$signal, "median" ) ) {
            m <- c( apply( matrix( v[ whole ], nrow = per.bin ), 2L, stats::median ),
                    stats::median( v[ first[ n.bins ]:n ] ) )
            signal <- signal | check.signal( m, ch )
        } else {
            for ( cut in unique( stats::quantile( v, c( 0.25, 0.5, 0.75 ), names = FALSE ) ) )
                signal <- signal | check.signal( tabulate( bin[ v > cut ], n.bins ) / bin.n, ch )
        }
    }

    rate <- logical( n.bins )
    if ( !is.null( time.channel ) ) {
        t <- data[ , time.channel ]
        summary$time.monotonic <- !anyNA( t ) && all( diff( t ) >= 0 )
        duration <- c( t[ first[ -1L ] ], t[ n ] ) - t[ first ]
        events <- c( rep( per.bin, n.bins - 1L ), last[ n.bins ] - first[ n.bins ] )
        restart <- !is.finite( duration ) | duration <= 0
        log.rate <- rep( NA_real_, n.bins )
        log.rate[ !restart ] <- log( events[ !restart ] / duration[ !restart ] )
        if ( any( !restart ) ) {
            filled <- stats::approx( which( !restart ), log.rate[ !restart ], seq_len( n.bins ), rule = 2 )$y
            window <- min( as.integer( param$rate.window %||% 51L ), n.bins )
            window <- window - ( window %% 2L == 0L )
            step <- diff( t )
            tick <- min( step[ is.finite( step ) & step > 0 ] )
            rate.floor <- log1p( 2 * tick / stats::median( duration[ !restart ] ) )
            rate <- outlying( filled - stats::runmed( filled, window, endrule = "median" ), rate.floor ) & !restart
        }
        if ( any( restart ) )
            summary$message <- sprintf( "Time restarts in %d bin(s); their flow rate is not checked.",
                                        sum( restart ) )
    }

    flagged <- signal | rate
    runs <- rle( flagged )
    k <- length( runs$lengths )
    short <- !runs$values & runs$lengths < param$consecutive.bins & seq_len( k ) > 1L & seq_len( k ) < k
    consecutive <- inverse.rle( list( lengths = runs$lengths, values = short ) )
    removed <- flagged | consecutive

    keep <- !removed[ bin ]
    share <- function( b ) sum( b[ bin ] ) / n
    summary$n.removed <- sum( !keep )
    summary$fraction.removed <- summary$n.removed / n
    summary$fraction.signal <- share( signal )
    summary$fraction.rate <- share( rate )
    summary$fraction.consecutive <- share( consecutive )
    if ( summary$fraction.removed > param$flag.removed )
        summary$flag <- "time.qc"
    list( keep = keep, summary = summary,
          bins = data.frame( first.event = first, last.event = last, shift = shift,
                             shift.channel = shift.channel, signal = signal, rate = rate,
                             consecutive = consecutive, removed = removed ) )
}
