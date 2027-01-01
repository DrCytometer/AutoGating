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
#   5. When the signal jumps through much of an acquisition, the jumps
#      inflate the MAD and are kept.  Bins that are kept although a quartile
#      fraction lies more than `review.shift` from its median form a proposed
#      second cut, with the short runs between them as in step 4.  It is
#      reported when it holds at least `review.events` of the events, and is
#      made only for samples a person has approved (`review.time.qc`).
#      Quartile fractions only: a bin median has no common scale.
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
#'   \code{consecutive.bins}, \code{flag.removed} (fraction removed above
#'   which the sample is flagged), \code{review.shift} and
#'   \code{review.events} (shift above which bins that were kept are proposed
#'   for a second cut, and the smallest fraction of events worth proposing);
#'   default \code{ap$time.qc.param} of
#'   \code{\link{get.autogating.param}}.
#' @param second.cut Logical.  Make the second cut, if one is proposed (see
#'   \code{\link{review.time.qc}}).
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
#'       removed, else \code{NA}), message, second.cut ("proposed" or "made";
#'       \code{NA} when the signal does not call for one), fraction.proposed
#'       (events in the second cut) and proposed.channel (the channel that
#'       shifts in most of it).}
#'     \item{\code{bins}}{\code{data.frame}, one row per bin: first.event,
#'       last.event, shift (largest difference of a signal statistic from
#'       its median over all bins) and shift.channel (its channel), signal,
#'       rate, consecutive, removed, flow (events per unit time, \code{NA}
#'       where unknown) and proposed (in the second cut, made or not).}
#'   }
#'
#' @export
qc.time <- function( data, channels, time.channel = NULL,
                     param = get.autogating.param.minimal()$time.qc.param,
                     second.cut = FALSE ) {
    n <- nrow( data )
    per.bin <- max( as.integer( param$min.events.per.bin ), ceiling( n / param$max.bins ) )
    n.bins <- n %/% per.bin
    summary <- data.frame( n.events = n, n.removed = 0L, fraction.removed = 0,
                           fraction.signal = 0, fraction.rate = 0, fraction.consecutive = 0,
                           n.bins = n.bins, events.per.bin = per.bin, time.monotonic = NA,
                           flag = NA_character_, message = "", second.cut = NA_character_,
                           fraction.proposed = 0, proposed.channel = NA_character_,
                           stringsAsFactors = FALSE )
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
    flow <- rep( NA_real_, n.bins )
    if ( !is.null( time.channel ) ) {
        t <- data[ , time.channel ]
        summary$time.monotonic <- !anyNA( t ) && all( diff( t ) >= 0 )
        duration <- c( t[ first[ -1L ] ], t[ n ] ) - t[ first ]
        events <- c( rep( per.bin, n.bins - 1L ), last[ n.bins ] - first[ n.bins ] )
        restart <- !is.finite( duration ) | duration <= 0
        flow[ !restart ] <- events[ !restart ] / duration[ !restart ]
        log.rate <- log( flow )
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

    short.runs <- function( flagged ) {
        runs <- rle( flagged )
        k <- length( runs$lengths )
        runs$values <- !runs$values & runs$lengths < param$consecutive.bins & seq_len( k ) > 1L & seq_len( k ) < k
        inverse.rle( runs )
    }
    flagged <- signal | rate
    consecutive <- short.runs( flagged )
    removed <- flagged | consecutive
    share <- function( b ) sum( b[ bin ] ) / n

    proposed <- logical( n.bins )
    if ( !identical( param$signal, "median" ) ) {
        shifted <- !removed & shift > ( param$review.shift %||% 0.3 )
        cut <- removed | shifted
        cut <- cut | short.runs( cut )
        if ( share( cut & !removed ) >= ( param$review.events %||% 0.05 ) && !all( cut ) ) {
            proposed <- cut & !removed
            summary$second.cut <- if ( second.cut ) "made" else "proposed"
            summary$fraction.proposed <- share( proposed )
            by.channel <- table( shift.channel[ shifted ] )
            summary$proposed.channel <- names( by.channel )[ which.max( by.channel ) ]
            if ( second.cut ) removed <- cut
        }
    }

    keep <- !removed[ bin ]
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
                             consecutive = consecutive, removed = removed, flow = flow,
                             proposed = proposed ) )
}


#' Review the second cuts proposed by time QC
#'
#' @title Review Time QC
#'
#' @description
#' When the signal jumps through much of an acquisition, \code{\link{qc.time}}
#' takes the jumps as usual for that sample and keeps them.  This function
#' checks every sample, draws those in which many events are still shifted,
#' and asks for each whether the proposed second cut should be made.  Nothing
#' is removed without a yes.
#'
#' Give the approved samples to the parameters, then set up and gate again:
#' \preformatted{review <- review.time.qc( fcs.setup, ap )
#' ap$time.qc.second.cut <- review$sample[ review$approved \%in\% TRUE ]
#' fcs.setup <- setup.autogating( ap )}
#'
#' Without a person to ask, look at the figures and name the samples in
#' \code{ap$time.qc.second.cut} by hand.
#'
#' @param fcs.setup List returned by \code{\link{setup.autogating}}.
#' @param ap Autogating parameter object.
#' @param ask Logical.  Show each figure and ask.  Default: in an interactive
#'   session.
#'
#' @return \code{data.frame}, one row per sample to review: sample,
#'   fraction.removed (by the first cut), fraction.proposed (by the second,
#'   in addition), proposed.channel, approved (\code{NA} when not asked) and
#'   figure (PNG file, in the folder \code{time_qc_review} of
#'   \code{ap$statistics.dir}).
#'
#' @export
review.time.qc <- function( fcs.setup, ap, ask = interactive() ) {
    folder <- file.path( ap$statistics.dir, "time_qc_review" )
    proposals <- qc.time.proposals( fcs.setup, ap )
    review <- lapply( names( proposals ), function( s ) {
        q <- proposals[[ s ]]
        dir.create( folder, recursive = TRUE, showWarnings = FALSE )
        file <- file.path( folder, paste0( gsub( "[^A-Za-z0-9._+-]+", "_", s ), ".png" ) )
        fig <- qc.time.figure( q, s )
        ggplot2::ggsave( file, fig, device = ragg::agg_png, width = 9, height = 5, dpi = 300 )
        approved <- NA
        if ( ask ) {
            print( fig )
            approved <- isTRUE( utils::askYesNo( sprintf(
                "%s: the signal still shifts, mostly in %s. Leave out another %.1f%% of the events (amber)?",
                s, q$summary$proposed.channel, 100 * q$summary$fraction.proposed ), default = FALSE ) )
        }
        data.frame( sample = s, q$summary[ c( "fraction.removed", "fraction.proposed", "proposed.channel" ) ],
                    approved = approved, figure = file, stringsAsFactors = FALSE )
    } )
    review <- do.call( rbind, review )
    if ( is.null( review ) ) {
        message( "Time QC: no sample needs a review." )
        return( data.frame( sample = character( 0 ), fraction.removed = numeric( 0 ), fraction.proposed = numeric( 0 ),
                            proposed.channel = character( 0 ), approved = logical( 0 ), figure = character( 0 ) ) )
    }
    message( sprintf( "Time QC: %d of %d sample(s) to review; figures in %s.", nrow( review ),
                      length( fcs.setup$fcs.sample ), folder ) )
    review
}


#' Samples with a proposed second cut
#'
#' @title QC Time Proposals
#'
#' @param fcs.setup List returned by \code{\link{setup.autogating}}.
#' @param ap Autogating parameter object.
#' @param progress Optional function, called with the number and the name of
#'   each sample before it is checked.
#'
#' @return List named by sample: summary and bins of \code{\link{qc.time}},
#'   without the second cut made, for the samples it is proposed for.
#'
#' @keywords internal
qc.time.proposals <- function( fcs.setup, ap, progress = NULL ) {
    channels <- qc.time.channels( fcs.setup )
    samples <- as.character( fcs.setup$fcs.sample )
    checked <- lapply( seq_along( samples ), function( i ) {
        if ( !is.null( progress ) ) progress( i, samples[ i ] )
        q <- qc.time( read.sample.events( fcs.setup, samples[ i ] ), channels$signal, channels$time, ap$time.qc.param )
        if ( !is.na( q$summary$second.cut ) ) q[ c( "summary", "bins" ) ]
    } )
    Filter( Negate( is.null ), stats::setNames( checked, samples ) )
}


#' Flow rate and signal shift over one acquisition
#'
#' @title QC Time Figure
#'
#' @param q Result of \code{\link{qc.time}}.
#' @param title Title, usually the sample.
#'
#' @return A \code{ggplot}: per bin, the flow rate relative to its median and
#'   the largest shift of any channel.  Bins that are removed are shaded red,
#'   those of a second cut that was not made amber.
#'
#' @importFrom rlang .data
#'
#' @keywords internal
qc.time.figure <- function( q, title = NULL ) {
    b <- q$bins
    panels <- c( "Flow (% of median)", "Signal shift (%)" )
    x <- ( b$first.event + b$last.event ) / 2
    lines <- data.frame( x = x, y = c( 100 * b$flow / stats::median( b$flow, na.rm = TRUE ), 100 * b$shift ),
                         panel = factor( rep( panels, each = nrow( b ) ), panels ) )
    shade <- c( "Left out", "Proposed second cut" )
    b$shade <- factor( ifelse( b$removed, shade[ 1L ], ifelse( b$proposed, shade[ 2L ], NA ) ), shade )
    ggplot2::ggplot() +
        ggplot2::geom_rect( data = b[ !is.na( b$shade ), ],
                            ggplot2::aes( xmin = .data$first.event - 0.5, xmax = .data$last.event + 0.5,
                                          ymin = -Inf, ymax = Inf, fill = .data$shade ), alpha = 0.35 ) +
        ggplot2::geom_line( data = lines[ is.finite( lines$y ), ], ggplot2::aes( x = .data$x, y = .data$y ),
                            colour = "#4477AA", linewidth = 0.4 ) +
        ggplot2::facet_wrap( ~ panel, ncol = 1L, scales = "free_y", strip.position = "left" ) +
        ggplot2::scale_fill_manual( values = stats::setNames( c( "#CC3311", "#DDAA33" ), shade ), name = NULL ) +
        ggplot2::scale_x_continuous( labels = function( v ) format( v, big.mark = ",", scientific = FALSE, trim = TRUE ) ) +
        ggplot2::labs( x = "Event, in order of acquisition", y = NULL, title = title,
                       subtitle = sprintf( "%.1f%% of events removed", 100 * q$summary$fraction.removed ) ) +
        ggplot2::theme_bw() +
        ggplot2::theme( strip.placement = "outside", strip.background = ggplot2::element_blank(),
                        legend.position = "top" )
}


#' Channels time QC looks at
#'
#' @title QC Time Channels
#'
#' @param fcs.setup List returned by \code{\link{setup.autogating}}.
#'
#' @return List: \code{signal} (scatter and fluorescence) and \code{time}
#'   (\code{NULL} without a Time channel).
#'
#' @keywords internal
qc.time.channels <- function( fcs.setup ) {
    time <- fcs.setup$fcs.panel$antigen[ fcs.setup$fcs.panel.time.idx ][ 1L ]
    list( signal = c( fcs.setup$fcs.marker.scatter, fcs.setup$fcs.marker.lineage, fcs.setup$fcs.marker.activation ),
          time = if ( is.na( time ) ) NULL else time )
}
