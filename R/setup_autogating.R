# setup_autogating.R
#
# Reads the experiment inputs and the events of the training samples, and
# returns them with the sample metadata structures needed by the rest of the
# pipeline.  The other samples are read one at a time when they are gated
# (read.sample.events), so memory does not grow with the number of samples.


#' Read, compensate, and transform FCS data for an experiment
#'
#' @title Set Up FCS Data for Autogating
#'
#' @description
#' Orchestrates the input stage of the AutoGating pipeline:
#' \enumerate{
#'   \item Reads and validates the experiment manifest CSV.
#'   \item Reads and validates the panel CSV; drops the \code{AutoF}
#'     autofluorescence channel if present.
#'   \item Builds the Gating-ML transforms for every panel channel via
#'     \code{\link{read.transformation}} (logicle for fluorescence, linear
#'     for scatter, identity for time).
#'   \item Reads each training sample with \code{\link{read.sample.events}},
#'     removes disturbances in the flow with \code{\link{qc.time}} when
#'     \code{ap$time.qc} is on, and keeps at most
#'     \code{ap$events.per.sample} of its events (all of a smaller sample;
#'     seed \code{ap$seed}).  The training samples are
#'     those marked \code{gate.calculation} in the manifest, or every
#'     sample when none is marked.  Controls are never training samples.
#'   \item Stacks these events into one matrix, with a factor giving each
#'     event's sample.
#' }
#'
#' Only the training events are held in memory.  \code{\link{run.autogating}}
#' reads every sample in full, one at a time, when it gates it.
#'
#' A sample with an entry in the optional \code{control} column of the manifest
#' is a control: a sample stained without one antibody (fluorescence minus one,
#' FMO), or not stimulated.  The entry names the markers it is negative for,
#' separated by ";", such as \code{CD39} or \code{IFNg;IL-2;TNF}.  Controls are
#' left out of the training and the results, and the gates are checked with them
#' (\code{\link{check.controls}}).  To compare unstimulated with stimulated
#' samples, leave the column empty and give them a group instead.
#'
#' Compensation follows the FCS \code{$SPILLOVER} convention: the CSV holds the spillover
#' matrix (rows = fluorochromes, columns = detectors, diagonal 1), and the
#' compensated values are \eqn{X S^{-1}} on the lineage and activation
#' channels.
#'
#' The function returns a named list (\code{fcs.setup}) that bundles the
#' expression matrix with all derived metadata vectors and panel indices
#' required by \code{\link{define.gates}} and \code{\link{run.autogating}}.
#' Transforms are also written back into \code{ap} (via the \code{ap}
#' argument, passed by reference using \code{<<-} would be inappropriate;
#' instead the caller should update \code{ap} from
#' \code{fcs.setup$ap}).
#'
#' @param ap Autogating parameter object returned by
#'   \code{\link{get.autogating.param}}.  Must contain valid values for
#'   \code{ap$experiment.filename}, \code{ap$panel.filename},
#'   \code{ap$data.dir}, \code{ap$compensation.filename}
#'   and \code{ap$transformation.filename}.
#'
#' @return A named list with the following elements:
#'   \describe{
#'     \item{\code{fcs.expr.data}}{Numeric matrix, training events x all
#'       markers, on the display scale, without row names.  Column order
#'       matches \code{fcs.marker} (scatter, time, lineage, activation).
#'       Events are in sample order, then file order.}
#'     \item{\code{fcs.sample}}{Character vector of unique sample identifiers
#'       (one per FCS file), in manifest order.}
#'     \item{\code{fcs.sample.n}}{Integer.  Total number of samples.}
#'     \item{\code{fcs.sample.filename}}{Character vector of FCS filenames
#'       (relative to \code{ap$data.dir}), in manifest order.}
#'     \item{\code{fcs.sample.gate.calc}}{Character vector of sample names
#'       for which \code{gate.calculation == TRUE} in the manifest.}
#'     \item{\code{fcs.sample.control}}{List named by control, the channels
#'       of the markers each is negative for; empty without controls.}
#'     \item{\code{fcs.sample.donor}, \code{fcs.sample.batch}}{Character
#'       vectors named by sample, from the optional \code{donor} and
#'       \code{batch} columns of the manifest.  A sample without a donor is
#'       its own donor; \code{fcs.sample.batch} is \code{NULL} without a
#'       \code{batch} column.}
#'     \item{\code{fcs.event.n}}{Integer.  Number of events in
#'       \code{fcs.expr.data}.}
#'     \item{\code{fcs.event.sample}}{Factor.  Per-event sample membership
#'       (one entry per row of \code{fcs.expr.data}), levels in manifest
#'       order (every sample).}
#'     \item{\code{fcs.sample.event.n}}{Integer vector named by sample.
#'       Events in the FCS file of each training sample; \code{NA} for the
#'       samples not read.}
#'     \item{\code{fcs.panel}}{data.frame.  Validated panel table (columns
#'       \code{dye}, \code{antigen}, \code{type}) with \code{type} as a factor
#'       and \code{AutoF} rows removed.}
#'     \item{\code{fcs.panel.scatter.idx}}{Integer vector.  Row indices of
#'       scatter channels in \code{fcs.panel}.}
#'     \item{\code{fcs.panel.lineage.idx}}{Integer vector.  Row indices of
#'       lineage channels.}
#'     \item{\code{fcs.panel.activation.idx}}{Integer vector.  Row indices of
#'       activation channels.}
#'     \item{\code{fcs.panel.time.idx}}{Integer vector.  Row indices of the
#'       time channel (raw values, not rescaled).}
#'     \item{\code{fcs.marker}}{Character vector.  All antigen names in
#'       pipeline column order (scatter, time, lineage, activation).}
#'     \item{\code{fcs.channel.map}}{Named character vector, channel to the
#'       markers it carries, those of a channel with several joined by "_"
#'       whichever \code{ap$stacked.separator} the panel uses
#'       (\code{\link{stacked.markers}}).  Give it to
#'       \code{\link{plan.populations}}, \code{\link{build.gating.model}} and
#'       the other functions that work from marker names.}
#'     \item{\code{fcs.marker.scatter}}{Character vector.  Scatter antigen
#'       names.}
#'     \item{\code{fcs.marker.lineage}}{Character vector.  Lineage antigen
#'       names.}
#'     \item{\code{fcs.marker.activation}}{Character vector.  Activation
#'       antigen names.}
#'     \item{\code{fcs.marker.label.figure}}{Named character vector.  Display
#'       labels for axis titles (format: \code{"<dye> - <antigen>"} for
#'       fluorescence channels), named by antigen.}
#'     \item{\code{fcs.marker.label.table}}{Named character vector.  Antigen
#'       names as column labels for statistics tables, named by antigen.}
#'     \item{\code{fcs.compensation}}{Spillover matrix applied to the
#'       events (\code{\link{read.compensation.csv}}), or \code{NULL}.}
#'     \item{\code{fcs.time.qc}}{With \code{ap$time.qc}, the time QC
#'       summary of each training sample (\code{\link{qc.time}}, with a
#'       \code{sample} column); otherwise \code{NULL}.}
#'     \item{\code{ap}}{The input \code{ap} list, augmented with
#'       \code{ap$transform} and \code{ap$transform.inv} (forward and
#'       inverse transform functions keyed by antigen name) and
#'       \code{ap$transform.params} (the transform parameters, keyed by
#'       antigen).}
#'   }
#'
#' @seealso \code{\link{get.autogating.param}}, \code{\link{define.gates}},
#'   \code{\link{run.autogating}}, \code{\link{read.sample.events}},
#'   \code{\link{read.transformation}}, \code{\link{read.compensation.csv}}
#'
#' @export
setup.autogating <- function( ap ) {

    # ==========================================================================
    # 1. Read and validate experiment manifest
    # ==========================================================================

    fcs.experiment <- utils::read.csv( ap$experiment.filename,
                                       stringsAsFactors = FALSE )

    stopifnot( anyDuplicated( fcs.experiment$filename ) == 0 )
    stopifnot( anyDuplicated( fcs.experiment$sample )   == 0 )

    # gate.calculation: treat missing / empty as FALSE (apply but do not
    # re-calculate boundaries for unlabelled samples)
    fcs.experiment$gate.calculation[
        is.na( fcs.experiment$gate.calculation ) |
        fcs.experiment$gate.calculation == "" ] <- FALSE
    fcs.experiment$gate.calculation <-
        as.logical( fcs.experiment$gate.calculation )

    fcs.sample           <- fcs.experiment$sample
    fcs.sample.n         <- length( fcs.sample )
    fcs.sample.filename  <- fcs.experiment$filename
    fcs.sample.gate.calc <- fcs.sample[ fcs.experiment$gate.calculation ]

    by.sample <- function( col ) stats::setNames( trimws( as.character( fcs.experiment[[ col ]] ) ), fcs.sample )
    fcs.sample.donor <- stats::setNames( as.character( fcs.sample ), fcs.sample )
    if ( "donor" %in% names( fcs.experiment ) ) {
        donor <- by.sample( "donor" )
        given <- !is.na( donor ) & donor != ""
        fcs.sample.donor[ given ] <- donor[ given ]
    }
    fcs.sample.batch <- if ( "batch" %in% names( fcs.experiment ) ) by.sample( "batch" )

    control <- if ( "control" %in% names( fcs.experiment ) ) by.sample( "control" ) else character( 0 )
    control <- control[ !is.na( control ) & nzchar( control ) ]
    fcs.sample.gate.calc <- setdiff( fcs.sample.gate.calc, names( control ) )
    if ( length( control ) == fcs.sample.n )
        stop( "Every sample is marked as a control.", call. = FALSE )

    message( sprintf( "%d samples total, %d used for gate calculation.",
                      fcs.sample.n, length( fcs.sample.gate.calc ) ) )
    if ( length( control ) )
        message( sprintf( "%d control(s), left out of the training and the results: %s.", length( control ),
                          paste( sprintf( "%s (%s)", names( control ), control ), collapse = ", " ) ) )


    # ==========================================================================
    # 2. Read and validate panel
    # ==========================================================================

    fcs.panel <- utils::read.csv( ap$panel.filename, stringsAsFactors = FALSE )

    # Remove the spectral autofluorescence channel - it is not gated
    fcs.panel <- fcs.panel[ fcs.panel$antigen != "AutoF", ]

    fcs.panel$type <- factor( fcs.panel$type,
        levels = c( "scatter", "time", "lineage", "activation" ) )

    fcs.panel.scatter.idx    <- which( fcs.panel$type == "scatter" )
    fcs.panel.time.idx       <- which( fcs.panel$type == "time" )
    fcs.panel.lineage.idx    <- which( fcs.panel$type == "lineage" )
    fcs.panel.activation.idx <- which( fcs.panel$type == "activation" )

    # Every panel row must belong to exactly one type
    stopifnot(
        sort( c( fcs.panel.scatter.idx, fcs.panel.time.idx,
                 fcs.panel.lineage.idx, fcs.panel.activation.idx ) ) ==
        seq_len( nrow( fcs.panel ) )
    )

    fcs.marker.scatter    <- fcs.panel$antigen[ fcs.panel.scatter.idx ]
    fcs.marker.time       <- fcs.panel$antigen[ fcs.panel.time.idx ]
    fcs.marker.lineage    <- fcs.panel$antigen[ fcs.panel.lineage.idx ]
    fcs.marker.activation <- fcs.panel$antigen[ fcs.panel.activation.idx ]

    # Pipeline column order: scatter, time, lineage, activation
    fcs.marker <- c( fcs.marker.scatter, fcs.marker.time,
                     fcs.marker.lineage, fcs.marker.activation )

    # The markers of each channel, for the functions that work from their names
    fcs.channel.map <- panel.channel.map( fcs.marker, fcs.panel, ap$stacked.separator %||% ag.stacked.separator )
    stacked <- several.markers( fcs.channel.map, fcs.panel )
    if ( length( stacked ) )
        message( sprintf( "Channels with several markers: %s.", paste( stacked, collapse = ", " ) ) )

    signal <- fcs.panel$type %in% c( "lineage", "activation" )
    fcs.sample.control <- lapply( control, control.channels,
                                  channel.map = fcs.channel.map[ names( fcs.channel.map ) %in% fcs.panel$antigen[ signal ] ],
                                  dye = stats::setNames( fcs.panel$dye, fcs.panel$antigen ) )

    # Figure axis labels: fluorescence channels prefixed with dye name
    fcs.marker.label <- c(
        fcs.marker.scatter,
        fcs.marker.time,
        paste0( fcs.panel$dye[ fcs.panel.lineage.idx ],
                " - ", fcs.marker.lineage ),
        paste0( fcs.panel$dye[ fcs.panel.activation.idx ],
                " - ", fcs.marker.activation )
    )

    fcs.marker.label.figure          <- fcs.marker.label
    names( fcs.marker.label.figure ) <- fcs.marker

    fcs.marker.label.table          <- fcs.marker
    names( fcs.marker.label.table ) <- fcs.marker


    # ==========================================================================
    # 3. Build transformations; read compensation matrix
    # ==========================================================================

    fcs.compensation <- NULL
    if ( !is.null( ap$compensation.filename ) ) {
        fcs.compensation <- read.compensation.csv(
            ap$compensation.filename, fcs.panel,
            fcs.panel.lineage.idx, fcs.panel.activation.idx )
    }

    fcs.transform.all <- read.transformation(
        ap$transformation.filename, fcs.panel,
        fcs.panel.scatter.idx, fcs.panel.lineage.idx,
        fcs.panel.activation.idx, ap, fcs.panel.time.idx )

    # Attach transforms to ap so downstream functions can convert between
    # raw and display values
    ap$transform        <- fcs.transform.all[[ 1 ]]
    ap$transform.inv    <- fcs.transform.all[[ 2 ]]
    ap$transform.params <- fcs.transform.all[[ 3 ]]


    fcs.setup <- list(
        fcs.sample               = fcs.sample,
        fcs.sample.n             = fcs.sample.n,
        fcs.sample.filename      = fcs.sample.filename,
        fcs.sample.gate.calc     = fcs.sample.gate.calc,
        fcs.sample.control       = fcs.sample.control,
        fcs.sample.donor         = fcs.sample.donor,
        fcs.sample.batch         = fcs.sample.batch,
        fcs.panel                = fcs.panel,
        fcs.panel.scatter.idx    = fcs.panel.scatter.idx,
        fcs.panel.lineage.idx    = fcs.panel.lineage.idx,
        fcs.panel.activation.idx = fcs.panel.activation.idx,
        fcs.panel.time.idx       = fcs.panel.time.idx,
        fcs.marker               = fcs.marker,
        fcs.channel.map          = fcs.channel.map,
        fcs.marker.scatter       = fcs.marker.scatter,
        fcs.marker.lineage       = fcs.marker.lineage,
        fcs.marker.activation    = fcs.marker.activation,
        fcs.marker.label.figure  = fcs.marker.label.figure,
        fcs.marker.label.table   = fcs.marker.label.table,
        fcs.compensation         = fcs.compensation,
        ap                       = ap
    )


    # ==========================================================================
    # 4. Read the training samples, at most events.per.sample events each
    # ==========================================================================

    training <- training.samples( fcs.setup )
    events.per.sample <- as.integer( ap$events.per.sample %||% 50000L )
    qc.channels <- c( fcs.marker.scatter, fcs.marker.lineage, fcs.marker.activation )
    qc.time.channel <- if ( length( fcs.marker.time ) ) fcs.marker.time[ 1L ] else NULL

    read.training <- function() lapply( training, function( s ) {
        ed <- read.sample.events( fcs.setup, s )
        n <- nrow( ed )
        qc <- NULL
        if ( isTRUE( ap$time.qc ) ) {
            q <- qc.time( ed, qc.channels, qc.time.channel, ap$time.qc.param,
                          second.cut = s %in% ap$time.qc.second.cut )
            ed <- ed[ q$keep, , drop = FALSE ]
            qc <- cbind( sample = s, q$summary, stringsAsFactors = FALSE )
        }
        m <- nrow( ed )
        if ( events.per.sample > 0L && m > events.per.sample )
            ed <- ed[ sort( sample.int( m, events.per.sample ) ), , drop = FALSE ]
        list( data = ed, n = n, qc = qc )
    } )
    fcs.read <- seeded.call( ap$seed, read.training )


    # ==========================================================================
    # 5. Stack the training events
    # ==========================================================================

    fcs.expr.data <- do.call( rbind, lapply( fcs.read, `[[`, "data" ) )
    dimnames( fcs.expr.data ) <- list( NULL, fcs.marker )
    fcs.read.n <- vapply( fcs.read, function( r ) nrow( r$data ), integer( 1L ) )

    fcs.sample.event.n <- stats::setNames( rep( NA_integer_, fcs.sample.n ), fcs.sample )
    fcs.sample.event.n[ training ] <- vapply( fcs.read, function( r ) as.integer( r$n ), integer( 1L ) )
    fcs.time.qc <- do.call( rbind, lapply( fcs.read, `[[`, "qc" ) )
    rm( fcs.read )

    fcs.setup$fcs.expr.data      <- fcs.expr.data
    fcs.setup$fcs.event.n        <- nrow( fcs.expr.data )
    fcs.setup$fcs.event.sample   <- factor( rep( training, times = fcs.read.n ), levels = fcs.sample )
    fcs.setup$fcs.sample.event.n <- fcs.sample.event.n
    fcs.setup$fcs.time.qc        <- fcs.time.qc

    if ( !is.null( fcs.time.qc ) )
        message( sprintf( "Time QC removed %.1f%% of the events of the training samples (%d sample(s) flagged).",
                          100 * sum( fcs.time.qc$n.removed ) / sum( fcs.time.qc$n.events ),
                          sum( !is.na( fcs.time.qc$flag ) ) ) )

    message( sprintf( "%d events read from %d training sample(s); the other samples are read when gated.",
                      fcs.setup$fcs.event.n, length( training ) ) )

    fcs.setup
}


#' Read the events of one sample
#'
#' @title Read Sample Events
#'
#' @description
#' Reads one sample's FCS file with \code{\link[AutoSpectral]{readFCS}},
#' keeping only the panel channels (raw values, no truncation at
#' \code{$PnR}), applies the compensation of the setup if there is one, then
#' transforms every channel onto the display scale with the setup's current
#' transforms (\code{fcs.setup$ap$transform}).
#'
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @param sample Sample name.
#'
#' @return Numeric matrix, every event of the sample x \code{fcs.marker},
#'   on the display scale, without row names.
#'
#' @seealso \code{\link{setup.autogating}}, \code{\link{run.autogating}}
#'
#' @importFrom AutoSpectral readFCS
#'
#' @export
read.sample.events <- function( fcs.setup, sample ) {
    i <- match( sample, fcs.setup$fcs.sample )
    if ( is.na( i ) )
        stop( sprintf( "No sample '%s' in the experiment.", sample ) )
    panel <- fcs.setup$fcs.panel
    ap <- fcs.setup$ap

    ed <- readFCS( file.path( ap$data.dir, fcs.setup$fcs.sample.filename[ i ] ),
                   columns = panel$dye )
    colnames( ed ) <- panel$antigen

    comp <- fcs.setup$fcs.compensation
    if ( !is.null( comp ) ) {
        comp.cols <- colnames( comp )
        ed[ , comp.cols ] <- ed[ , comp.cols, drop = FALSE ] %*% solve( comp )
    }

    for ( ant in panel$antigen )
        ed[ , ant ] <- ap$transform[[ ant ]]( ed[ , ant ] )

    ed <- ed[ , fcs.setup$fcs.marker, drop = FALSE ]
    dimnames( ed ) <- list( NULL, fcs.setup$fcs.marker )
    ed
}
