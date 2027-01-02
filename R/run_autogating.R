# run_autogating.R
#
# Applies a trained gating model to every sample and writes the population
# counts, the marker medians of each population and the gating status of
# each gate as CSV files.  Each sample is read, gated and summarised on its
# own, so only one sample's events are in memory at a time (per worker).


#' Apply a gating model to every sample
#'
#' @title Run Gating on Every Sample
#'
#' @description
#' Applies the model returned by \code{\link{define.gates}} (or read with
#' \code{\link{read.agmodel}}) to each sample on its own, every event of it
#' read from its FCS file (\code{\link{read.sample.events}}), as Honeychrome
#' Automated Gating does: each gate uses its application mode from
#' \code{model$application} ("fixed" applies the stored boundary,
#' "recalculate" calculates it on the sample and flags a move larger than
#' the drift limit).  Stored boundaries are first converted to the data's
#' axis transforms (\code{\link{remap.model}}).  With
#' \code{ap$worker.n > 1}, samples are gated in parallel through
#' \code{\link[AutoSpectral]{create.parallel.lapply}}.
#'
#' With a list of models named by batch (\code{\link{define.gates.by.batch}}),
#' each sample is gated with the model of its batch.
#'
#' Controls (\code{control} column of the experiment file) are not in the
#' tables; the gates are checked with them (\code{\link{check.controls}}).  The
#' combinations of markers chosen with \code{\link{add.combinations}} are counted
#' in every sample.
#'
#' With \code{ap$time.qc}, the events acquired while the flow was disturbed
#' are removed from each sample first (\code{\link{qc.time}}), so the root
#' count and every frequency are of the events kept.
#'
#' With \code{ap$figure.samples}, each gate is drawn on each sample in
#' \code{ap$figure.dir/<sample>} (\code{\link{write.gate.figures}}).
#'
#' Three CSV files are written to \code{ap$statistics.dir}:
#' \describe{
#'   \item{\code{ap$population.statistics.filename}}{One row per sample and
#'     population (see \code{\link{population.table}}), with a
#'     \code{sample} column.}
#'   \item{\code{ap$median.statistics.filename}}{Median of each lineage and
#'     activation channel in each population: \code{median} on the display
#'     scale and \code{median.raw} in raw units.}
#'   \item{\code{ap$status.filename}}{Per sample and gate: source of the
#'     boundary, drift, flag and message.}
#' }
#' With \code{ap$time.qc}, the time QC summary of each sample is written to
#' \code{ap$time.qc.filename} as well, the check of the controls to
#' \code{ap$control.filename} and the marker combinations to
#' \code{ap$combination.filename}.
#'
#' With \code{ap$display.events} above 0, that many events of each sample are
#' kept in \code{ap$statistics.dir/display_events}, so that populations can be
#' drawn after the run (\code{\link{population.figure}}).
#'
#' With \code{ap$discovery}, the basic lineages without gated subsets and the cells
#' in no named population are explored after the gating, and the groups of cells
#' found are written to \code{ap$discovery.filename}
#' (\code{\link{discover.populations}}).  This is exploratory and off by default.
#'
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @param model Gating model with trained boundaries, or a list of them named
#'   by batch.
#' @param ap Autogating parameter object returned by
#'   \code{\link{get.autogating.param}}.
#' @param keep.results Return the gating result of each sample, with the
#'   events of every population.  Default \code{FALSE}: these grow with the
#'   number of events and are not needed for the statistics.
#'
#' @return A named list:
#'   \describe{
#'     \item{\code{results}}{With \code{keep.results}, the gating result of
#'       each sample (see \code{\link{run.gating}}); row indices refer to the
#'       rows of \code{read.sample.events(fcs.setup, sample)} kept by time
#'       QC.  Otherwise \code{NULL}.}
#'     \item{\code{time.qc}}{With \code{ap$time.qc}, the time QC summary of
#'       each sample (\code{\link{qc.time}}); otherwise \code{NULL}.}
#'     \item{\code{population.table}, \code{medians}, \code{status}}{The
#'       tables written to disk.}
#'     \item{\code{model}}{The model as applied (boundaries in the data's
#'       transforms); with one per batch, that of the first batch.}
#'     \item{\code{models}, \code{batch}}{With one model per batch, the models
#'       as applied and the batch of each sample; otherwise \code{NULL}.}
#'     \item{\code{controls}}{Result of \code{\link{check.controls}}, or
#'       \code{NULL} without controls.}
#'     \item{\code{combinations}}{Counts of the marker combinations
#'       (\code{\link{combination.table}}), or \code{NULL} when none were
#'       chosen.}
#'     \item{\code{discovery}}{With \code{ap$discovery}, the result of
#'       \code{\link{discover.populations}}; otherwise \code{NULL}.}
#'     \item{\code{display}}{Where the display events are and how they are
#'       drawn: dir, files (named by sample), axes and param; \code{NULL}
#'       when none are kept.}
#'   }
#'
#' @seealso \code{\link{setup.autogating}}, \code{\link{read.sample.events}},
#'   \code{\link{define.gates}},
#'   \code{\link{run.gating}}, \code{\link{population.table}},
#'   \code{\link{population.medians}}
#'
#' @importFrom AutoSpectral create.parallel.lapply
#'
#' @export
run.autogating <- function( fcs.setup, model, ap, keep.results = FALSE ) {

    transforms <- fcs.setup$ap$transform.params
    transforms <- transforms[ lengths( transforms ) > 0L ]
    samples <- stained.samples( fcs.setup )
    per.batch <- is.batch.models( model )
    assigned <- sample.models( model, fcs.setup, samples )
    models <- lapply( assigned$models, function( m ) {
        remapped <- remap.model( m, transforms )
        for ( msg in remapped$messages )
            message( msg )
        missing <- missing.gate.channels( remapped$model$gate.definitions, fcs.setup$fcs.marker )
        if ( length( missing ) )
            stop( sprintf( "Gate channels not in the data: %s", paste( missing, collapse = ", " ) ) )
        remapped$model
    } )

    marker.channels <- c( fcs.setup$fcs.marker.lineage, fcs.setup$fcs.marker.activation )
    inverse <- fcs.setup$ap$transform.inv
    figures <- isTRUE( ap$figure.samples )
    qc.on <- isTRUE( ap$time.qc )
    figure.dir <- ap$figure.dir %||% "figures"
    display.n <- as.integer( ap$display.events %||% 0L )
    display <- NULL
    if ( isTRUE( display.n > 0L ) ) {
        display.dir <- file.path( ap$statistics.dir, display.events.folder )
        dir.create( display.dir, recursive = TRUE, showWarnings = FALSE )
        display <- list( dir = normalizePath( ap$statistics.dir ),
                         files = stats::setNames( sprintf( "sample_%04d.rds", seq_along( samples ) ), samples ),
                         axes = figure.axes( fcs.setup, ap ),
                         param = ap[ intersect( display.param, names( ap ) ) ] )
        display.chans <- unique( unlist( lapply( models, function( m ) display.channels( m$gate.definitions, m$trained.boundaries ) ) ) )
    }

    discovery <- NULL
    if ( isTRUE( ap$discovery ) ) {
        explored.groups <- experiment.groups( ap )
        starts <- discovery.starts( models[[ 1L ]], marker.channels, fcs.setup$fcs.panel, ap$discovery.start )
        viability <- viability.channels( marker.channels, fcs.setup$fcs.panel )
        dir.create( file.path( ap$statistics.dir, discovery.folder ), recursive = TRUE, showWarnings = FALSE )
        discovery <- list( dir = normalizePath( ap$statistics.dir ), recorded = starts, viability = viability,
                           files = stats::setNames( sprintf( "sample_%04d.rds", seq_along( samples ) ), samples ),
                           batch = if ( per.batch ) stats::setNames( names( models )[ assigned$of.sample ], samples ) )
    }


    # ==========================================================================
    # 1. Gate each sample
    # ==========================================================================

    tissue <- sample.tissue( fcs.setup )
    gate.sample <- function( s ) {
        message( sprintf( "Gating %s (%d of %d)", s, match( s, samples ), length( samples ) ) )
        m <- models[[ assigned$of.sample[[ s ]] ]]
        gate.defs <- m$gate.definitions
        app <- m$application
        read <- clean.sample.events( fcs.setup, s, ap )
        d <- read$data
        res <- run.gating( gate.defs, d, reference = m$trained.boundaries,
                           modes = app$mode.per.gate, default.mode = app$default.mode,
                           drift.limit = app$drift.limit, drift.action = app$drift.action,
                           transforms = transforms, tissue = tissue[[ s ]], tail.fraction = app$tail.fraction,
                           corrections = m$boundary.corrections )
        pt <- population.table( gate.defs, res, nrow( d ) )
        if ( nrow( pt ) )
            pt <- cbind( sample = s, pt, stringsAsFactors = FALSE )
        med <- population.medians( gate.defs, res, d, marker.channels )
        if ( nrow( med ) ) {
            med$median.raw <- mapply( function( ch, v ) inverse[[ ch ]]( v ),
                                      med$channel, med$median, USE.NAMES = FALSE )
            med <- cbind( sample = s, med, stringsAsFactors = FALSE )
        }
        st <- do.call( rbind, lapply( names( res$status ), function( g ) {
            x <- res$status[[ g ]]
            data.frame( sample = s, gate = g, source = x$source, drift = x$drift,
                        flag = x$flag, message = x$message, stringsAsFactors = FALSE )
        } ) )
        if ( figures )
            write.gate.figures( gate.defs, res, d, fcs.setup, ap,
                                file.path( figure.dir, gsub( "[^A-Za-z0-9._+-]+", "_", s ) ), title = s )
        if ( !is.null( display ) )
            saveRDS( display.record( gate.defs, res, d, display.chans, display.n, ap$seed %||% 0L ),
                     file.path( display.dir, display$files[[ s ]] ) )
        if ( length( discovery$recorded ) )
            saveRDS( discovery.record( discovery$recorded, gate.defs, res, d, discovery$viability, ap$seed %||% 0L ),
                     file.path( discovery$dir, discovery.folder, discovery$files[[ s ]] ), compress = "gzip" )
        list( result = if ( keep.results ) res, populations = pt, medians = med, status = st,
              time.qc = read$time.qc, combinations = combination.table( m, res, s ) )
    }

    worker.n <- as.integer( ap$worker.n %||% 1L )
    if ( worker.n > 1L ) {
        par <- create.parallel.lapply( list( worker.process.n = worker.n, bird.seed = ap$seed ),
                                       exports = character( 0 ), parallel = TRUE,
                                       threads = worker.n, export.env = environment(),
                                       allow.mclapply.mac = TRUE )
        if ( !is.null( par$cleanup ) )
            on.exit( par$cleanup(), add = TRUE )
        out <- par$lapply( samples, gate.sample )
    } else {
        out <- lapply( samples, gate.sample )
    }
    failed <- vapply( out, function( o ) inherits( o, "try-error" ) || !is.list( o ), logical( 1 ) )
    if ( any( failed ) )
        stop( sprintf( "Gating failed for sample(s): %s", paste( samples[ failed ], collapse = ", " ) ) )
    names( out ) <- samples


    # ==========================================================================
    # 2. Tables and files
    # ==========================================================================

    stack <- function( key ) {
        tbl <- do.call( rbind, lapply( out, `[[`, key ) )
        if ( is.null( tbl ) ) return( data.frame() )
        rownames( tbl ) <- NULL
        tbl
    }
    population.tbl <- stack( "populations" )
    medians        <- stack( "medians" )
    status         <- stack( "status" )
    time.qc.tbl    <- if ( qc.on ) stack( "time.qc" )
    combinations   <- stack( "combinations" )

    flagged <- if ( nrow( status ) ) status[ !is.na( status$flag ), , drop = FALSE ] else status
    if ( nrow( flagged ) )
        message( sprintf( "%d gate result(s) flagged (%s); see %s.", nrow( flagged ),
                          paste( sprintf( "%s %d", names( table( flagged$flag ) ),
                                          as.integer( table( flagged$flag ) ) ), collapse = ", " ),
                          ap$status.filename ) )

    dir.create( ap$statistics.dir, recursive = TRUE, showWarnings = FALSE )
    utils::write.csv( population.tbl, file.path( ap$statistics.dir, ap$population.statistics.filename ),
                      row.names = FALSE )
    utils::write.csv( medians, file.path( ap$statistics.dir, ap$median.statistics.filename ),
                      row.names = FALSE )
    utils::write.csv( status, file.path( ap$statistics.dir, ap$status.filename ),
                      row.names = FALSE )
    if ( qc.on ) {
        utils::write.csv( time.qc.tbl, file.path( ap$statistics.dir, ap$time.qc.filename ),
                          row.names = FALSE )
        message( sprintf( "Time QC removed %.1f%% of all events; %d sample(s) flagged; see %s.",
                          100 * sum( time.qc.tbl$n.removed ) / sum( time.qc.tbl$n.events ),
                          sum( !is.na( time.qc.tbl$flag ) ), ap$time.qc.filename ) )
        to.review <- sum( time.qc.tbl$second.cut %in% "proposed" )
        if ( to.review )
            message( sprintf( "In %d sample(s) the signal still shifts after time QC; see review.time.qc().", to.review ) )
    }
    if ( nrow( combinations ) )
        utils::write.csv( combinations, file.path( ap$statistics.dir, ap$combination.filename %||% "marker_combinations.csv" ),
                          row.names = FALSE )
    message( sprintf( "Statistics written to %s.", ap$statistics.dir ) )
    if ( figures )
        message( sprintf( "Gate figures of each sample written to %s.", figure.dir ) )

    if ( !is.null( discovery ) )
        discovery <- record.discovery( discovery, ap, explored.groups )

    controls <- if ( length( fcs.setup$fcs.sample.control ) )
        check.controls( fcs.setup, if ( per.batch ) models else models[[ 1L ]], ap )

    list(
        results          = if ( keep.results ) lapply( out, `[[`, "result" ),
        population.table = population.tbl,
        medians          = medians,
        status           = status,
        time.qc          = time.qc.tbl,
        model            = models[[ 1L ]],
        models           = if ( per.batch ) models,
        batch            = if ( per.batch ) stats::setNames( names( models )[ assigned$of.sample ], samples ),
        controls         = controls,
        combinations     = if ( nrow( combinations ) ) combinations,
        discovery        = discovery,
        display          = display
    )
}
