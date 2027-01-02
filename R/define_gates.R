# define_gates.R
#
# Builds the gating model of an experiment: gate definitions from a
# Honeychrome .agmodel file or from the earlier R gate files (converted by
# convert.gate.definitions), with boundaries trained on an equal-sized
# subsample of each training sample, as Honeychrome's Gating Model Builder
# does.


#' Pooled training events
#'
#' @title Training Events
#'
#' @description
#' Draws at most \code{events.per.sample} events from each training sample
#' (all of a smaller sample), so that every sample weighs the same in the
#' pooled data.  The caller's random stream is restored afterwards.
#'
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @param samples Training sample names.
#' @param events.per.sample Events per sample; 0 keeps all.
#' @param seed Seed of the subsample.
#'
#' @return List with \code{rows} (row indices of
#'   \code{fcs.setup$fcs.expr.data}) and \code{per.sample} (per sample:
#'   \code{n_events_used}, \code{n_events_file}, the events in the FCS
#'   file when \code{fcs.setup$fcs.sample.event.n} records them, and
#'   \code{n_events_kept}, those left after time QC).
#'
#' @keywords internal
training.events <- function( fcs.setup, samples, events.per.sample, seed ) {
    rows.by.sample <- split( seq_len( fcs.setup$fcs.event.n ), fcs.setup$fcs.event.sample )
    draw <- function() {
        rows <- list()
        per.sample <- list()
        for ( s in samples ) {
            r <- rows.by.sample[[ s ]]
            n <- length( r )
            if ( events.per.sample > 0L && n > events.per.sample )
                r <- sort( r[ sample.int( n, events.per.sample ) ] )
            total <- fcs.setup$fcs.sample.event.n[ s ]
            total <- if ( length( total ) && !is.na( total ) ) as.integer( total ) else n
            qc <- fcs.setup$fcs.time.qc
            kept <- if ( !is.null( qc ) && s %in% qc$sample )
                total - as.integer( qc$n.removed[ match( s, qc$sample ) ] ) else total
            rows[[ s ]] <- r
            per.sample[[ s ]] <- list( n_events_used = length( r ), n_events_file = total,
                                       n_events_kept = kept )
        }
        list( rows = rows, per.sample = per.sample )
    }
    drawn <- seeded.call( seed, draw )
    rows <- drawn$rows
    per.sample <- drawn$per.sample
    list( rows = unlist( rows, use.names = FALSE ), per.sample = per.sample )
}


#' Gate channels missing from the data
#'
#' @title Missing Gate Channels
#'
#' @param gate.defs List of gate definitions.
#' @param channels Data column names.
#'
#' @return Character vector of the channels gates need that are not in
#'   \code{channels}.
#'
#' @keywords internal
missing.gate.channels <- function( gate.defs, channels ) {
    by.name <- gates.by.name( gate.defs )
    used <- unlist( lapply( gate.defs, function( g ) gate.channels( effective.gate.def( g, by.name ) ) ) )
    setdiff( unique( used ), channels )
}


#' Gating model from the files named in the parameters
#'
#' @title Model from Files
#'
#' @description
#' The \code{.agmodel} file \code{ap$model.filename}, else the R gate files
#' \code{ap$population.gates.filename} and \code{ap$activation.gates.filename}
#' converted by \code{\link{convert.gate.definitions}} (its messages are
#' shown).
#'
#' @param ap Autogating parameter object.
#' @param panel Panel \code{data.frame}, for the channel names of an
#'   \code{.agmodel}.
#'
#' @return Gating model; stops when neither is set.
#'
#' @keywords internal
model.from.files <- function( ap, panel ) {
    if ( !is.null( ap$model.filename ) )
        return( read.agmodel( ap$model.filename, panel ) )
    up <- convert.gate.definitions(
        load.gate.definitions( ap$population.gates.filename ),
        load.gate.definitions( ap$activation.gates.filename ) )
    for ( msg in up$messages )
        message( msg )
    if ( length( up$gate.definitions ) == 0L )
        stop( "No gate definitions: set ap$model.filename or ap$population.gates.filename." )
    new.agmodel( up$gate.definitions )
}


#' Fit a gating model to an experiment's data
#'
#' @title Prepare Model
#'
#' @description
#' Converts stored boundaries to the data's axis transforms
#' (\code{\link{remap.model}}), sets the model's transforms and channel map
#' to the data's, and gives every gate an application mode.  Stops when a
#' gate needs a channel the data do not have.
#'
#' @param model Gating model.
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#'
#' @return List with \code{model} and \code{messages}.
#'
#' @keywords internal
prepare.model <- function( model, fcs.setup ) {
    transforms <- fcs.setup$ap$transform.params
    transforms <- transforms[ lengths( transforms ) > 0L ]
    remapped <- remap.model( model, transforms )
    model <- remapped$model
    model$transforms <- transforms
    map <- as.list( fcs.setup$fcs.channel.map )
    for ( ch in names( transforms ) ) {
        markers <- map[[ ch ]] %||% ch
        if ( markers != ch || is.null( model$channel.map[[ ch ]] ) ) model$channel.map[[ ch ]] <- markers
    }
    gate.defs <- model$gate.definitions
    missing <- missing.gate.channels( gate.defs, colnames( fcs.setup$fcs.expr.data ) )
    if ( length( missing ) )
        stop( sprintf( "Gate channels not in the data: %s", paste( missing, collapse = ", " ) ) )
    gate.names <- vapply( gate.defs, function( g ) g$gate.name, character( 1 ) )
    for ( g in setdiff( gate.names, names( model$application$mode.per.gate ) ) )
        model$application$mode.per.gate[[ g ]] <- model$application$default.mode %||% "fixed"
    list( model = model, messages = remapped$messages )
}


#' Training samples and events of an experiment
#'
#' @title Training Set
#'
#' @description
#' The samples marked \code{gate.calculation} in the experiment file (every
#' sample that is not a control when none is marked) and \code{ap$events.per.sample} events drawn
#' from each (\code{\link{training.events}}, seed \code{ap$seed}): the
#' events \code{\link{define.gates}} trains on.  Pass \code{data} to
#' \code{\link{convert.imported.gates}} to convert imported gates on the
#' same events.
#'
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @param ap Autogating parameter object.
#'
#' @return List with samples, events.per.sample, seed, rows, per.sample,
#'   donor and sample (of each pooled event), data (the pooled events) and messages.
#'
#' @export
training.set <- function( fcs.setup, ap ) {
    messages <- character( 0 )
    samples <- training.samples( fcs.setup )
    if ( length( fcs.setup$fcs.sample.gate.calc ) == 0L )
        messages <- "No samples are marked for gate calculation; training on every sample."
    events.per.sample <- as.integer( ap$events.per.sample %||% 50000L )
    tr <- training.events( fcs.setup, samples, events.per.sample, ap$seed )
    list( samples = samples, events.per.sample = events.per.sample, seed = ap$seed,
          rows = tr$rows, per.sample = tr$per.sample,
          tissue = unname( sample.tissue( fcs.setup )[ as.character( fcs.setup$fcs.event.sample[ tr$rows ] ) ] ),
          sample = as.character( fcs.setup$fcs.event.sample[ tr$rows ] ),
          donor = unname( fcs.setup$fcs.sample.donor[ as.character( fcs.setup$fcs.event.sample[ tr$rows ] ) ] ),
          data = fcs.setup$fcs.expr.data[ tr$rows, , drop = FALSE ], messages = messages )
}


#' Store a training run in a model
#'
#' @title Record Training
#'
#' @param model Gating model.
#' @param result Gating result on the training events
#'   (\code{\link{train.boundaries}}).
#' @param ts Training set (\code{\link{training.set}}).
#'
#' @return The model with the trained boundaries and its training summary
#'   (samples, events per sample, seed, status of each gate).
#'
#' @keywords internal
record.training <- function( model, result, ts ) {
    before <- model$training.summary$gate_status
    # A gate applied with its stored boundary keeps what was recorded of it.
    recorded.axes <- function( name ) result$status[[ name ]]$tail.axes %||% before[[ name ]]$tail.axes
    model$trained.boundaries <- result$boundaries
    model$training.summary <- list(
        training_sample_names = as.list( ts$samples ),
        n_events_per_sample   = lapply( ts$per.sample, `[[`, "n_events_used" ),
        events_cap_per_sample = ts$events.per.sample,
        seed                  = ts$seed,
        n_events_pooled       = length( ts$rows ),
        per_sample            = ts$per.sample,
        gate_status           = lapply( stats::setNames( nm = names( result$status ) ), function( name ) {
            s <- result$status[[ name ]]
            on <- recorded.axes( name )
            c( list( source = s$source, drift = s$drift, flag = s$flag, message = s$message ),
               if ( !is.null( on ) ) list( tail.axes = as.list( on ) ),
               if ( !is.null( s$borrowed$population ) ) list( borrowed = s$borrowed ),
               if ( length( s$from.above ) ) list( from.above = as.list( s$from.above ) ) )
        } ),
        complete              = TRUE )
    model
}


#' Store the stability of the trained gates in a model
#'
#' @title Record Stability
#'
#' @param model Gating model after \code{\link{record.training}}.
#' @param ts Training set (\code{\link{training.set}}).
#' @param gates Names of the gates to report.
#' @param n.splits Largest number of splits of the donors; 0 for none.
#'
#' @return The model with \code{training.summary$stability} (one entry per
#'   row of \code{\link{gate.stability}}) and the flags of its unstable
#'   gates.
#'
#' @keywords internal
record.stability <- function( model, ts, gates, n.splits ) {
    if ( n.splits < 1L ) return( model )
    if ( length( unique( ts$donor ) ) < 2L ) {
        message( "Stability between donors not tested: the training samples come from one donor." )
        return( model )
    }
    tbl <- gate.stability( model, ts, n.splits = n.splits )
    shared <- lapply( attr( tbl, "gates" ), intersect, gates )
    kept <- which( lengths( shared ) > 0L )
    model$training.summary$stability <- lapply( kept, function( i )
        c( as.list( tbl[ i, ] ), list( gates = as.list( shared[[ i ]] ) ) ) )
    for ( i in kept[ !is.na( tbl$flag[ kept ] ) ] ) {
        f <- tbl[ i, ]
        text <- if ( f$flag == "unstable" )
            sprintf( "%s threshold depends on the training donors (%s; overlap between halves: median %.2f, lowest %.2f)",
                     f$channel, f$algorithm, f$overlap, f$overlap.worst )
        else sprintf( "%s could not be calculated on every half of the donors", f$channel )
        more <- length( shared[[ i ]] ) - 1L
        message( sprintf( "Gate '%s'%s: %s", shared[[ i ]][ 1L ],
                          if ( more ) sprintf( " and %d more", more ) else "", text ) )
        for ( name in shared[[ i ]] ) {
            st <- model$training.summary$gate_status[[ name ]]
            if ( is.null( st ) || !( st$flag %in% c( NA, "unstable" ) ) ) next
            st$message <- paste( c( if ( nzchar( st$message ) ) st$message, text ), collapse = "; " )
            st$flag <- "unstable"
            model$training.summary$gate_status[[ name ]] <- st
        }
    }
    model
}


#' Flag the gates with nearly all cells on one side of a threshold
#'
#' @title Flag One-Sided Gates
#'
#' @description
#' A threshold that misses its population can come to lie beyond all the
#' cells.  The calculation succeeds, and so does the stability test, because
#' every half of the donors gives the same mistake.  A calculated threshold
#' with less than \code{min.share} of the parent on one of its sides is
#' reported, and its gate flagged "one-sided" unless it has a flag already.
#' No threshold is changed.  The flag asks for a look at the figure: a marker
#' that is truly absent from the parent, or on all of it, gives it too.
#'
#' @param model Gating model after \code{\link{record.training}}.
#' @param result Gating result on the training events
#'   (\code{\link{train.boundaries}}).
#' @param data Event matrix of the training set.
#' @param gates Names of the gates to report.
#' @param min.share Smallest share of the parent expected on either side.
#' @param min.parent Fewest cells in the parent; smaller ones are not judged.
#'
#' @return The model.
#'
#' @keywords internal
flag.one.sided <- function( model, result, data, gates = names( result$boundaries ),
                            min.share = 0.001, min.parent = 1000L ) {
    by.name <- gates.by.name( model$gate.definitions )
    for ( name in intersect( gates, names( result$boundaries ) ) ) {
        parent <- result$parent.events[[ name ]]
        st <- model$training.summary$gate_status[[ name ]]
        if ( is.null( st ) || length( parent ) < min.parent ) next
        eff <- effective.gate.def( by.name[[ name ]], by.name )
        text <- unlist( lapply( setdiff( names( calculated.parts( eff ) ), "shape" ), function( axis ) {
            above <- sum( above.threshold( eff, result$boundaries[[ name ]], axis, data[ parent, , drop = FALSE ] ) )
            fewest <- min( above, length( parent ) - above )
            if ( fewest >= min.share * length( parent ) ) return( NULL )
            sprintf( "only %d of %d cells lie %s the %s threshold", fewest, length( parent ),
                     if ( above == fewest ) "above" else "below", axis.channel( eff, axis ) )
        } ) )
        if ( length( text ) == 0L ) next
        text <- paste( text, collapse = "; " )
        message( sprintf( "Gate '%s': %s. Check its figure.", name, text ) )
        st$message <- paste( c( if ( nzchar( st$message ) ) st$message, text ), collapse = "; " )
        if ( is.na( st$flag ) ) st$flag <- "one-sided"
        model$training.summary$gate_status[[ name ]] <- st
    }
    model
}


#' Flag the gates that depend on a flagged gate
#'
#' @title Flag Dependent Gates
#'
#' @description
#' A gate is only as good as the gates it takes its cells or its threshold
#' from.  Every gate without a flag of its own that lies below a gate flagged
#' "unstable" or "few events", or uses a threshold or reference population of
#' one, is flagged "upstream", with the name of the flagged gate.
#'
#' @param model Gating model after \code{\link{record.training}} and
#'   \code{\link{record.stability}}.
#'
#' @return The model.
#'
#' @keywords internal
flag.dependents <- function( model ) {
    status <- model$training.summary$gate_status
    by.name <- gates.by.name( model$gate.definitions )
    cause <- list()
    n <- 0L
    for ( g in ordered.gate.defs( model$gate.definitions ) ) {
        name <- g$gate.name
        st <- status[[ name ]]
        if ( is.null( st ) ) next
        if ( isTRUE( st$flag %in% c( "unstable", "few events" ) ) ) {
            cause[[ name ]] <- name
            next
        }
        # A replicated gate shares its origin's settings, not its threshold.
        eff <- effective.gate.def( g, by.name )
        eff$origin.gate <- NULL
        above <- unlist( cause[ intersect( gate.dependencies( eff ), names( cause ) ) ], use.names = FALSE )
        if ( length( above ) == 0L ) next
        cause[[ name ]] <- above[ 1L ]
        if ( !is.na( st$flag ) ) next
        text <- sprintf( "depends on gate '%s', flagged %s", above[ 1L ], status[[ above[ 1L ] ]]$flag )
        st$message <- paste( c( if ( nzchar( st$message ) ) st$message, text ), collapse = "; " )
        st$flag <- "upstream"
        status[[ name ]] <- st
        n <- n + 1L
    }
    if ( n ) message( sprintf( "%d gate(s) depend on a flagged gate and are flagged \"upstream\".", n ) )
    model$training.summary$gate_status <- status
    model
}


#' Build and train the gating model of an experiment
#'
#' @title Define and Train Gates
#'
#' @description
#' Builds the gating model (see \code{\link{read.agmodel}}) and trains its
#' boundaries:
#' \enumerate{
#'   \item The gate definitions come from \code{model}, else from the
#'     \code{.agmodel} file \code{ap$model.filename}, else from the R gate
#'     files \code{ap$population.gates.filename} and
#'     \code{ap$activation.gates.filename}, converted by
#'     \code{\link{convert.gate.definitions}}.
#'   \item Stored boundaries are converted to the data's axis transforms
#'     (\code{\link{remap.model}}).
#'   \item Gates without a stored boundary (every gate when
#'     \code{retrain = TRUE}) are calculated on the pooled training events:
#'     \code{ap$events.per.sample} events drawn from each sample marked
#'     \code{gate.calculation} in the experiment file (every sample when none
#'     is marked).  Gates with a stored boundary are applied as they are.
#' }
#' The model's transforms are set to the data's, and its training summary
#' records the samples and events used.  With \code{ap$stability.splits}
#' above 0 and at least two donors, the gates are also trained on halves of
#' the donors (\code{\link{gate.stability}}); gates that depend on the donors
#' keep their boundary, are named in a message and are flagged
#' \code{"unstable"} in the training summary, which stores the table as
#' \code{stability}.  Tail thresholds of populations with fewer than
#' \code{ap$borrow.below} events are calculated on the nearest larger
#' population above (\code{\link{borrow.thresholds}}).
#' \code{\link{set.tail.fraction}} sets how strict the tail thresholds of the
#' whole model are.  Algorithms chosen from
#' the expected expression are changed where the cells turn out mostly positive,
#' nearly negative or in two parts (\code{\link{population.shape}}).  A model with
#' \code{metadata$backgating = TRUE}, as \code{\link{build.gating.model}} makes
#' them, is checked with the populations it finds, and gates that cut into
#' them are moved (\code{\link{backgate}}).  Gates that depend on a
#' flagged gate are flagged \code{"upstream"}.  Thresholds set to come from a
#' control file (\code{\link{thresholds.from.controls}}) are taken from it again.
#' With \code{\link{set.boundary.correction}} switched on, the B cells near the CD19
#' threshold are taken out of the dendritic cells, and the T cells near the CD3
#' threshold out of the innate lymphoid cells.
#' With \code{ap$figure.training}, each gate is drawn on the pooled training
#' events in \code{ap$figure.dir/training} (\code{\link{write.gate.figures}}).  Save
#' the model for Honeychrome with \code{\link{write.agmodel}}, or edit it in
#' \code{\link{autogating.app}}.
#'
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @param ap Autogating parameter object returned by
#'   \code{\link{get.autogating.param}}.
#' @param model Optional gating model to train or reuse.
#' @param retrain Logical.  Recalculate every gate, including those with a
#'   stored boundary.  Default \code{FALSE}.
#'
#' @return Gating model with trained boundaries.
#'
#' @seealso \code{\link{define.gates.by.batch}}, \code{\link{check.controls}},
#'   \code{\link{run.autogating}}, \code{\link{write.agmodel}},
#'   \code{\link{convert.gate.definitions}}, \code{\link{train.boundaries}}
#'
#' @export
define.gates <- function( fcs.setup, ap, model = NULL, retrain = FALSE ) {

    # ==========================================================================
    # 1. Gate definitions
    # ==========================================================================

    if ( is.null( model ) )
        model <- model.from.files( ap, fcs.setup$fcs.panel )

    prepared <- prepare.model( model, fcs.setup )
    model <- prepared$model
    for ( msg in prepared$messages )
        message( msg )
    gate.defs <- model$gate.definitions
    gate.names <- vapply( gate.defs, function( g ) g$gate.name, character( 1 ) )


    # ==========================================================================
    # 2. Train gates without a stored boundary
    # ==========================================================================

    done <- if ( retrain ) list() else
        model$trained.boundaries[ intersect( names( model$trained.boundaries ), gate.names ) ]
    to.train <- setdiff( gate.names, names( done ) )
    if ( length( to.train ) == 0L ) {
        if ( !isTRUE( model$application$boundary.correction ) || length( model$boundary.corrections ) ) {
            message( "Every gate has a stored boundary; nothing to train." )
            return( model )
        }
        ts <- training.set( fcs.setup, ap )
        return( record.boundary.corrections( model, stored.gating( model, ts$data, ts$tissue ), ts )$model )
    }

    ts <- training.set( fcs.setup, ap )
    for ( msg in ts$messages )
        message( msg )
    message( sprintf( "Training %d gate(s) on %d events from %d sample(s).",
                      length( to.train ), length( ts$rows ), length( ts$samples ) ) )
    model$gate.definitions <- gate.defs <- without.control.thresholds( gate.defs, to.train )
    model$boundary.corrections <- NULL
    if ( isTRUE( model$metadata$backgating ) ) {
        checked <- backgate( model, ts$data, done = done, borrow.below = ap$borrow.below %||% 0L,
                             tissue = ts$tissue, sample = ts$sample )
        model <- checked$model
        result <- checked$result
        report.moves( checked$moves )
    } else
        result <- train.boundaries( gate.defs, ts$data, done = done, transforms = model$transforms,
                                    borrow.below = ap$borrow.below %||% 0L, tissue = ts$tissue,
                                    tail.fraction = model$application$tail.fraction, sample = ts$sample )
    set <- apply.control.thresholds( model, result, to.train, fcs.setup, ap, ts )
    model <- set$model
    result <- set$result
    gate.defs <- model$gate.definitions
    corrected <- record.boundary.corrections( model, result, ts )
    model <- corrected$model
    result <- corrected$result
    for ( g in names( result$status ) ) {
        s <- result$status[[ g ]]
        if ( isTRUE( s$flag %in% c( "failed", "skipped" ) ) )
            message( sprintf( "Gate '%s' not trained: %s", g, s$message ) )
    }
    for ( g in names( result$status ) ) {
        text <- paste( result$status[[ g ]]$message, collapse = "; " )
        if ( grepl( "a rectangle was used", text, fixed = TRUE ) )
            message( sprintf( "Gate '%s' is a rectangle, not drawn round the landmark cells: %s", g, text ) )
    }
    shaped <- vapply( result$status, function( s ) length( s$shape ) > 0L, logical( 1 ) )
    if ( any( shaped ) )
        message( sprintf( "%d gate(s) had a threshold method changed to fit the cells rather than the expected expression (see the gate status).",
                          sum( shaped ) ) )
    borrowed <- vapply( result$status, function( s ) !is.null( s$borrowed$population ), logical( 1 ) )
    if ( any( borrowed ) )
        message( sprintf( "%d gate(s) took their tail threshold from a larger population above (see the gate status).",
                          sum( borrowed ) ) )
    few <- vapply( result$status, function( s ) isTRUE( s$flag == "few events" ), logical( 1 ) )
    if ( any( few ) )
        message( sprintf( "Few events and no larger population to borrow from: %s", paste( names( few )[ few ], collapse = ", " ) ) )
    model <- record.training( model, result, ts )
    model <- record.stability( model, ts, to.train, ap$stability.splits %||% 0L )
    model <- flag.one.sided( model, result, ts$data, to.train )
    model <- flag.dependents( model )

    if ( isTRUE( ap$figure.training ) ) {
        dir <- file.path( ap$figure.dir %||% "figures", ap$training.folder %||% "training" )
        files <- write.gate.figures( gate.defs, result, ts$data, fcs.setup, ap, dir,
                                     title = "Training" )
        message( sprintf( "%d gate figure(s) written to %s.", length( files ), dir ) )
    }
    model
}
