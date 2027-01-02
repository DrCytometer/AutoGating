# controls.R
#
# Control files: samples stained without one antibody (fluorescence minus one,
# FMO) or not stimulated.  The `control` column of the experiment file names the
# markers a control is negative for.  Cells of a control that lie above a gate on
# such a marker are background, so the control shows where the negative cells of
# the full stain end.
#
# Controls take no part in training and are left out of the results.  They are
# used in two ways:
#
#   check.controls()            gates each control with the trained model and
#                               reports the share of its cells above each gate
#                               on its markers.
#   thresholds.from.controls()  sets chosen thresholds so that a given share of
#                               the control's cells lies above them.  The control
#                               no longer tests such a gate.
#
# A control shows the background of the cells it holds.  It says nothing about a
# sample that was stained more or less strongly than the control.


#' Channels of the markers a control is negative for
#'
#' @title Control Channels
#'
#' @param text Entry of the \code{control} column: marker names separated by
#'   ";", with or without "FMO" before or after them.
#' @param channel.map Named vector, channel to the markers it carries, joined
#'   by "_".
#' @param dye Dye of each channel, named by channel, or \code{NULL}.
#'
#' @return Channel names; stops for a name that is not in the panel.
#'
#' @keywords internal
control.channels <- function( text, channel.map, dye = NULL ) {
    terms <- trimws( strsplit( text, ";", fixed = TRUE )[[ 1L ]] )
    terms <- trimws( gsub( "^fmo[ :_-]+|[ :_-]+fmo$", "", terms, ignore.case = TRUE ) )
    terms <- terms[ nzchar( terms ) ]
    markers <- lapply( channel.map, function( m ) unique( c( m, strsplit( m, "_", fixed = TRUE )[[ 1L ]] ) ) )
    unique( unname( vapply( terms, function( term ) {
        hit <- names( channel.map ) == term
        if ( !any( hit ) )
            hit <- vapply( names( channel.map ), function( ch ) plain.label( term ) %in% plain.label( c( ch, markers[[ ch ]] ) ) ||
                plain.marker( term ) %in% plain.marker( c( ch, markers[[ ch ]] ) ), logical( 1 ) )
        if ( !any( hit ) && !is.null( dye ) )
            hit <- plain.label( dye[ names( channel.map ) ] ) %in% plain.label( term )
        if ( !any( hit ) )
            stop( sprintf( "The control column names '%s', which is not in the panel.", term ), call. = FALSE )
        names( channel.map )[ which( hit )[ 1L ] ]
    }, character( 1 ) ) ) )
}


#' Samples that are not controls
#' @title Stained Samples
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @return Sample names.
#' @keywords internal
stained.samples <- function( fcs.setup ) setdiff( fcs.setup$fcs.sample, names( fcs.setup$fcs.sample.control ) )


#' Samples the gates are trained on
#' @title Training Samples
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @return The samples marked in \code{gate.calculation}, or every sample that
#'   is not a control when none is marked.
#' @keywords internal
training.samples <- function( fcs.setup ) {
    marked <- fcs.setup$fcs.sample.gate.calc
    if ( length( marked ) ) marked else stained.samples( fcs.setup )
}


#' Events of a sample after time QC
#'
#' @title Clean Sample Events
#'
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @param sample Sample name.
#' @param ap Autogating parameter object.
#'
#' @return List with data (events kept) and time.qc (one row, or \code{NULL}
#'   without \code{ap$time.qc}).
#'
#' @keywords internal
clean.sample.events <- function( fcs.setup, sample, ap ) {
    d <- read.sample.events( fcs.setup, sample )
    if ( !isTRUE( ap$time.qc ) ) return( list( data = d, time.qc = NULL ) )
    channels <- qc.time.channels( fcs.setup )
    q <- qc.time( d, channels$signal, channels$time, ap$time.qc.param, second.cut = sample %in% ap$time.qc.second.cut )
    list( data = d[ q$keep, , drop = FALSE ], time.qc = cbind( sample = sample, q$summary, stringsAsFactors = FALSE ) )
}


#' Gate events with the stored boundaries of a model
#' @title Apply Stored Gates
#' @param model Gating model with trained boundaries.
#' @param data Event matrix on the scales of the model.
#' @param tissue See \code{\link{run.gating}}.
#' @return Gating result.
#' @keywords internal
stored.gating <- function( model, data, tissue = NULL )
    run.gating( model$gate.definitions, data, reference = model$trained.boundaries, default.mode = "fixed",
                transforms = model$transforms, tissue = tissue, tail.fraction = model$application$tail.fraction,
                corrections = model$boundary.corrections )


#' Thresholds of a model on given channels
#'
#' @title Gates on Channels
#'
#' @param model Gating model.
#' @param channels Channel names.
#'
#' @return \code{data.frame} with gate, axis, channel and parent, in hierarchy
#'   order.
#'
#' @keywords internal
thresholds.on <- function( model, channels ) {
    by.name <- gates.by.name( model$gate.definitions )
    rows <- list()
    for ( g in ordered.gate.defs( model$gate.definitions ) ) {
        eff <- effective.gate.def( g, by.name )
        if ( !( gate.type.of( eff ) %in% ag.threshold.types ) || identical( eff$algorithm, "imported" ) ) next
        for ( axis in threshold.axes( eff ) ) if ( axis.channel( eff, axis ) %in% channels )
            rows[[ length( rows ) + 1L ]] <- data.frame(
                gate = g$gate.name, axis = axis, channel = axis.channel( eff, axis ),
                parent = if ( has.value( g$parent.gate ) ) population.key( g$parent.gate, g$parent.popul %||% "" ) else "root",
                stringsAsFactors = FALSE )
    }
    do.call( rbind, rows )
}


#' Check the gates with the control files
#'
#' @title Check Controls
#'
#' @description
#' Gates each control of the experiment file (\code{control} column, see
#' \code{\link{setup.autogating}}) with the trained model, that of its batch
#' when there is one per batch.  For every threshold on a marker the control is
#' negative for, it reports the share of the control's cells above the
#' threshold.  These cells are background, so the share estimates the false
#' positives among the cells of that parent population.
#'
#' A threshold is flagged "high background" when more of the control's cells
#' lie above it than \code{max.above} allows; the count has to be larger than
#' chance explains (binomial test, p < 0.05).  "few cells" marks a parent
#' population with fewer than \code{min.events} cells in the control, which is
#' not judged.  A threshold that \code{\link{thresholds.from.controls}} set is
#' marked "set from a control": its share shows what was asked for and tests
#' nothing.
#'
#' For comparison the table gives the share of the training samples' cells above
#' the gate, and above the level that leaves \code{max.above} of the control's
#' cells above it.  When the second share is much the larger, the gate leaves
#' out cells brighter than the control: it may be stricter than it needs to be.
#'
#' Polygon gates, and gates used as drawn, have no threshold and are not
#' checked.
#'
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @param model Gating model with trained boundaries, or a list of them named by
#'   batch (\code{\link{define.gates.by.batch}}).
#' @param ap Autogating parameter object.
#' @param max.above Largest share of a control's cells accepted above a gate.
#' @param min.events Fewest cells of the parent population that are judged.
#'
#' @return \code{data.frame} with one row per control and threshold: control,
#'   batch, channel, gate, axis, parent, n.parent and n.above (the control's
#'   cells), share.above, share.stained (share of the training samples' cells
#'   above the gate), control.level (the display value that leaves
#'   \code{max.above} of the control's cells above it), threshold,
#'   share.stained.control.level and flag.  Also written to
#'   \code{ap$control.filename} in \code{ap$statistics.dir}.  No rows without
#'   controls.
#'
#' @seealso \code{\link{thresholds.from.controls}}
#'
#' @export
check.controls <- function( fcs.setup, model, ap, max.above = 0.01, min.events = 200L ) {
    controls <- fcs.setup$fcs.sample.control
    out <- data.frame( control = character( 0 ), batch = character( 0 ), channel = character( 0 ), gate = character( 0 ),
                       axis = character( 0 ), parent = character( 0 ), n.parent = integer( 0 ), n.above = integer( 0 ),
                       share.above = numeric( 0 ), share.stained = numeric( 0 ), control.level = numeric( 0 ),
                       threshold = numeric( 0 ), share.stained.control.level = numeric( 0 ), flag = character( 0 ),
                       stringsAsFactors = FALSE )
    if ( length( controls ) == 0L ) {
        message( "The experiment file marks no controls." )
        return( out )
    }
    assigned <- sample.models( model, fcs.setup, names( controls ) )
    models <- lapply( assigned$models, function( m ) prepare.model( m, fcs.setup )$model )
    tissue <- sample.tissue( fcs.setup )
    per.batch <- is.batch.models( model )

    rows <- list()
    for ( i in sort( unique( assigned$of.sample ) ) ) {
        m <- models[[ i ]]
        batch <- if ( per.batch ) names( models )[ i ] else NA_character_
        by.name <- gates.by.name( m$gate.definitions )
        own <- names( assigned$of.sample )[ assigned$of.sample == i ]
        ts <- training.set( if ( per.batch ) batch.setup( fcs.setup, batch ) else fcs.setup, ap )
        stained <- stored.gating( m, ts$data, ts$tissue )
        for ( s in own ) {
            message( sprintf( "Checking the gates with control %s", s ) )
            d <- clean.sample.events( fcs.setup, s, ap )$data
            result <- stored.gating( m, d, tissue[[ s ]] )
            wanted <- thresholds.on( m, controls[[ s ]] )
            for ( k in seq_len( NROW( wanted ) ) ) {
                w <- wanted[ k, ]
                boundary <- m$trained.boundaries[[ w$gate ]]
                if ( length( boundary ) == 0L ) next
                eff <- effective.gate.def( by.name[[ w$gate ]], by.name )
                cells <- d[ result$parent.events[[ w$gate ]] %||% integer( 0 ), , drop = FALSE ]
                full <- ts$data[ stained$parent.events[[ w$gate ]] %||% integer( 0 ), , drop = FALSE ]
                n <- nrow( cells )
                above <- if ( n ) sum( above.threshold( eff, boundary, w$axis, cells ), na.rm = TRUE ) else 0L
                level <- if ( n >= min.events ) unname( stats::quantile( cells[ , w$channel ], 1 - max.above ) ) else NA_real_
                from.control <- has.value( eff$gate.param[[ paste0( "from.control.", w$axis ) ]] )
                flag <- if ( n < min.events ) "few cells" else if ( from.control ) "set from a control" else
                    if ( above > max.above * n && stats::pbinom( above - 1, n, max.above, lower.tail = FALSE ) < 0.05 )
                        "high background" else NA_character_
                rows[[ length( rows ) + 1L ]] <- data.frame(
                    control = s, batch = batch, channel = w$channel, gate = w$gate, axis = w$axis, parent = w$parent,
                    n.parent = n, n.above = as.integer( above ), share.above = if ( n ) above / n else NA_real_,
                    share.stained = if ( nrow( full ) ) mean( above.threshold( eff, boundary, w$axis, full ) ) else NA_real_,
                    control.level = level, threshold = threshold.height( boundary, w$axis ),
                    share.stained.control.level = if ( nrow( full ) && !is.na( level ) ) mean( full[ , w$channel ] > level ) else NA_real_,
                    flag = flag, stringsAsFactors = FALSE )
            }
        }
    }
    if ( length( rows ) ) out <- do.call( rbind, rows )
    dir.create( ap$statistics.dir, recursive = TRUE, showWarnings = FALSE )
    file <- ap$control.filename %||% "control_check.csv"
    utils::write.csv( out, file.path( ap$statistics.dir, file ), row.names = FALSE )
    high <- sum( out$flag %in% "high background" )
    message( sprintf( "Controls: %d threshold(s) checked with %d control(s), %d with high background; see %s.",
                      sum( !( out$flag %in% c( "few cells", "set from a control" ) ) ), length( controls ), high, file ) )
    out
}


#' Take thresholds from the control files
#'
#' @title Thresholds from Controls
#'
#' @description
#' Places the thresholds of chosen gates so that \code{fraction} of the
#' control's cells in the parent population lies above them.  Only the axes on
#' a marker that a control is negative for change; the gates that depend on them
#' are calculated again.  The choice is stored with the gate, so
#' \code{\link{define.gates}} and \code{\link{define.gates.by.batch}} take it
#' from the controls again whenever they train the gate, each batch from its own
#' controls.  A batch without a control for the marker gets the threshold
#' calculated from its cells, with a message.
#'
#' With several controls for a marker, the median of their thresholds is used.
#' A control needs at least \code{5 / fraction} cells in the parent population
#' (1000 at the default), so that at least five cells fix the threshold.
#'
#' A control that sets a gate can no longer test it, and one control sets the
#' gate for every sample trained with it.  Use this for markers without a
#' visible gap between negative and positive cells.  For the others, keep the
#' calculated threshold and test it with \code{\link{check.controls}}.
#'
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @param model Gating model with trained boundaries.
#' @param ap Autogating parameter object.
#' @param gates Names of the gates.
#' @param fraction Share of the control's cells above the threshold.
#'
#' @return The gating model, trained.
#'
#' @seealso \code{\link{check.controls}}
#'
#' @export
thresholds.from.controls <- function( fcs.setup, model, ap, gates, fraction = 0.005 ) {
    if ( is.batch.models( model ) )
        stop( "Give one model, then train it with define.gates.by.batch().", call. = FALSE )
    define.gates( fcs.setup, ap, mark.controlled.gates( model, fcs.setup, gates, fraction ) )
}


#' Mark gates whose thresholds come from a control
#'
#' @title Mark Controlled Gates
#'
#' @inheritParams thresholds.from.controls
#'
#' @return The model with the choice stored in the gates, without the
#'   boundaries of these gates and of those that depend on them.
#'
#' @keywords internal
mark.controlled.gates <- function( model, fcs.setup, gates, fraction ) {
    if ( !isTRUE( fraction > 0 && fraction < 0.5 ) )
        stop( "fraction is the share of the control's cells above the threshold, such as 0.005.", call. = FALSE )
    by.name <- gates.by.name( model$gate.definitions )
    unknown <- setdiff( gates, names( by.name ) )
    if ( length( unknown ) )
        stop( sprintf( "No gate named: %s.", paste( unknown, collapse = ", " ) ), call. = FALSE )
    axes <- thresholds.on( model, unique( unlist( fcs.setup$fcs.sample.control ) ) )
    without <- setdiff( gates, axes$gate )
    if ( length( without ) )
        stop( sprintf( "No control for a threshold of: %s.", paste( without, collapse = ", " ) ), call. = FALSE )
    for ( i in seq_along( model$gate.definitions ) ) {
        name <- model$gate.definitions[[ i ]]$gate.name
        if ( !( name %in% gates ) ) next
        # A copy of another gate becomes a gate of its own.
        g <- effective.gate.def( model$gate.definitions[[ i ]], by.name )
        g$replicate.of <- NULL
        g$origin.gate <- NULL
        for ( axis in axes$axis[ axes$gate == name ] ) g$gate.param[[ paste0( "from.control.", axis ) ]] <- fraction
        model$gate.definitions[[ i ]] <- g
    }
    model$trained.boundaries <- model$trained.boundaries[ setdiff( names( model$trained.boundaries ),
                                                                   c( gates, gates.below( model, gates ) ) ) ]
    model$boundary.corrections <- NULL
    model
}


#' Gates that depend on other gates
#' @title Gates Below
#' @param model Gating model.
#' @param gates Gate names.
#' @return Names of the gates that take their cells or thresholds from
#'   \code{gates}, directly or not.
#' @keywords internal
gates.below <- function( model, gates ) {
    found <- gates
    for ( g in ordered.gate.defs( model$gate.definitions ) )
        if ( any( gate.dependencies( g ) %in% found ) ) found <- c( found, g$gate.name )
    setdiff( found, gates )
}


#' Thresholds that come from a control
#' @title Control Axes
#' @param gate.def Gate definition.
#' @return Axes with a \code{from.control} setting.
#' @keywords internal
control.axes <- function( gate.def ) {
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) || identical( gate.def$gate.type, "replicate" ) ) return( character( 0 ) )
    Filter( function( a ) has.value( gate.def$gate.param[[ paste0( "from.control.", a ) ]] ), threshold.axes( gate.def ) )
}


#' Gate definitions before their thresholds are taken from the controls
#'
#' @title Without Control Thresholds
#'
#' @param gate.defs List of gate definitions.
#' @param gates Names of the gates to train.
#'
#' @return The definitions, without the thresholds that an earlier training
#'   took from a control.
#'
#' @keywords internal
without.control.thresholds <- function( gate.defs, gates ) lapply( gate.defs, function( g ) {
    if ( g$gate.name %in% gates )
        for ( axis in control.axes( g ) ) g$gate.param[[ paste0( "fixed.threshold.", axis ) ]] <- NULL
    g
} )


#' Set the thresholds that come from the controls
#'
#' @title Apply Control Thresholds
#'
#' @description
#' Goes through the gates in hierarchy order, so that the parent population of
#' each is the final one in the control too.
#'
#' @param model Gating model.
#' @param result Gating result on the training events.
#' @param gates Names of the gates being trained.
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @param ap Autogating parameter object.
#' @param ts Training set.
#'
#' @return List with model (its gate definitions hold the thresholds) and
#'   result.
#'
#' @keywords internal
apply.control.thresholds <- function( model, result, gates, fcs.setup, ap, ts ) {
    by.name <- gates.by.name( model$gate.definitions )
    wanted <- Filter( function( name ) length( control.axes( by.name[[ name ]] ) ) > 0L,
                      intersect( vapply( ordered.gate.defs( model$gate.definitions ), `[[`, "", "gate.name" ), gates ) )
    if ( length( wanted ) == 0L ) return( list( model = model, result = result ) )
    controls <- fcs.setup$fcs.sample.control
    channels <- unique( unlist( lapply( by.name[ wanted ], function( g )
        vapply( control.axes( g ), axis.channel, "", gate.def = g ) ) ) )
    used <- names( controls )[ vapply( controls, function( ch ) any( ch %in% channels ), logical( 1 ) ) ]
    events <- lapply( stats::setNames( nm = used ), function( s ) clean.sample.events( fcs.setup, s, ap )$data )
    tissue <- sample.tissue( fcs.setup )
    notes <- list()

    for ( name in wanted ) {
        g <- gates.by.name( model$gate.definitions )[[ name ]]
        now <- model
        now$trained.boundaries <- result$boundaries
        changed <- FALSE
        for ( axis in control.axes( g ) ) {
            channel <- axis.channel( g, axis )
            fraction <- as.numeric( g$gate.param[[ paste0( "from.control.", axis ) ]] )
            own <- used[ vapply( controls[ used ], function( ch ) channel %in% ch, logical( 1 ) ) ]
            at <- vapply( own, function( s ) {
                rows <- stored.gating( now, events[[ s ]], tissue[[ s ]] )$parent.events[[ name ]]
                if ( length( rows ) * fraction < 5 ) NA_real_ else
                    unname( stats::quantile( events[[ s ]][ rows, channel ], 1 - fraction ) )
            }, numeric( 1 ) )
            at <- at[ !is.na( at ) ]
            if ( length( at ) == 0L ) {
                text <- sprintf( "%s threshold calculated from the cells: no control with %d cells in the parent population",
                                 channel, ceiling( 5 / fraction ) )
            } else {
                gp <- g$gate.param
                gp[ paste0( c( "fixed.curve.", "threshold.shift.", "replicate." ), axis ) ] <- NULL
                gp[[ paste0( "fixed.threshold.", axis ) ]] <- stats::median( at )
                # The threshold is used where the algorithm would have been.
                if ( identical( g$gate.type, "2dsep" ) ) {
                    if ( axis.algorithm( g, axis ) == "replicate" ) gp[[ paste0( "algorithm.", axis ) ]] <- "tail"
                } else if ( identical( g$algorithm, "replicate" ) ) g$algorithm <- "tail"
                g$gate.param <- gp
                changed <- TRUE
                text <- sprintf( "%s threshold leaves %s of the cells of %s above it", channel, percent.text( fraction ),
                                 paste( names( at ), collapse = ", " ) )
            }
            message( sprintf( "Gate '%s': %s.", name, text ) )
            notes[[ name ]] <- c( notes[[ name ]], text )
        }
        if ( !changed ) next
        at <- which( vapply( model$gate.definitions, function( d ) d$gate.name, "" ) == name )
        model$gate.definitions[[ at ]] <- g
        again <- intersect( c( name, gates.below( model, name ) ), gates )
        fresh <- train.boundaries( model$gate.definitions, ts$data, done = result$boundaries[ setdiff( names( result$boundaries ), again ) ],
                                   transforms = model$transforms, borrow.below = ap$borrow.below %||% 0L, tissue = ts$tissue,
                                   tail.fraction = model$application$tail.fraction, sample = ts$sample )
        # Gates applied as they were keep what their training said of them.
        for ( g.kept in setdiff( names( fresh$status ), again ) ) fresh$status[ g.kept ] <- result$status[ g.kept ]
        result <- fresh
    }
    for ( name in names( notes ) ) if ( !is.null( result$status[[ name ]] ) )
        result$status[[ name ]]$message <- paste( c( if ( nzchar( result$status[[ name ]]$message ) ) result$status[[ name ]]$message,
                                                     notes[[ name ]] ), collapse = "; " )
    list( model = model, result = result )
}
