# batch_training.R
#
# One set of gates for each batch of an experiment.
#
# Staining and instrument settings drift between batches.  The gates of a batch
# are calculated on the pooled training samples of that batch, never on a single
# sample, so differences between the samples of a batch stay visible.  A
# difference between groups survives only when every batch holds samples of every
# group: a batch with one group only hides what sets that group apart.
#
# The result is a list with one gating model per batch, named by batch, all with
# the same gates.  run.autogating() takes the list in place of a model.


#' Whether an object is a list of batch models
#' @title Batch Models
#' @param x Gating model or list of gating models named by batch.
#' @return Logical.
#' @keywords internal
is.batch.models <- function( x )
    is.list( x ) && length( x ) > 0L && is.null( x$gate.definitions ) && !is.null( names( x ) ) &&
        all( vapply( x, function( m ) is.list( m ) && !is.null( m$gate.definitions ), logical( 1 ) ) )


#' Model of each sample
#'
#' @title Sample Models
#'
#' @param model Gating model, or list of gating models named by batch.
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @param samples Sample names.
#'
#' @return List with models (one, or one per batch) and of.sample (place of
#'   each sample's model among them); stops when a sample's batch has no model.
#'
#' @keywords internal
sample.models <- function( model, fcs.setup, samples ) {
    if ( !is.batch.models( model ) )
        return( list( models = list( model ), of.sample = stats::setNames( rep( 1L, length( samples ) ), samples ) ) )
    batch <- sample.batches( fcs.setup, samples )
    missing <- setdiff( batch, names( model ) )
    if ( length( missing ) )
        stop( sprintf( "No gating model for batch: %s.", paste( missing, collapse = ", " ) ), call. = FALSE )
    keys <- lapply( model, function( m ) sort( population.keys( m$gate.definitions ) ) )
    if ( length( unique( unname( keys ) ) ) > 1L )
        stop( "The models of the batches have different gates.", call. = FALSE )
    list( models = model, of.sample = stats::setNames( match( batch, names( model ) ), samples ) )
}


#' Batch of each sample
#' @title Sample Batches
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @param samples Sample names.
#' @return Character vector named by sample; stops when one has no batch.
#' @keywords internal
sample.batches <- function( fcs.setup, samples = fcs.setup$fcs.sample ) {
    batch <- fcs.setup$fcs.sample.batch
    if ( is.null( batch ) )
        stop( "The experiment file has no batch column.", call. = FALSE )
    batch <- batch[ samples ]
    none <- samples[ is.na( batch ) | !nzchar( batch ) ]
    if ( length( none ) )
        stop( sprintf( "No batch is given for: %s.", paste( none, collapse = ", " ) ), call. = FALSE )
    batch
}


#' Setup of one batch
#'
#' @title Batch Setup
#'
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @param batch Batch name.
#'
#' @return \code{fcs.setup} with the training samples and the controls of that
#'   batch only; stops when none of its samples is a training sample.
#'
#' @keywords internal
batch.setup <- function( fcs.setup, batch ) {
    training <- training.samples( fcs.setup )
    own <- training[ sample.batches( fcs.setup, training ) == batch ]
    if ( length( own ) == 0L )
        stop( sprintf( "Batch %s has no training sample: mark some of its samples in the gate.calculation column.", batch ),
              call. = FALSE )
    fcs.setup$fcs.sample.gate.calc <- own
    controls <- names( fcs.setup$fcs.sample.control )
    if ( length( controls ) )
        fcs.setup$fcs.sample.control <- fcs.setup$fcs.sample.control[ sample.batches( fcs.setup, controls ) == batch ]
    fcs.setup
}


#' Train the gates of each batch
#'
#' @title Define Gates by Batch
#'
#' @description
#' Calculates every gate once for each batch of the experiment file
#' (\code{batch} column), on the pooled training samples of that batch, as
#' \code{\link{define.gates}} does for all batches together.  Give the result
#' to \code{\link{run.autogating}}: each sample is gated with the gates of its
#' batch.  \code{\link{compare.batch.gates}} lists how far each threshold moved
#' between the batches.
#'
#' A gate that has to be the same in every batch, because a batch holds too few
#' of its cells or one group of samples only, can keep the boundary of
#' \code{model}: name it in \code{keep}.
#'
#' The training figures are written to \code{ap$figure.dir/training/<batch>}.
#' The model of one batch is saved with \code{\link{write.agmodel}} like any
#' other.
#'
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @param ap Autogating parameter object returned by
#'   \code{\link{get.autogating.param}}.
#' @param model Gating model with the gates to train; by default the one named
#'   in \code{ap}.  Its boundaries are needed for the gates in \code{keep} only.
#' @param batches Batches to train, by default all in the experiment file.
#' @param keep Gates that keep the boundary of \code{model}: a character vector
#'   for every batch, or a list of them named by batch.
#'
#' @return List of gating models named by batch.
#'
#' @examples
#' \dontrun{
#' shared  <- define.gates( fcs.setup, ap )
#' models  <- define.gates.by.batch( fcs.setup, ap, shared )
#' compare.batch.gates( models )
#' # The Treg gate of batch 2 stays that of all batches together.
#' models  <- define.gates.by.batch( fcs.setup, ap, shared, keep = list( batch2 = "Treg" ) )
#' gating  <- run.autogating( fcs.setup, models, ap )
#' }
#'
#' @seealso \code{\link{define.gates}}, \code{\link{compare.batch.gates}},
#'   \code{\link{run.autogating}}
#'
#' @export
define.gates.by.batch <- function( fcs.setup, ap, model = NULL, batches = NULL, keep = list() ) {
    if ( is.null( model ) )
        model <- model.from.files( ap, fcs.setup$fcs.panel )
    known <- unique( unname( sample.batches( fcs.setup, stained.samples( fcs.setup ) ) ) )
    if ( is.null( batches ) ) batches <- known
    unknown <- setdiff( c( batches, if ( is.list( keep ) ) names( keep ) ), known )
    if ( length( unknown ) )
        stop( sprintf( "Not a batch of the experiment file: %s.", paste( unknown, collapse = ", " ) ), call. = FALSE )
    gates <- names( gates.by.name( model$gate.definitions ) )
    untrained <- setdiff( unlist( keep ), names( model$trained.boundaries ) )
    if ( length( untrained ) )
        stop( sprintf( "No trained boundary to keep for: %s.", paste( untrained, collapse = ", " ) ), call. = FALSE )

    setups <- lapply( stats::setNames( nm = batches ), batch.setup, fcs.setup = fcs.setup )
    lapply( stats::setNames( nm = batches ), function( b ) {
        message( sprintf( "Batch %s", b ) )
        kept <- if ( is.list( keep ) ) keep[[ b ]] else keep
        own <- model
        own$trained.boundaries <- model$trained.boundaries[ intersect( gates, kept ) ]
        own$boundary.corrections <- NULL
        own$metadata$batch <- b
        ap$training.folder <- file.path( "training", gsub( "[^A-Za-z0-9._+-]+", "_", b ) )
        define.gates( setups[[ b ]], ap, own )
    } )
}


#' Thresholds of each batch side by side
#'
#' @title Compare Batch Gates
#'
#' @description
#' Lists the thresholds of every threshold gate in each batch, those that moved
#' most first.  A threshold far from the others is either a real shift of the
#' staining or a mistake in that batch: look at the training figures of both.
#' Polygon gates have no threshold and are not listed.
#'
#' @param models List of gating models named by batch
#'   (\code{\link{define.gates.by.batch}}).
#'
#' @return \code{data.frame} with one row per threshold: gate, axis, channel,
#'   one column per batch with its threshold on the display scale (the mean
#'   height of a sloped one), and range, the largest minus the smallest.
#'
#' @export
compare.batch.gates <- function( models ) {
    if ( !is.batch.models( models ) ) stop( "Give a list of gating models named by batch.", call. = FALSE )
    by.name <- gates.by.name( models[[ 1L ]]$gate.definitions )
    rows <- list()
    for ( name in names( by.name ) ) {
        eff <- effective.gate.def( by.name[[ name ]], by.name )
        if ( !( gate.type.of( eff ) %in% ag.threshold.types ) ) next
        for ( axis in threshold.axes( eff ) ) {
            # Batches trained with a lead marker of their own can have the marker on the
            # other axis, or not at all (lead_marker.R).
            at <- vapply( models, function( m ) {
                own <- effective.gate.def( gates.by.name( m$gate.definitions )[[ name ]], gates.by.name( m$gate.definitions ) )
                here <- Filter( function( a ) identical( axis.channel( own, a ), axis.channel( eff, axis ) ), threshold.axes( own ) )
                if ( length( here ) ) threshold.height( m$trained.boundaries[[ name ]], here[ 1L ] ) else NA_real_
            }, numeric( 1 ) )
            rows[[ length( rows ) + 1L ]] <- data.frame(
                gate = name, axis = axis, channel = axis.channel( eff, axis ), t( at ),
                range = if ( all( is.na( at ) ) ) NA_real_ else diff( range( at, na.rm = TRUE ) ),
                check.names = FALSE, stringsAsFactors = FALSE )
        }
    }
    if ( length( rows ) == 0L ) return( data.frame() )
    out <- do.call( rbind, rows )
    out <- out[ order( -out$range ), , drop = FALSE ]
    rownames( out ) <- NULL
    out
}


#' Height of a threshold
#' @title Threshold Height
#' @param boundary Boundary entries of a gate.
#' @param axis \code{"x"} or \code{"y"}.
#' @return The threshold, the mean height of a sloped one, or \code{NA}.
#' @keywords internal
threshold.height <- function( boundary, axis ) {
    if ( length( boundary ) == 0L ) return( NA_real_ )
    knots <- entry.curve( boundary[[ 1L ]], axis )
    if ( !is.null( knots ) ) {
        ends <- range( knots[ , 1L ] )
        return( mean( curve.values( knots, seq( ends[ 1L ], ends[ 2L ], length.out = 101L ) ) ) )
    }
    t <- boundary[[ 1L ]][[ paste0( "threshold.", axis ) ]]
    if ( has.value( t ) ) as.numeric( t ) else NA_real_
}


#' Batch whose gates a pooled figure shows
#'
#' @title Drawn Batch
#'
#' @description
#' Events pooled over batches with gates of their own cannot be drawn with one
#' boundary.  The figure then shows one batch: the largest of the run that has
#' any of the samples, so that the figures of several groups show the same one
#' where they can.
#'
#' @param gating Result of \code{\link{run.autogating}}.
#' @param samples Samples to pool.
#'
#' @return \code{NULL} for a run with one model, else a list with batch and
#'   samples (those of that batch).
#'
#' @keywords internal
drawn.batch <- function( gating, samples ) {
    if ( is.null( gating$models ) ) return( NULL )
    of.sample <- gating$batch
    sizes <- sort( table( of.sample ), decreasing = TRUE )
    batch <- intersect( names( sizes ), of.sample[ samples ] )[ 1L ]
    list( batch = batch, samples = samples[ of.sample[ samples ] %in% batch ] )
}
