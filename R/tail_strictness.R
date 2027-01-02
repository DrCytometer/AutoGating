# tail_strictness.R
#
# How strict the tail thresholds of a model are.
#
# A tail threshold leaves a fraction f of the negative population above it, the
# tail fraction.  Each threshold takes the first of these that is set:
#   1. the gate's own, gate.param$tail.fraction (tail.fraction.x and .y on a
#      gate with two thresholds)
#   2. the model's, application$tail.fraction
#   3. ag.defaults$tail.fraction
#
# f sets the tail, robust tail, positive tail and blend thresholds, and the
# height of sloped ones.  A straight mixture, Otsu or density valley threshold
# does not depend on it, nor do the scatter gates.

ag.tail.algorithms <- c( "tail", "robust_tail", "positive_tail", "blend", "upper_edge" )


#' Tail fraction of one threshold
#'
#' @title Axis Tail Fraction
#'
#' @param gate.def Gate definition.
#' @param axis \code{"x"} or \code{"y"}.
#' @param default Tail fraction of a gate without one of its own.
#'
#' @return The tail fraction; \code{default} may be \code{NULL} to ask
#'   whether the gate has its own.
#'
#' @keywords internal
axis.tail.fraction <- function( gate.def, axis, default = ag.defaults$tail.fraction ) {
    gp <- gate.def$gate.param
    own <- if ( identical( gate.def$gate.type, "2dsep" ) ) gp[[ paste0( "tail.fraction.", axis ) ]]
    own %||% gp[[ "tail.fraction" ]] %||% default
}


#' Check a tail fraction
#'
#' @title Checked Tail Fraction
#'
#' @param tail.fraction Value to check.
#'
#' @return The value as a number; an error when it is not above 0 and at most
#'   0.5.
#'
#' @keywords internal
checked.tail.fraction <- function( tail.fraction ) {
    f <- suppressWarnings( as.numeric( tail.fraction ) )
    if ( length( f ) != 1L || !isTRUE( f > 0 && f <= 0.5 ) )
        stop( "The tail fraction must be a number above 0 and at most 0.5, such as 0.001 for 0.1%.", call. = FALSE )
    f
}


#' Axes whose threshold depends on the tail fraction
#'
#' @title Axes with Tail
#'
#' @param gate.def Effective gate definition.
#' @param boundary Boundary entries of the gate, if calculated: a sloped
#'   threshold counts only where the calculation gave one, as it can fall back
#'   to a straight one.
#'
#' @return Character vector of axes.  Thresholds set by hand or copied from
#'   another gate are left out.
#'
#' @keywords internal
axes.with.tail <- function( gate.def, boundary = NULL ) {
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) || identical( gate.def$algorithm, "imported" ) )
        return( character( 0 ) )
    gp <- gate.def$gate.param
    Filter( function( axis ) {
        if ( has.value( gp[[ paste0( "fixed.threshold.", axis ) ]] ) || is.matrix( gp[[ paste0( "fixed.curve.", axis ) ]] ) )
            return( FALSE )
        algorithm <- axis.algorithm( gate.def, axis )
        if ( algorithm == "replicate" ) {
            source <- gp[[ paste0( "replicate.", axis ) ]]
            if ( !has.value( source$population ) ) return( FALSE )
            algorithm <- source$algorithm %||% "tail"
        }
        algorithm %in% ag.tail.algorithms || boundary.shape( gate.def, axis ) == "sloped" &&
            ( length( boundary ) == 0L || !is.null( entry.curve( boundary[[ 1L ]], axis ) ) )
    }, threshold.axes( gate.def ) )
}


#' Set how strict the tail thresholds of a model are
#'
#' @title Set Tail Fraction
#'
#' @description
#' Sets the fraction of the negative population that a tail threshold leaves
#' above it, for every gate of the model at once.  A smaller fraction is
#' stricter: 0.0001 (0.01%, the default) keeps nearly all negative cells out,
#' and 0.001 (0.1%), 0.01 (1%) or 0.05 (5%) keep more of the dim positive
#' cells.
#'
#' The fraction applies to \code{tail}, \code{robust_tail},
#' \code{positive_tail} and \code{blend} thresholds and to sloped ones.  Straight
#' mixture, Otsu and density valley thresholds do not use it.  A gate with
#' its own \code{gate.param$tail.fraction} keeps that value; among these are some
#' gates of \code{\link{build.gating.model}}, such as those of human regulatory T
#' cells and NK cells (0.01).  \code{\link{gate.tail.fractions}} shows the value
#' of each gate.
#'
#' A change removes the stored boundaries of all gates, because the cells of a
#' gate depend on the gates above it.  Train the model again with
#' \code{\link{define.gates}}.
#'
#' @param model Gating model.
#' @param tail.fraction Number above 0 and at most 0.5.
#'
#' @return The model, with the fraction in \code{application$tail.fraction}.
#'   It is saved in the \code{.agmodel} file.
#'
#' @examples
#' model <- new.agmodel( list( list(
#'     gate.name = "CD3", gate.type = "1dsep", gate.marker.x = "CD3", algorithm = "robust_tail",
#'     populations = list( T = list( label = "T", region = "above" ) ) ) ) )
#' model <- set.tail.fraction( model, 0.01 )
#' gate.tail.fractions( model )
#'
#' @seealso \code{\link{gate.tail.fractions}}, \code{\link{threshold.robust.tail}}
#'
#' @export
set.tail.fraction <- function( model, tail.fraction ) {
    f <- checked.tail.fraction( tail.fraction )
    if ( f == model$application$tail.fraction %||% ag.defaults$tail.fraction ) return( model )
    model$application$tail.fraction <- f
    model$trained.boundaries <- list()
    model$boundary.corrections <- NULL
    model
}


#' Tail fraction of each threshold of a model
#'
#' @title Gate Tail Fractions
#'
#' @param model Gating model.
#'
#' @return \code{data.frame} with one row per threshold, in hierarchy order:
#'   gate, axis, channel, algorithm, tail.fraction, source (\code{"gate"} for a
#'   value of the gate's own, \code{"model"} for the one all other gates share)
#'   and used, \code{FALSE} where the threshold does not depend on the tail
#'   fraction (a straight mixture threshold, one set by hand or copied from
#'   another gate).  For a trained gate, \code{used} describes the threshold as
#'   it was calculated, which can be a tail where the cells did not suit the
#'   algorithm chosen (\code{\link{population.shape}}).
#'
#' @seealso \code{\link{set.tail.fraction}}
#'
#' @export
gate.tail.fractions <- function( model ) {
    out <- data.frame( gate = character( 0 ), axis = character( 0 ), channel = character( 0 ), algorithm = character( 0 ),
                       tail.fraction = numeric( 0 ), source = character( 0 ), used = logical( 0 ), stringsAsFactors = FALSE )
    by.name <- gates.by.name( model$gate.definitions )
    shared <- model$application$tail.fraction %||% ag.defaults$tail.fraction
    rows <- lapply( ordered.gate.defs( model$gate.definitions ), function( g ) {
        eff <- effective.gate.def( g, by.name )
        if ( !( gate.type.of( eff ) %in% ag.threshold.types ) || identical( eff$algorithm, "imported" ) ) return( NULL )
        # A copy of a gate has the boundary, and so the record, of its origin.
        name <- if ( has.value( eff$replicate.of ) ) eff$replicate.of else g$gate.name
        boundary <- model$trained.boundaries[[ name ]]
        recorded <- if ( length( boundary ) ) model$training.summary$gate_status[[ name ]]$tail.axes
        axes <- threshold.axes( eff )
        data.frame( gate = g$gate.name, axis = axes,
                    channel = vapply( axes, function( a ) as.character( axis.channel( eff, a ) ), character( 1 ) ),
                    algorithm = vapply( axes, axis.algorithm, character( 1 ), gate.def = eff ),
                    tail.fraction = vapply( axes, function( a ) as.numeric( axis.tail.fraction( eff, a, shared ) ), numeric( 1 ) ),
                    source = vapply( axes, function( a ) if ( is.null( axis.tail.fraction( eff, a, NULL ) ) ) "model" else "gate", character( 1 ) ),
                    used = axes %in% ( if ( is.null( recorded ) ) axes.with.tail( eff, boundary ) else unlist( recorded ) ),
                    stringsAsFactors = FALSE )
    } )
    out <- do.call( rbind, c( list( out ), rows ) )
    rownames( out ) <- NULL
    out
}


#' A tail fraction in percent
#'
#' @title Percent Text
#'
#' @param tail.fraction Tail fraction.
#'
#' @return Text such as "0.01%".
#'
#' @keywords internal
percent.text <- function( tail.fraction )
    paste0( format( 100 * tail.fraction, digits = 3L, scientific = FALSE, trim = TRUE, drop0trailing = TRUE ), "%" )


#' Tail fractions of a gate as text
#'
#' @title Fraction Text
#'
#' @param rows Rows of one gate from \code{\link{gate.tail.fractions}}.
#'
#' @return Text such as "0.01%" or "1% (own) / -", with a dash for a threshold
#'   that does not depend on it; empty when none does.
#'
#' @keywords internal
fraction.text <- function( rows ) {
    if ( !any( rows$used ) ) return( "" )
    text <- paste0( vapply( rows$tail.fraction, percent.text, character( 1 ) ), ifelse( rows$source == "gate", " (own)", "" ) )
    paste( ifelse( rows$used, text, "-" ), collapse = " / " )
}
