# Outline of a small population that is bright for two markers.  Plasmablasts lie
# apart from the other B cells, beyond the memory B cells in both CD27 and CD38,
# but they are too few to show in the density of either marker alone.  Here the
# cells above both thresholds of the gate that are the brighter half in the second
# marker start a mixture of normal distributions (fit.dim.mixture()); its first
# component gives an ellipse, which replaces the thresholds for this population.
#
# One ellipse is calculated on all samples together, as the cells of a single
# sample are often fewer than ten, and all samples are to be gated alike.  Where
# other cells make up most of the ellipse, or where the cells are as dense at its
# lower edge as in its centre, the population does not lie apart, and the
# thresholds of the gate hold.
#
# Settings (display scale):
#   populations  population -> its two markers; the second one tells the cells
#                that start the fit.  The mixture is fitted to the cells positive
#                for the first one
#   width        share of the population inside the ellipse
#   min.events   fewest cells to start from
#   max.events   most cells used for the fit
#   components   most components of the mixture
#   spread, correlation   common shape that the ellipse is held near
#   weight       number of cells that the common shape counts for
#   noise        share of cells spread evenly at the start of the fit
#   pure         smallest share of the population among the cells in the ellipse
#   edge         the density at the lower edge of the ellipse, as a share of that in
#                its centre, has to be below this (outline.edge.density())
ag.bright.outline <- list(
    populations = list( "CD27+CD38+ B cell" = c( "CD27", "CD38" ) ),
    width       = 0.95,
    min.events  = 8L,
    max.events  = 30000L,
    components  = 6L,
    spread      = c( 0.07, 0.07 ),
    correlation = 0.2,
    weight      = 100,
    noise       = 0.02,
    pure        = 0.4,
    edge        = 1
)

# Tissue of an outline that holds for every sample without an outline of its own
ag.every.tissue <- "all"


#' Ask for the ellipse of a bright population
#'
#' @title Give a Bright Outline
#'
#' @param gate.def Gate definition.
#' @param types Named character vector, population key to cell type.
#' @param channel.map Named list channel -> marker name.
#'
#' @return The definition, with \code{gate.param$outline = "bright"} and
#'   \code{gate.param$outline.bright} (the axis of the second marker) when it is a
#'   gate on the two markers of a population in \code{ag.bright.outline}.
#'
#' @keywords internal
give.bright.outline <- function( gate.def, types, channel.map ) {
    if ( !identical( gate.def$gate.type, "2dsep" ) ) return( gate.def )
    keys <- population.key( gate.def$gate.name, names( population.regions( gate.def ) ) )
    markers <- ag.bright.outline$populations[ names( ag.bright.outline$populations ) %in% types[ keys ] ]
    if ( length( markers ) == 0L ) return( gate.def )
    carried <- vapply( c( x = "x", y = "y" ), function( a ) {
        channel <- axis.channel( gate.def, a )
        plain.marker( as.character( channel.map[[ channel ]] %||% channel ) )
    }, character( 1 ) )
    if ( !setequal( carried, plain.marker( markers[[ 1L ]] ) ) ) return( gate.def )
    gate.def$gate.param$outline <- "bright"
    gate.def$gate.param$outline.bright <- names( carried )[ carried == plain.marker( markers[[ 1L ]][ 2L ] ) ]
    gate.def
}


#' Density at the lower edge of an ellipse
#'
#' @title Outline Edge Density
#'
#' @description
#' Other cells reach a bright population from below in the second marker.  In that
#' half of the ellipse, the cells between 0.7 and 1 of the way from the centre to
#' the edge are compared with those further in, each per area.
#'
#' @param xy Matrix with the values of both markers.
#' @param centre,cov Mean and covariance of the population.
#' @param bright Column of the second marker.
#'
#' @return Density at the edge divided by the density in the centre: well below 1
#'   for a population that lies apart, about 1 or more where there is none.  The
#'   edge is that of an ellipse holding 95\% of the population, whatever the width
#'   of the gate.
#'
#' @keywords internal
outline.edge.density <- function( xy, centre, cov, bright = 2L ) {
    way <- sqrt( stats::mahalanobis( xy, centre, cov ) / stats::qchisq( 0.95, 2 ) )[ xy[ , bright ] < centre[ bright ] ]
    inner <- 0.7
    centre.density <- sum( way < inner ) / inner^2
    if ( centre.density == 0 ) return( Inf )
    sum( way >= inner & way < 1 ) / ( 1 - inner^2 ) / centre.density
}


#' Ellipse of a bright population
#'
#' @title Bright Population Outline
#'
#' @param xy Matrix of the cells positive for the first marker, with the values
#'   of both markers.
#' @param start Logical, the cells the fit starts from.
#' @param settings List like \code{ag.bright.outline}.
#' @param bright Column of the second marker.
#'
#' @return Ellipse as a closed polygon (64 x 2 matrix), or \code{NULL} where the
#'   cells are too few or do not lie apart from the others.
#'
#' @keywords internal
outline.bright.population <- function( xy, start, settings = ag.bright.outline, bright = 2L ) {
    ok <- is.finite( rowSums( xy ) )
    xy <- unname( xy[ ok, , drop = FALSE ] )
    start <- start[ ok ]
    if ( nrow( xy ) > settings$max.events ) {
        used <- round( seq( 1, nrow( xy ), length.out = settings$max.events ) )
        xy <- xy[ used, , drop = FALSE ]
        start <- start[ used ]
    }
    if ( sum( start ) < settings$min.events ) return( NULL )
    fits <- lapply( seq( 2L, settings$components ), function( k ) fit.dim.mixture( xy, start, k, settings ) )
    fits <- fits[ lengths( fits ) > 0L ]
    if ( length( fits ) == 0L ) return( NULL )
    fit <- fits[[ which.max( vapply( fits, `[[`, numeric( 1 ), "bic" ) ) ]]
    reach <- stats::qchisq( settings$width, 2 )
    inside <- stats::mahalanobis( xy, fit$mean[[ 1L ]], fit$cov[[ 1L ]] ) < reach
    if ( !any( inside ) || mean( fit$posterior[ inside, 1L ] ) < settings$pure ) return( NULL )
    if ( outline.edge.density( xy, fit$mean[[ 1L ]], fit$cov[[ 1L ]], bright ) >= settings$edge ) return( NULL )
    angle <- seq( 0, 2 * pi, length.out = 65L )[ -65L ]
    t( fit$mean[[ 1L ]] + sqrt( reach ) * t( chol( fit$cov[[ 1L ]] ) ) %*% rbind( cos( angle ), sin( angle ) ) )
}


#' Add the ellipse of a bright population to a gate
#'
#' @title Add a Bright Outline
#'
#' @description
#' For gates with \code{gate.param$outline = "bright"} and populations that are
#' positive on both channels.  Thresholds set by hand are kept as they are.
#'
#' @param gate.def Effective gate definition.
#' @param boundary Boundary entries of the gate.
#' @param data Events of the parent.
#' @param reference Boundary entries calculated before, on all samples.  They
#'   decide whether there is an ellipse; it is kept where these events give none,
#'   as in a sample with few cells.
#'
#' @return The boundary entries; where the population lies apart, its entry has
#'   \code{outlines} with one polygon for all tissues.
#'
#' @keywords internal
add.bright.outline <- function( gate.def, boundary, data, reference = NULL ) {
    gp <- gate.def$gate.param
    if ( !identical( gp$outline, "bright" ) || length( boundary ) == 0L || is.shape.boundary( boundary ) ||
         has.value( gp$fixed.threshold.x ) || has.value( gp$fixed.threshold.y ) )
        return( boundary )
    regions <- population.regions( gate.def, boundary )
    concerned <- names( regions )[ regions == "x+y+" ]
    if ( length( concerned ) == 0L ) return( boundary )
    if ( concerned[ 1L ] %in% names( reference ) && length( reference[[ concerned[ 1L ] ]]$outlines ) == 0L ) return( boundary )
    settings <- ag.bright.outline
    if ( has.value( gp$outline.width ) ) settings$width <- as.numeric( gp$outline.width )
    bright <- gp$outline.bright %||% "y"
    above <- vapply( c( x = "x", y = "y" ), function( a ) threshold.distance( gate.def, boundary, a, data ) >= 0, logical( nrow( data ) ) )
    dim( above ) <- c( nrow( data ), 2L )
    colnames( above ) <- c( "x", "y" )
    both <- which( above[ , "x" ] & above[ , "y" ] )
    v <- data[ , axis.channel( gate.def, bright ) ]
    start <- rep( FALSE, nrow( data ) )
    start[ both ] <- v[ both ] > stats::median( v[ both ] )
    rows <- which( above[ , setdiff( c( "x", "y" ), bright ) ] )
    poly <- outline.bright.population( data[ rows, gate.channels( gate.def ), drop = FALSE ], start[ rows ], settings,
                                       match( bright, c( "x", "y" ) ) )
    for ( p in concerned )
        boundary[[ p ]]$outlines <- if ( is.null( poly ) ) reference[[ p ]]$outlines else
            list( list( tissue = ag.every.tissue, boundary = poly ) )
    boundary
}


#' Leave a population with an ellipse whole
#'
#' @title Gate Within an Outline
#'
#' @description
#' A second cut on a marker that the ellipse of the parent population was drawn
#' on (CD38 of plasmablasts, where CD20 is not stained) would only cut the ellipse
#' in two.
#'
#' @param gate.def Effective gate definition.
#' @param parent Boundary entry of the parent population.
#' @param parent.def Definition of the parent gate.
#'
#' @return The definition; for a one-marker gate on a channel of the parent's
#'   ellipse, with the threshold fixed at the lower end of the ellipse.
#'
#' @keywords internal
limit.to.outline <- function( gate.def, parent, parent.def ) {
    every <- Filter( function( o ) identical( o$tissue, ag.every.tissue ), parent$outlines )
    if ( length( every ) == 0L || !identical( gate.def$gate.type, "1dsep" ) ) return( gate.def )
    side <- match( gate.def$gate.marker.x, gate.channels( parent.def ) )
    if ( is.na( side ) ) return( gate.def )
    gate.def$gate.param[ c( "threshold.shift.x", "boundary.shape", "boundary.shape.x" ) ] <- NULL
    gate.def$gate.param$fixed.threshold.x <- min( every[[ 1L ]]$boundary[ , side ] )
    gate.def
}
