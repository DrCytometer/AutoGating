# Outline of cells with little CD45.  In macrophages of the mouse with little CD45
# the CD45 signal rises with CD11b, so they form a tilted ellipse, which a
# threshold on CD45 cuts off or fills up with other cells.  The cells between the
# two thresholds of the gate are the start of a mixture of normal distributions in
# both markers; its first component gives the ellipse.
#
# The brightness of CD45 differs between tissues, as the number of cells per
# antibody does, so each tissue has its own ellipse.  The shape is hard to tell from
# the few such cells of one tissue; it is therefore held near a common shape, and
# the centre is free.  Where the cells do not form a population of their own (lung,
# spleen, blood) there is no ellipse, and the thresholds of the gate hold.
#
# Settings (display scale):
#   width        share of the population inside the ellipse; larger is wider.  It
#                leaves room for samples whose cells are a little brighter or
#                dimmer than those of the others.  A gate's
#                gate.param$outline.width is used instead where it is set
#   min.events   fewest cells between the thresholds
#   max.events   most cells of a tissue used for the fit
#   components   most components of the mixture
#   spread       common shape: standard deviations of CD11b and CD45
#   correlation  common shape: correlation of the two
#   weight       number of cells that the common shape counts for
#   noise        share of cells spread evenly at the start of the fit
#   pure         the cells are a population of their own when the first component
#                accounts for at least this share of the cells in its core,
#   core         the ellipse that holds this share of it,
#   holds        and for this share of the cells between the thresholds
#   twin         components centred inside the ellipse that holds this share of the
#                first one are counted with it
ag.outline <- list(
    width       = 0.98,
    min.events  = 50L,
    max.events  = 5000L,
    components  = 4L,
    spread      = c( 0.036, 0.033 ),
    correlation = 0.62,
    weight      = 200,
    noise       = 0.02,
    pure        = 0.7,
    core        = 0.95,
    twin        = 0.5,
    holds       = 0.4
)


#' Logarithm of the normal density in two dimensions
#'
#' @title Log Normal Density
#'
#' @param xy Matrix with two columns.
#' @param mean,cov Mean and covariance.
#'
#' @return Numeric vector.
#'
#' @keywords internal
bivariate.log.density <- function( xy, mean, cov ) {
    -( stats::mahalanobis( xy, mean, cov ) + log( det( cov ) ) ) / 2 - log( 2 * pi )
}


#' Mixture of a dim population and others
#'
#' @title Dim Population Mixture
#'
#' @param xy Matrix of the cells positive on the first channel, with the values
#'   of both channels.
#' @param low Logical, the cells the dim population is looked for in.
#' @param n.components Number of components, the dim one included.
#' @param settings List like \code{ag.outline}.
#'
#' @return List with \code{weight}, \code{mean} and \code{cov} of the components,
#'   the dim one first, \code{posterior} (cells x components) and \code{bic}, or
#'   \code{NULL} where a component runs empty.
#'
#' @keywords internal
fit.dim.mixture <- function( xy, low, n.components, settings = ag.outline ) {
    n <- nrow( xy )
    k <- n.components
    s <- settings$spread
    common <- diag( s^2 )
    common[ 1L, 2L ] <- common[ 2L, 1L ] <- prod( s ) * settings$correlation
    others <- which( !low )
    if ( length( others ) < 10L * ( k - 1L ) ) return( NULL )
    start <- rep( 1L, n )
    if ( k > 2L ) {
        by.x <- others[ order( xy[ others, 1L ] ) ]
        centers <- xy[ by.x[ round( ( seq_len( k - 1L ) - 0.5 ) / ( k - 1L ) * length( others ) ) ], , drop = FALSE ]
        if ( anyDuplicated( centers ) ) return( NULL )
        start[ others ] <- 1L + suppressWarnings( stats::kmeans( xy[ others, ], centers, iter.max = 50L ) )$cluster
    } else start[ others ] <- 2L
    p <- matrix( 0.1 / k, n, k )
    p[ cbind( seq_len( n ), start ) ] <- p[ cbind( seq_len( n ), start ) ] + 0.9
    p <- cbind( p * ( 1 - settings$noise ), settings$noise )
    flat <- -sum( log( apply( xy, 2L, function( v ) diff( range( v ) ) ) ) )
    last <- -Inf
    for ( i in seq_len( 200L ) ) {
        size <- colSums( p )
        if ( any( size[ seq_len( k ) ] < 5 ) ) return( NULL )
        means <- lapply( seq_len( k ), function( j ) colSums( p[ , j ] * xy ) / size[ j ] )
        covs <- lapply( seq_len( k ), function( j ) {
            scatter <- crossprod( sweep( xy, 2L, means[[ j ]] ) * sqrt( p[ , j ] ) )
            if ( j == 1L ) ( scatter + settings$weight * common ) / ( size[ j ] + settings$weight )
            else scatter / size[ j ] + diag( 1e-5, 2L )
        } )
        logs <- cbind( vapply( seq_len( k ), function( j )
            log( size[ j ] / n ) + bivariate.log.density( xy, means[[ j ]], covs[[ j ]] ), numeric( n ) ), log( size[ k + 1L ] / n ) + flat )
        top <- do.call( pmax, as.data.frame( logs ) )
        each <- top + log( rowSums( exp( logs - top ) ) )
        p <- exp( logs - each )
        total <- sum( each )
        if ( i > 5L && abs( total - last ) < 1e-6 * abs( total ) ) break
        last <- total
    }
    list( weight = size / n, mean = means, cov = covs, posterior = p, bic = 2 * total - 6 * k * log( n ) )
}


#' Outline of a dim population
#'
#' @title Dim Population Outline
#'
#' @inheritParams fit.dim.mixture
#'
#' @return Ellipse as a closed polygon (64 x 2 matrix), or \code{NULL} where the
#'   cells are too few or no population of their own (\code{ag.outline}).
#'
#' @keywords internal
outline.dim.population <- function( xy, low, settings = ag.outline ) {
    ok <- is.finite( rowSums( xy ) )
    xy <- unname( xy[ ok, , drop = FALSE ] )
    low <- low[ ok ]
    if ( nrow( xy ) > settings$max.events ) {
        used <- round( seq( 1, nrow( xy ), length.out = settings$max.events ) )
        xy <- xy[ used, , drop = FALSE ]
        low <- low[ used ]
    }
    if ( sum( low ) < settings$min.events ) return( NULL )
    fits <- lapply( seq( 2L, settings$components ), function( k ) fit.dim.mixture( xy, low, k, settings ) )
    fits <- fits[ lengths( fits ) > 0L ]
    if ( length( fits ) == 0L ) return( NULL )
    fit <- fits[[ which.max( vapply( fits, `[[`, numeric( 1 ), "bic" ) ) ]]
    reach <- stats::qchisq( settings$width, 2 )
    inside <- stats::mahalanobis( xy, fit$mean[[ 1L ]], fit$cov[[ 1L ]] ) < stats::qchisq( settings$core, 2 )
    # A second component in the middle of the first describes the same population.
    others <- seq_along( fit$mean )[ -1L ]
    twin <- vapply( fit$mean[ others ], function( m )
        stats::mahalanobis( m, fit$mean[[ 1L ]], fit$cov[[ 1L ]] ) < stats::qchisq( settings$twin, 2 ), logical( 1 ) )
    of.population <- rowSums( fit$posterior[ , c( 1L, others[ twin ] ), drop = FALSE ] )
    dim.cells <- of.population + fit$posterior[ , ncol( fit$posterior ) ]
    if ( !any( inside ) || mean( dim.cells[ inside ] ) < settings$pure ||
         mean( of.population[ low ] ) < settings$holds )
        return( NULL )
    angle <- seq( 0, 2 * pi, length.out = 65L )[ -65L ]
    t( fit$mean[[ 1L ]] + sqrt( reach ) * t( chol( fit$cov[[ 1L ]] ) ) %*% rbind( cos( angle ), sin( angle ) ) )
}


#' Outlines of a dim population in each tissue
#'
#' @title Tissue Outlines
#'
#' @description
#' For gates with \code{gate.param$outline = "ellipse"} and populations that are
#' positive on the first channel and dim on the second: the ellipse of these
#' cells (\code{\link{outline.dim.population}}) in every tissue where they form a
#' population of their own.  Blood has none, as tissue macrophages do not
#' circulate.  A threshold set by hand on the second channel, or another
#' algorithm than the cut between separate populations, is kept as it is.
#'
#' @param gate.def Effective gate definition.
#' @param boundary Boundary entries of the gate.
#' @param data Events of the parent.
#' @param tissue Tissue of each event as in \code{\link{sample.tissue}}, or
#'   \code{NULL}.
#' @param reference Boundary entries calculated before, whose outlines are kept
#'   for tissues without a new one.
#'
#' @return The boundary entries; those concerned have \code{outlines}, a list with
#'   \code{tissue} and \code{boundary} (polygon on the channels of the gate) for
#'   each tissue.
#'
#' @keywords internal
add.tissue.outlines <- function( gate.def, boundary, data, tissue = NULL, reference = NULL ) {
    gp <- gate.def$gate.param
    if ( !identical( gp$outline, "ellipse" ) || !identical( gp$mixture.cut.y, "separate" ) ||
         has.value( gp$fixed.threshold.y ) || length( boundary ) == 0L || is.shape.boundary( boundary ) ||
         !identical( gate.type.of( gate.def ), "2dsep" ) )
        return( boundary )
    regions <- population.regions( gate.def, boundary )
    concerned <- names( regions )[ regions == "x+y-" ]
    first <- boundary[[ 1L ]]
    if ( length( concerned ) == 0L || !has.value( first$threshold.x ) || !has.value( first$threshold.y ) )
        return( boundary )
    settings <- ag.outline
    if ( has.value( gp$outline.width ) ) settings$width <- as.numeric( gp$outline.width )
    xy <- data[ , gate.channels( gate.def ), drop = FALSE ]
    if ( length( tissue ) != nrow( xy ) ) tissue <- rep( "", nrow( xy ) )
    on <- function( axis, along ) {
        knots <- entry.curve( first, axis )
        if ( is.null( knots ) ) first[[ paste0( "threshold.", axis ) ]] else curve.values( knots, along )
    }
    positive <- xy[ , 1L ] >= on( "x", xy[ , 2L ] )
    low <- xy[ , 2L ] < on( "y", xy[ , 1L ] )
    outlines <- list()
    for ( t in setdiff( unique( tissue ), "Blood" ) ) {
        rows <- which( positive & tissue == t )
        poly <- outline.dim.population( xy[ rows, , drop = FALSE ], low[ rows ], settings )
        if ( !is.null( poly ) ) outlines[[ length( outlines ) + 1L ]] <- list( tissue = t, boundary = poly )
    }
    found <- vapply( outlines, `[[`, character( 1 ), "tissue" )
    known <- unlist( lapply( unname( reference[ names( reference ) %in% concerned[ 1L ] ] ), `[[`, "outlines" ), recursive = FALSE )
    outlines <- c( outlines, Filter( function( o ) !( o$tissue %in% found ), known ) )
    for ( p in concerned ) boundary[[ p ]]$outlines <- if ( length( outlines ) ) outlines
    boundary
}


#' Apply the outlines of a tissue
#'
#' @title Outline Masks
#'
#' @param masks Named list of logical vectors (\code{\link{population.masks}}).
#' @param boundary Boundary entries.
#' @param x,y Values of the events on the channels of the gate.
#' @param tissue Tissue of each event, or one for all.
#'
#' @return The masks; events of a tissue with an outline are inside where the
#'   outline holds them.  An outline for all tissues (\code{ag.every.tissue}) holds
#'   for the events of tissues without one of their own.
#'
#' @keywords internal
outline.masks <- function( masks, boundary, x, y, tissue ) {
    if ( length( tissue ) == 1L ) tissue <- rep( tissue, length( x ) )
    if ( length( tissue ) != length( x ) ) tissue <- rep( "", length( x ) )
    for ( p in names( masks ) ) for ( o in boundary[[ p ]]$outlines ) {
        own <- vapply( boundary[[ p ]]$outlines, `[[`, character( 1 ), "tissue" )
        rows <- which( if ( o$tissue == ag.every.tissue ) !( tissue %in% own ) else tissue == o$tissue )
        masks[[ p ]][ rows ] <- inside.polygon( x[ rows ], y[ rows ], o$boundary )
    }
    masks
}
