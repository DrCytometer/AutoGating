# T cells of the mouse on scatter.  Large autofluorescent cells of tissues such as
# lung and skin look positive for CD3 and CD4; they lie higher on side scatter than
# lymphocytes.  The T cells are therefore gated in two steps, by their markers and
# then by a limit on side scatter that is placed from the T cells themselves.
#
# Settings:
#   min.events   fewest marked lymphocytes to place the limit on
#   peak         smallest peak on side scatter that counts, as a fraction of the
#                highest: lymphocytes are the lowest of these peaks
#   spreads      distance of the limit from the peak, in spreads of the cells
#                below the peak, where no larger cells are mixed in
ag.lymphocyte <- list(
    min.events = 100L,
    peak       = 0.1,
    spreads    = 4
)


#' Gate the T cells on scatter as well
#'
#' @title Plan Lymphocyte Gate
#'
#' @param plan Plan (\code{\link{plan.populations}}).
#' @param channel.map Named list channel -> marker name.
#'
#' @return The plan with the T cells in two steps: a population named by the
#'   markers of T cells, and in it "T cell" with the definition
#'   "scatter:lymphocytes".  Unchanged without T cells or without the area
#'   channels of forward and side scatter.
#'
#' @keywords internal
plan.lymphocyte.gate <- function( plan, channel.map ) {
    channels <- names( channel.map ) %||% unlist( channel.map )
    at <- which( plan$cell_type %in% "T cell" )[ 1L ]
    if ( is.na( at ) || !any( grepl( "^FSC.*A$", channels ) ) || !any( grepl( "^SSC.*A$", channels ) ) ||
         grepl( "^(scatter:|not |any |same)", plan$gate_markers[ at ] %||% "same" ) )
        return( plan )
    names.of <- strsplit( plan$path, plan.sep, fixed = TRUE )
    t.cell <- names.of[[ at ]]
    n <- length( t.cell )
    by.marker <- c( t.cell[ -n ], gsub( ";", "", plan$gate_markers[ at ], fixed = TRUE ) )
    below <- vapply( names.of, function( p ) length( p ) >= n && identical( p[ seq_len( n ) ], t.cell ), logical( 1 ) )
    row <- plan.row( by.marker, plan$gate_markers[ at ] )
    plan$gate_markers[ at ] <- "scatter:lymphocytes"
    plan$note[ at ] <- "on side scatter, without autofluorescent cells"
    plan$path[ below ] <- vapply( names.of[ below ], function( p )
        paste( c( by.marker, p[ n:length( p ) ] ), collapse = plan.sep ), character( 1 ) )
    rbind( plan[ seq_len( at - 1L ), ], row, plan[ at:nrow( plan ), ] )
}


#' Side scatter limit of lymphocytes
#'
#' @title Lymphocyte Limit
#'
#' @param side Side scatter of lymphocytes, in which larger cells may be mixed.
#'
#' @return The limit: \code{ag.lymphocyte$spreads} times the spread of the cells
#'   below the lowest peak, above that peak.
#'
#' @keywords internal
lymphocyte.limit <- function( side ) {
    k <- kde.grid( side[ side <= stats::quantile( side, 0.99, names = FALSE ) ] )
    peaks <- find.peaks( k$density )
    peaks <- peaks[ k$density[ peaks ] > ag.lymphocyte$peak * max( k$density ) ]
    peak <- k$grid[ c( peaks, which.max( k$density ) )[ 1L ] ]
    lower <- side[ side < peak ]
    peak + ag.lymphocyte$spreads * sqrt( mean( ( lower - peak )^2 ) )
}


#' Lymphocyte gate boundary
#'
#' @title Lymphocyte Gate Boundary
#'
#' @description
#' All events below \code{\link{lymphocyte.limit}} on side scatter.  The limit is
#' set on the lymphocytes that carry a landmark marker and none of other lineages
#' (\code{\link{landmark.cells}}, with the channels in
#' \code{gate.param$landmarks}), or on all events of the gate where these are not
#' measured or too few.
#'
#' @inheritParams calculate.gate
#' @param pops Populations (\code{\link{free.populations}}).
#'
#' @return Named list of boundary entries (\code{\link{free.entries}}).
#'
#' @keywords internal
calc.lymphocytes <- function( data, gate.def, ctx, pops ) {
    scatter <- c( gate.def$gate.marker.x, gate.def$gate.marker.y )
    data <- data[ is.finite( rowSums( data[ , scatter, drop = FALSE ] ) ), , drop = FALSE ]
    if ( nrow( data ) < ag.defaults$min.events )
        return( list() )
    side <- data[ , scatter[ 2L ] ]
    channels <- gate.def$gate.param$landmarks
    marked <- rep( FALSE, nrow( data ) )
    if ( !is.null( channels ) && all( unlist( channels ) %in% colnames( data ) ) ) {
        cells <- landmark.cells( data, scatter, channels, ctx$transforms )
        marked <- cells$landmarks[[ cells$roles[[ "lymphoid" ]] ]]
    }
    if ( sum( marked ) < ag.lymphocyte$min.events ) {
        ctx$notes <- c( ctx$notes, "too few marked lymphocytes; the limit was set on all cells of the gate" )
        marked[] <- TRUE
    }
    span <- apply( data[ , scatter, drop = FALSE ], 2L, range )
    span <- span + rep( apply( span, 2L, diff ), each = 2L ) * c( -0.05, 0.05 )
    free.entries( list(
        boundary = rect.polygon( span[ 1L, 1L ], span[ 2L, 1L ], span[ 1L, 2L ], min( lymphocyte.limit( side[ marked ] ), span[ 2L, 2L ] ) ),
        threshold.x = NA_real_, threshold.y = NA_real_, region = "inside" ), pops )
}
