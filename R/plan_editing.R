# plan_editing.R
#
# Editing a gating plan (see gating_plan.R) population by population, as the
# Auto page of the app does: cell types of the database are added with the
# populations they are gated from, populations of the user's own are added
# below any population of the plan with the markers that define them, and a
# population is removed with those below it.


#' Definition of a population from its markers
#'
#' @title Marker Signs
#'
#' @param positive,negative Markers above and below their threshold.
#' @param high Markers of the brighter part of the positive cells.
#' @param dim Markers below that brighter part.
#'
#' @return Definition as in the plan's \code{gate_markers}, e.g.
#'   \code{"CD45RA-;CCR7+"}.
#'
#' @keywords internal
marker.signs <- function( positive = NULL, negative = NULL, high = NULL, dim = NULL ) {
    markers <- c( positive, negative, high, dim )
    if ( length( markers ) == 0L )
        stop( "Choose at least one marker that defines the population." )
    if ( anyDuplicated( markers ) )
        stop( sprintf( "%s is chosen twice.", markers[ anyDuplicated( markers ) ] ) )
    paste0( markers, rep( c( "+", "-", "hi", "dim" ), c( length( positive ), length( negative ), length( high ), length( dim ) ) ),
            collapse = ";" )
}


#' Add cell types to a gating plan
#'
#' @title Plan Add Populations
#'
#' @param plan Gating plan, or \code{NULL}.
#' @param populations Cell types of the database.
#' @inheritParams stained.channels
#' @param species Species of the samples: "human" or "mouse".
#'
#' @return The plan with the populations and those they are gated from;
#'   populations already in it are left as they are.
#'
#' @keywords internal
plan.add.populations <- function( plan, populations, channel.map, panel = NULL, species = "human" ) {
    if ( length( populations ) == 0L ) return( plan )
    new <- plan.populations( populations, channel.map, panel, species = species )
    plan.tree.order( rbind( plan, new[ !( new$path %in% plan$path ), , drop = FALSE ] ) )
}


#' Add a population of one's own to a gating plan
#'
#' @title Plan Add Own
#'
#' @param plan Gating plan, or \code{NULL}.
#' @param name Population name.
#' @param parent Path of the population it is gated from, "" for all events.
#' @param gate.markers Definition (\code{\link{marker.signs}}).
#'
#' @return The plan with the population.
#'
#' @keywords internal
plan.add.own <- function( plan, name, parent, gate.markers ) {
    name <- trimws( name %||% "" )
    if ( !nzchar( name ) || grepl( "/", name, fixed = TRUE ) || grepl( plan.sep, name, fixed = TRUE ) )
        stop( "A population needs a name without '/' or ' > '." )
    if ( nzchar( parent ) && !( parent %in% plan$path ) )
        stop( sprintf( "'%s' is not in the plan.", parent ) )
    row <- plan.row( c( if ( nzchar( parent ) ) strsplit( parent, plan.sep, fixed = TRUE )[[ 1L ]], name ), gate.markers )
    if ( row$path %in% plan$path )
        stop( sprintf( "The plan already has '%s' there.", name ) )
    plan.tree.order( rbind( plan, row ) )
}


#' Remove populations from a gating plan
#'
#' @title Plan Remove
#'
#' @param plan Gating plan.
#' @param paths Paths of the populations; those below them go too.
#'
#' @return The plan without them.
#'
#' @keywords internal
plan.remove <- function( plan, paths ) {
    gone <- plan$path %in% paths
    for ( p in paths )
        gone <- gone | startsWith( plan$path, paste0( p, plan.sep ) )
    plan[ !gone, , drop = FALSE ]
}


#' Plan rows as a tree
#'
#' @title Plan Tree Order
#'
#' @param plan Gating plan.
#'
#' @return The plan with each population followed by those below it, in the
#'   order they were added.
#'
#' @keywords internal
plan.tree.order <- function( plan ) {
    if ( NROW( plan ) < 2L ) return( plan )
    parent <- ifelse( grepl( plan.sep, plan$path, fixed = TRUE ), sub( "^(.*) > .*$", "\\1", plan$path ), "" )
    parent[ !( parent %in% plan$path ) ] <- ""
    visit <- function( p ) unlist( lapply( which( parent == p ), function( i ) c( i, visit( plan$path[ i ] ) ) ) )
    out <- plan[ visit( "" ), , drop = FALSE ]
    rownames( out ) <- NULL
    out
}
