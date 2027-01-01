# genotype_gates.R
#
# Gates on markers that say where a cell comes from, not what it is:
#   CD45.1, CD45.2   the genotype in a chimera, a parabiont or a cell transfer.
#                    One of them gives a gate on one marker, both a gate on two.
#   ivCD45           an antibody injected shortly before the mouse is killed,
#                    which stains the cells in the blood vessels and few of those
#                    in the tissue.
# They do not depend on the cell type, so their thresholds are calculated once,
# on the population left by the clean-up gates, and copied to every cell type,
# where they are the last gates.  Rare cell types then need no threshold of
# their own.
#
# CD45.2 without CD45 and without CD45.1 is taken as the marker of all
# leukocytes, not as a genotype.

# Threshold of each marker: a straight one from a mixture.  Injected CD45 has
# three levels: unstained, weakly stained by antibody that reached the tissue,
# and stained in the blood.  Only the uppermost is positive.
ag.origin.markers <- list(
    CD45.1 = list( algorithm = "mixture", components = 2L, cut = "outer" ),
    CD45.2 = list( algorithm = "mixture", components = 2L, cut = "outer" ),
    ivCD45 = list( algorithm = "mixture", components = 3L, cut = "upper" )
)


#' Genotype and injected antibody channels of a panel
#'
#' @title Origin Channels
#'
#' @param stained Stained channels (\code{\link{stained.channels}}).
#'
#' @return Named character vector, marker (as in \code{ag.origin.markers}) to
#'   channel.
#'
#' @keywords internal
origin.channels <- function( stained ) {
    key <- plain.marker( names( ag.origin.markers ) )
    there <- key %in% names( stained )
    out <- stats::setNames( stained[ key[ there ] ], names( ag.origin.markers )[ there ] )
    if ( !any( c( "CD45", "CD451" ) %in% names( stained ) ) ) out <- out[ names( out ) != "CD45.2" ]
    out
}


#' Populations of the genotype and injected antibody gates
#'
#' @title Origin Populations
#'
#' @param origin Channels from \code{\link{origin.channels}}.
#'
#' @return Named character vector, population name to marker signs.
#'
#' @keywords internal
origin.populations <- function( origin ) {
    alleles <- intersect( c( "CD45.1", "CD45.2" ), names( origin ) )
    signs <- if ( length( alleles ) == 2L ) c( "CD45.1+;CD45.2-", "CD45.1-;CD45.2+", "CD45.1+;CD45.2+" )
             else if ( length( alleles ) ) paste0( alleles, c( "+", "-" ) )
             else character( 0 )
    names( signs ) <- gsub( ";", " ", signs, fixed = TRUE )
    c( signs,
       if ( "ivCD45" %in% names( origin ) ) c( `Injected CD45+` = "ivCD45+", `Injected CD45-` = "ivCD45-" ) )
}


#' Add genotype and injected antibody gates to a plan
#'
#' @title Plan Origin Gates
#'
#' @description
#' Adds the populations of \code{\link{origin.populations}} below the last
#' clean-up population of the plan and below each of its cell types.
#'
#' @param plan Gating plan.
#' @inheritParams plan.populations
#'
#' @return The plan, unchanged when the panel has none of these markers.
#'
#' @keywords internal
plan.origin.gates <- function( plan, channel.map, panel = NULL, species = "mouse" ) {
    found <- origin.populations( origin.channels( stained.channels( channel.map, panel ) ) )
    if ( length( found ) == 0L || NROW( plan ) == 0L ) return( plan )
    clean.up <- plan$cell_type %in% ag.clean.up
    helper <- plan$cell_type %in% gating.only( species )
    last <- which( clean.up )[ which.max( lengths( strsplit( plan$path[ clean.up ], plan.sep, fixed = TRUE ) ) ) ]
    at <- c( last, which( !is.na( plan$cell_type ) & !helper ) )
    rows <- lapply( at, function( i ) do.call( rbind, lapply( names( found ), function( p )
        plan.row( c( strsplit( plan$path[ i ], plan.sep, fixed = TRUE )[[ 1L ]], p ), found[[ p ]] ) ) ) )
    rbind( plan, do.call( rbind, rows ) )
}

# Populations that clean the data up, before any cell type
ag.clean.up <- c( "Cells", "Single cells", "Viable cells", "Leukocyte" )


#' Populations that only serve to gate others
#'
#' @title Gating Only
#'
#' @param species "human" or "mouse".
#'
#' @return Cell types of the database marked "gating only".
#'
#' @keywords internal
gating.only <- function( species ) {
    db <- utils::read.csv( system.file( "extdata", "cell_type_database.csv", package = "AutoGating" ),
                           encoding = "UTF-8", na.strings = character( 0 ), stringsAsFactors = FALSE )
    db$cell_type[ startsWith( db$notes, "gating only" ) & of.species( db$species, species ) ]
}


#' Marker of a genotype or injected antibody channel
#'
#' @title Origin Marker
#'
#' @param channel Channel, or \code{NULL}.
#' @param origin Channels from \code{\link{origin.channels}}.
#'
#' @return Name in \code{ag.origin.markers}, or \code{NULL}.
#'
#' @keywords internal
origin.marker <- function( channel, origin ) if ( !is.null( channel ) && channel %in% origin ) names( origin )[ match( channel, origin ) ]


#' Set the thresholds of genotype and injected antibody markers
#'
#' @title Apply Origin Rules
#'
#' @param gate.def Gate definition.
#' @param origin Channels from \code{\link{origin.channels}}.
#' @param reason Named character vector axis -> reason for its algorithm.
#'
#' @return List: \code{gate.def}, with the settings of \code{ag.origin.markers}
#'   on the axes that have one of the markers, and \code{reason}.
#'
#' @keywords internal
apply.origin.rules <- function( gate.def, origin, reason = character( 0 ) ) {
    out <- list( gate.def = gate.def, reason = reason )
    if ( length( origin ) == 0L || !( gate.type.of( gate.def ) %in% ag.threshold.types ) ) return( out )
    two <- identical( gate.def$gate.type, "2dsep" )
    gp <- gate.def$gate.param %||% list()
    for ( axis in threshold.axes( gate.def ) ) {
        marker <- origin.marker( axis.channel( gate.def, axis ), origin )
        if ( is.null( marker ) || has.value( gp[[ paste0( "fixed.threshold.", axis ) ]] ) ) next
        rule <- ag.origin.markers[[ marker ]]
        s <- if ( two ) paste0( ".", axis ) else ""
        gp[ paste0( c( "replicate.", "within.", "expected.", "borrowed.", "bright.group.", "rare.group." ), axis ) ] <- NULL
        gp[[ paste0( "mixture.components", s ) ]] <- rule$components
        gp[[ paste0( "mixture.cut", s ) ]] <- rule$cut
        gp[[ boundary.shape.key( gate.def, axis ) ]] <- "straight"
        if ( two ) gp[[ paste0( "algorithm.", axis ) ]] <- rule$algorithm else out$gate.def$algorithm <- rule$algorithm
        out$reason[[ axis ]] <- sprintf( "rule for %s", marker )
    }
    if ( two ) out$gate.def$algorithm <- gp$algorithm.x %||% gate.def$algorithm
    out$gate.def$gate.param <- gp
    out
}


#' Copy genotype and injected antibody gates from the population above
#'
#' @title Replicate Origin Gates
#'
#' @description
#' A gate whose markers are all in \code{ag.origin.markers} becomes a copy of
#' the gate on the same markers that is highest among the populations above it.
#'
#' @param gate.defs List of gate definitions.
#' @param origin Channels from \code{\link{origin.channels}}.
#'
#' @return The gate definitions.
#'
#' @keywords internal
replicate.origin.gates <- function( gate.defs, origin ) {
    if ( length( origin ) == 0L ) return( gate.defs )
    by.name <- gates.by.name( gate.defs )
    channels <- lapply( by.name, function( g ) c( g$gate.marker.x, g$gate.marker.y ) )
    ours <- names( by.name )[ vapply( by.name, function( g ) gate.type.of( g ) %in% ag.threshold.types &&
        all( channels[[ g$gate.name ]] %in% origin ), logical( 1 ) ) ]
    on <- function( g ) population.key( g$parent.gate %||% "", g$parent.popul %||% "" )
    line <- function( g ) {
        out <- character( 0 )
        while ( !is.null( g ) && has.value( g$parent.gate ) ) {
            out <- c( out, on( g ) )
            g <- by.name[[ g$parent.gate ]]
        }
        out
    }
    lapply( gate.defs, function( g ) {
        if ( !( g$gate.name %in% ours ) ) return( g )
        same <- Filter( function( n ) n != g$gate.name && identical( channels[[ n ]], channels[[ g$gate.name ]] ) &&
            all( names( g$populations ) %in% names( by.name[[ n ]]$populations ) ), ours )
        height <- match( vapply( by.name[ same ], on, character( 1 ) ), line( g )[ -1L ] )
        if ( length( same ) == 0L || all( is.na( height ) ) ) return( g )
        list( gate.name = g$gate.name, gate.number = g$gate.number, gate.type = "replicate",
              origin.gate = same[ which.max( height ) ], parent.gate = g$parent.gate, parent.popul = g$parent.popul )
    } )
}
