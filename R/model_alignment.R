# model_alignment.R
#
# Matching the channels of a saved gating model to the panel of another
# experiment, as Honeychrome does when it loads a model: a labelled channel
# is matched on its antigen first (the same channel carrying it, else the
# one other channel that does), then on the channel name, then on the
# closest antigen name; scatter channels are matched on their name.


#' Match the channels of a model to a panel
#'
#' @title Align Model Channels
#'
#' @param model Gating model read without a panel
#'   (\code{\link{read.agmodel}}).
#' @param panel Panel \code{data.frame} (dye, antigen, type).
#'
#' @return \code{data.frame}, one row per channel used by a gate: channel and
#'   antigen in the model, \code{match} (antigen of the panel, \code{NA} when
#'   none), \code{method} ("exact", "antigen", "ambiguous", "channel",
#'   "fuzzy" or \code{NA}) and \code{note}.
#'
#' @keywords internal
align.model.channels <- function( model, panel ) {
    defs <- model$gate.definitions
    by.name <- gates.by.name( defs )
    used <- unique( unlist( lapply( ordered.gate.defs( defs ), function( g ) {
        drawn <- g$template.original
        c( referenced.channels( effective.gate.def( g, by.name ) ),
           if ( is.shape.boundary( drawn ) ) unlist( drawn[[ 1L ]]$shape.channels ) )
    } ) ) )
    used <- used[ !is.na( used ) & nzchar( used ) ]
    db <- autospectral.database( "marker_database.csv" )
    plain <- function( x ) tolower( gsub( "[[:space:]_./|,;+-]+", "", x ) )
    key <- function( x ) {
        m <- if ( is.null( db ) ) "" else unname( unlist( match.markers( x, db, verbose = FALSE ) ) )[ 1L ]
        plain( if ( is.null( m ) || is.na( m ) || !nzchar( m ) ) x else m )
    }
    labelled <- panel$antigen != panel$dye
    panel.keys <- ifelse( labelled, vapply( panel$antigen, key, character( 1 ) ), NA_character_ )
    closest <- function( x, pool ) {
        if ( length( pool ) == 0L ) return( NA_integer_ )
        near <- 1 - c( utils::adist( x, pool ) ) / pmax( nchar( x ), nchar( pool ) )
        if ( isTRUE( max( near, na.rm = TRUE ) >= 0.8 ) ) which.max( near ) else NA_integer_
    }
    rows <- lapply( used, function( ch ) {
        antigen <- as.character( model$channel.map[[ ch ]] %||% "" )
        at <- match( ch, panel$dye )
        if ( is.na( at ) ) at <- match( ch, panel$antigen )
        i <- NA_integer_
        method <- NA_character_
        note <- "No channel found."
        if ( nzchar( antigen ) && antigen != ch ) {
            on <- which( panel.keys %in% key( antigen ) )
            if ( !is.na( at ) && at %in% on ) {
                i <- at; method <- "exact"; note <- "Same channel and antigen."
            } else if ( length( on ) ) {
                i <- on[ 1L ]
                method <- if ( length( on ) == 1L ) "antigen" else "ambiguous"
                note <- if ( length( on ) == 1L ) sprintf( "The antigen is on %s here.", panel$dye[ i ] )
                    else sprintf( "Check: the antigen is on more than one channel (%s).", paste( panel$dye[ on ], collapse = ", " ) )
            } else if ( !is.na( at ) ) {
                i <- at; method <- "channel"
                note <- sprintf( "Check: the channel carries %s here.", panel$antigen[ at ] )
            } else {
                near <- closest( key( antigen ), ifelse( is.na( panel.keys ), "", panel.keys ) )
                if ( !is.na( near ) ) { i <- near; method <- "fuzzy"; note <- "Check: closest name only." }
            }
        } else if ( !is.na( at ) ) {
            i <- at; method <- "exact"; note <- "Same channel."
        } else {
            near <- closest( ch, panel$dye )
            if ( !is.na( near ) ) { i <- near; method <- "fuzzy"; note <- "Check: closest name only." }
        }
        data.frame( channel = ch, antigen = antigen, match = if ( is.na( i ) ) NA_character_ else panel$antigen[ i ],
                    method = method, note = note, stringsAsFactors = FALSE )
    } )
    if ( length( rows ) ) return( do.call( rbind, rows ) )
    data.frame( channel = character( 0 ), antigen = character( 0 ), match = character( 0 ), method = character( 0 ),
                note = character( 0 ), stringsAsFactors = FALSE )
}


#' Apply a channel match to a model
#'
#' @title Apply Model Alignment
#'
#' @param model Gating model read without a panel.
#' @param match Named character vector, model channel -> antigen of the
#'   panel; \code{NA} removes the gates on the channel and those below them.
#' @param panel Panel \code{data.frame} (dye, antigen, type).
#'
#' @return List with the \code{model}, its channels named by the panel's
#'   antigens, \code{removed} (gates) and \code{broken} (remaining gates that
#'   take their threshold from a removed one).
#'
#' @keywords internal
apply.model.alignment <- function( model, match, panel ) {
    kept <- match[ !is.na( match ) ]
    if ( anyDuplicated( kept ) )
        stop( sprintf( "%s is chosen for more than one channel of the model.", kept[ anyDuplicated( kept ) ] ) )
    removed <- character( 0 )
    off <- names( match )[ is.na( match ) ]
    repeat {
        by.name <- gates.by.name( model$gate.definitions )
        hit <- Filter( function( g ) any( referenced.channels( effective.gate.def( g, by.name ) ) %in% off ),
                       model$gate.definitions )
        if ( length( hit ) == 0L ) break
        dropped <- drop.gate( model, hit[[ 1L ]]$gate.name )
        model <- dropped$model
        removed <- c( removed, dropped$removed )
    }
    broken <- vapply( Filter( function( g ) any( gate.dependencies( g ) %in% removed ), model$gate.definitions ),
                      function( g ) g$gate.name, character( 1 ) )

    # Channels no gate uses follow the panel when it has them, and go otherwise.
    others <- setdiff( model.channels( model ), names( match ) )
    to <- panel$antigen[ match( others, panel$dye ) ]
    to[ is.na( to ) & others %in% panel$antigen ] <- others[ is.na( to ) & others %in% panel$antigen ]
    to[ to %in% kept | duplicated( to ) ] <- NA
    gone <- c( others[ is.na( to ) ], off )
    model$transforms <- model$transforms[ setdiff( names( model$transforms ), gone ) ]
    model$channel.map <- model$channel.map[ setdiff( names( model$channel.map ), gone ) ]
    model <- rename.model.channels( model, c( kept, stats::setNames( to, others )[ !is.na( to ) ] ) )
    model$channel.map[ intersect( names( model$channel.map ), panel$antigen ) ] <-
        as.list( intersect( names( model$channel.map ), panel$antigen ) )
    list( model = model, removed = removed, broken = broken )
}
