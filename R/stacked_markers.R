# stacked_markers.R
#
# Panels with several markers on one fluorophore, told apart by the cells they
# are on, name all of them in the antigen, such as CD4_IgM.  The sign between
# them is the user's choice (ap$stacked.separator).  The functions that read
# markers expect "_", so the labels are brought to that form here.

ag.stacked.separator <- "_"


#' Names of markers that contain a sign
#'
#' @title Names With Punctuation
#'
#' @return Marker names of the expression and species tables with a character
#'   other than letters and digits, such as "GATA-3", "F4/80" or "TCR Va7.2",
#'   the longest first.
#'
#' @keywords internal
names.with.punctuation <- function() {
    read <- function( file ) utils::read.csv( system.file( "extdata", file, package = "AutoGating" ),
                                              encoding = "UTF-8", stringsAsFactors = FALSE )$marker
    names <- unique( unlist( lapply( c( "marker_expression.csv", "species_markers.csv" ), read ) ) )
    names <- names[ grepl( "[^A-Za-z0-9]", names ) ]
    names[ order( -nchar( names ), names ) ]
}


#' Markers of one antigen label
#'
#' @title Split Label
#'
#' @param label Antigen of a channel.
#' @param separator Sign between the markers.
#' @param names Marker names kept whole when they contain the separator
#'   (\code{\link{names.with.punctuation}}).
#'
#' @return Character vector of markers.  With "-", "GATA-3-CD23" is GATA-3 and
#'   CD23.
#'
#' @keywords internal
split.label <- function( label, separator = ag.stacked.separator, names = names.with.punctuation() ) {
    pieces <- trimws( strsplit( label, separator, fixed = TRUE )[[ 1L ]] )
    if ( length( pieces ) < 2L ) return( trimws( label ) )
    whole <- tolower( names[ grepl( separator, names, fixed = TRUE ) ] )
    out <- character( 0 )
    at <- 1L
    while ( at <= length( pieces ) ) {
        # The longest run of pieces from here that is a known name.
        to <- at
        for ( end in rev( seq_along( pieces )[ seq_along( pieces ) > at ] ) )
            if ( tolower( paste( pieces[ at:end ], collapse = separator ) ) %in% whole ) { to <- end; break }
        out <- c( out, paste( pieces[ at:to ], collapse = separator ) )
        at <- to + 1L
    }
    out[ nzchar( out ) ]
}


#' Channels with the markers they carry
#'
#' @title Stacked Markers
#'
#' @description
#' A panel can have several markers on one fluorophore when the cells they are
#' on tell them apart, such as CD4 on T cells and IgM on B cells.  Their
#' antigen names all of them, with a sign between: "CD4_IgM".  This function
#' reads such names, whichever sign is used, and returns the channel map that
#' \code{\link{plan.populations}}, \code{\link{build.gating.model}},
#' \code{\link{detect.species}} and the other functions that work from marker
#' names expect.
#'
#' \code{\link{setup.autogating}} calls it with \code{ap$stacked.separator} and
#' returns the result as \code{fcs.setup$fcs.channel.map}.
#'
#' Names of single markers that contain the sign stay whole: "PD-1" and
#' "HLA-DR" with "-", "F4/80" with "/".  They are those of the expression and
#' species tables of the package.
#'
#' @param antigens Antigens of the panel, which are also the channel names (as
#'   in \code{\link{setup.autogating}}), or a named vector or list, channel to
#'   antigen.
#' @param separator The sign written between the markers of a channel that
#'   carries several.
#'
#' @return Named character vector, channel to antigen, with the markers of a
#'   channel that carries several joined by "_".
#'
#' @seealso \code{\link{get.autogating.param}}, \code{\link{plan.populations}}
#'
#' @examples
#' stacked.markers( c( "CD3", "CD4/IgM", "F4/80" ), separator = "/" )
#'
#' @export
stacked.markers <- function( antigens, separator = "_" ) {
    check.separator( separator )
    map <- unlist( antigens )
    if ( is.null( names( map ) ) ) names( map ) <- map
    if ( separator == ag.stacked.separator || length( map ) == 0L ) return( map )
    known <- names.with.punctuation()
    out <- vapply( map, function( label ) {
        parts <- split.label( label, separator, known )
        if ( length( parts ) < 2L ) label else
            paste( gsub( ag.stacked.separator, " ", parts, fixed = TRUE ), collapse = ag.stacked.separator )
    }, character( 1L ) )
    stats::setNames( out, names( map ) )
}


# Antigen labels for comparison: lower-case letters and digits.
plain.label <- function( x ) gsub( "[^a-z0-9]", "", tolower( x ) )


# Stops unless `separator` is one piece of text without letters, digits or spaces.
check.separator <- function( separator ) {
    if ( !is.character( separator ) || length( separator ) != 1L || is.na( separator ) || !grepl( "^[^[:alnum:][:space:]]+$", separator ) )
        stop( "stacked.separator must be the sign between the markers of a channel, such as \"_\", \"/\" or \"-\".", call. = FALSE )
    invisible( separator )
}


# Channels of a panel stained with a marker: not scatter or time, and not those
# without an antigen, which go by the name of the dye.
labelled.channels <- function( panel )
    panel$antigen[ panel$type %in% c( "lineage", "activation" ) & panel$antigen != panel$dye ]


# The channel map of the channels `markers` of a panel, with the markers of
# those that carry several joined by "_".
panel.channel.map <- function( markers, panel, separator = ag.stacked.separator ) {
    map <- stats::setNames( as.character( unlist( markers ) ), unlist( markers ) )
    on <- names( map ) %in% labelled.channels( panel )
    map[ on ] <- stacked.markers( map[ on ], separator )
    map
}


# Channels of a panel that carry several markers, as "CD4 and IgM", named by
# channel.
several.markers <- function( channel.map, panel ) {
    map <- unlist( channel.map )
    parts <- strsplit( map[ names( map ) %in% labelled.channels( panel ) ], ag.stacked.separator, fixed = TRUE )
    parts <- lapply( parts, function( p ) p[ nzchar( p ) ] )
    vapply( parts[ lengths( parts ) > 1L ], paste, character( 1L ), collapse = " and " )
}
