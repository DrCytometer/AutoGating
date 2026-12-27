# enrichment_library.R
#
# The immune state library of the enrichment analysis (enrichment.R) and how
# its rows are matched to the features of a gating model, as in Honeychrome
# Automated Gating.
#
# Library (inst/extdata/immune_state_library.csv, or the user's own CSV).  An
# immune state is a list of rows.  Each names a cell type, a feature of it
# (feature_kind "Abund": its abundance; "Marker": the expression of `marker`
# on it) and the direction, UP or DOWN, the feature moves when the state is
# gained.  Rows carry the species they hold for.
#
# Cell types (inst/extdata/immune_state_cell_types.csv).  The names a library
# may use, each with its lineage and the population names that denote it.
#
# Populations are of three kinds:
#   positivity  a marker with a positive sign ("PD1+"), read as the fraction
#               of the parent positive for the marker: the one population of
#               a 1dsep gate, the positive half of a 1dsep pair on one
#               marker, or two quadrants of a 2dsep gate on the positive side
#               of one axis
#   complement  the negative half of such a pair when nothing is gated from
#               it; it mirrors the positive half and is not used
#   phenotype   every other population; only these are cell types
#
# A library cell type matches the population mapped to it, never those below
# it.  Rows for CD4 or CD8 Tconv use all CD4 or CD8 T cells when the model
# does not separate Tregs.


state.library.columns <- c( "immune_state", "description", "cell_type", "feature_kind", "marker", "direction",
                            "weight", "gene_mapping", "species", "source_model", "citation", "curation_status",
                            "library_version" )
state.library.required <- c( "immune_state", "cell_type", "feature_kind", "marker", "direction" )
cell.type.fallback <- c( `CD4 Tconv` = "CD4 T cell", `CD8 Tconv` = "CD8 T cell" )
positivity.label <- "^(\\S+?)(\\+|-|hi|lo|dim|bright)$"
positive.signs <- c( "+", "hi", "bright" )


#' Database name of a marker
#'
#' @title Canonical Marker
#'
#' @param x Character vector.
#'
#' @return The name in AutoSpectral's marker database of each marker, found
#'   by name or synonym whatever its punctuation and case; \code{NA} when it
#'   is not there.
#'
#' @keywords internal
canonical.marker <- function( x ) {
    db <- autospectral.database( "marker_database.csv" )
    if ( is.null( db ) )
        stop( "The installed AutoSpectral has no marker database (marker_database.csv); install AutoSpectral again.", call. = FALSE )
    names <- unlist( db[ , grepl( "^(marker$|synonym)", names( db ) ) ], use.names = FALSE )
    key <- plain.marker( ifelse( is.na( names ), "", names ) )
    hit <- match( plain.marker( x ), key )
    hit[ !nzchar( plain.marker( x ) ) | is.na( x ) ] <- NA
    rep( db$marker, length.out = length( names ) )[ hit ]
}


#' Comparable form of a population name
#'
#' @title Plain Population
#'
#' @param x Character vector.
#'
#' @return Lower case, single spaces, without accents on "naive".
#'
#' @keywords internal
plain.population <- function( x )
    tolower( trimws( gsub( "\\s+", " ", gsub( "\u00ef", "i", gsub( "\u00cf", "I", x ) ) ) ) )


#' Cell types of the immune state library
#'
#' @title Enrichment Cell Types
#'
#' @return Data frame with \code{cell_type}, \code{lineage} and
#'   \code{synonyms} (separated by ";").
#'
#' @seealso \code{\link{enrichment.library}}
#'
#' @export
enrichment.cell.types <- function()
    utils::read.csv( system.file( "extdata", "immune_state_cell_types.csv", package = "AutoGating" ),
                     encoding = "UTF-8", na.strings = character( 0 ), stringsAsFactors = FALSE )


#' Names that denote each cell type
#'
#' @title Cell Type Names
#'
#' @param cell.types Data frame as \code{\link{enrichment.cell.types}}
#'   returns.
#'
#' @return Data frame with \code{name} (plain), \code{cell_type} and
#'   \code{lineage}, one row per name.
#'
#' @keywords internal
cell.type.names <- function( cell.types ) {
    names <- Map( function( type, syn ) c( type, strsplit( syn, ";", fixed = TRUE )[[ 1L ]] ),
                  cell.types$cell_type, cell.types$synonyms )
    at <- rep( seq_along( names ), lengths( names ) )
    out <- data.frame( name = plain.population( unlist( names, use.names = FALSE ) ), cell_type = cell.types$cell_type[ at ],
                       lineage = trimws( cell.types$lineage[ at ] ), stringsAsFactors = FALSE )
    out[ nzchar( out$name ), , drop = FALSE ]
}


#' Immune state library
#'
#' @title Enrichment Library
#'
#' @description
#' Reads an immune state library: lists of features (the abundance of a cell
#' type, or a marker on it) that move together when an immune state is gained.
#' The library that comes with the package is shared with Honeychrome and is a
#' draft: its rows carry citations but have not been reviewed.
#'
#' Rows are left out, with a message, when a required field is missing or not
#' recognised, when their marker is not in AutoSpectral's marker database, or
#' when they repeat an earlier row.
#'
#' @param species "human" or "mouse"; rows for the other species are left out.
#' @param file CSV with at least the columns \code{immune_state},
#'   \code{cell_type}, \code{feature_kind} ("Abund" or "Marker"),
#'   \code{marker} and \code{direction} ("UP" or "DOWN"); a \code{species}
#'   may be "human", "mouse", "both" or empty.
#'
#' @return Data frame with the library's columns, cell types and markers under
#'   their database names.
#'
#' @seealso \code{\link{immune.state.enrichment}}
#'
#' @examples
#' unique( enrichment.library( "mouse" )$immune_state )
#'
#' @export
enrichment.library <- function( species = "human",
                                file = system.file( "extdata", "immune_state_library.csv", package = "AutoGating" ) ) {
    species <- match.arg( species, c( "human", "mouse" ) )
    lib <- utils::read.csv( file, colClasses = "character", na.strings = character( 0 ), check.names = FALSE,
                            encoding = "UTF-8" )
    names( lib ) <- trimws( names( lib ) )
    missing <- setdiff( state.library.required, names( lib ) )
    if ( length( missing ) )
        stop( sprintf( "The library %s has no column %s.", basename( file ), paste( missing, collapse = ", " ) ) )
    lib[ setdiff( state.library.columns, names( lib ) ) ] <- rep( "", nrow( lib ) )
    lib <- lib[ state.library.columns ]
    lib[] <- lapply( lib, trimws )
    line <- seq_len( nrow( lib ) ) + 1L

    keep <- tolower( lib$species ) %in% c( "", "both", species )
    lib <- lib[ keep, , drop = FALSE ]
    line <- line[ keep ]
    types <- cell.type.names( enrichment.cell.types() )
    cell <- types$cell_type[ match( plain.population( lib$cell_type ), types$name ) ]
    marker <- ifelse( lib$feature_kind == "Marker", canonical.marker( lib$marker ), "" )
    problem <- rep( "", nrow( lib ) )
    says <- function( wrong, text ) problem <<- ifelse( !nzchar( problem ) & wrong, text, problem )
    says( !nzchar( lib$immune_state ), "it has no immune_state" )
    says( !( lib$feature_kind %in% c( "Abund", "Marker" ) ), "feature_kind must be Abund or Marker" )
    says( !( lib$direction %in% c( "UP", "DOWN" ) ), "direction must be UP or DOWN" )
    says( is.na( cell ), sprintf( "'%s' is not a known cell type", lib$cell_type ) )
    says( is.na( marker ), sprintf( "'%s' is not in the marker database", lib$marker ) )
    says( lib$feature_kind == "Abund" & nzchar( lib$marker ), "an Abund row cannot name a marker" )
    ok <- !nzchar( problem )
    repeats <- duplicated( data.frame( lib$immune_state, cell, lib$feature_kind, marker, ifelse( ok, 0L, line ) ) )
    says( ok & repeats, "it repeats an earlier row" )
    for ( i in which( nzchar( problem ) ) )
        message( sprintf( "Row %d of %s (%s) left out: %s.", line[ i ], basename( file ), lib$immune_state[ i ], problem[ i ] ) )
    lib$cell_type <- cell
    lib$marker <- marker
    lib <- lib[ !nzchar( problem ), , drop = FALSE ]
    if ( nrow( lib ) == 0L )
        stop( sprintf( "The library %s has no usable rows for %s.", basename( file ), species ) )
    rownames( lib ) <- NULL
    lib
}


#' Kind of every population
#'
#' @title Population Kinds
#'
#' @param gate.defs List of gate definitions.
#'
#' @return Data frame in hierarchy order with key, population, label, parent
#'   (key, or "root"), depth, kind (see the header of
#'   \code{enrichment_library.R}) and, for positivity populations, marker and
#'   channel; row names are the keys.
#'
#' @keywords internal
population.kinds <- function( gate.defs ) {
    ordered <- ordered.gate.defs( gate.defs )
    by.name <- gates.by.name( gate.defs )
    parent.of <- function( g ) if ( has.value( g$parent.gate ) ) population.key( g$parent.gate, g$parent.popul ) else "root"
    gated.from <- vapply( ordered, parent.of, "" )
    labels.of <- function( e ) vapply( names( e$populations ), function( p ) {
        l <- e$populations[[ p ]][[ "label" ]]
        if ( has.value( l ) ) l else p
    }, "" )
    stem <- function( label ) sub( positivity.label, "\\1", trimws( label ), perl = TRUE )
    stems <- unique( stem( unlist( lapply( gate.defs, labels.of ) ) ) )
    known <- stats::setNames( canonical.marker( stems ), stems )
    rows <- list()
    depth <- integer( 0 )
    for ( g in ordered ) {
        e <- effective.gate.def( g, by.name )
        parent <- parent.of( g )
        pops <- names( e$populations )
        if ( length( pops ) == 0L ) next
        keys <- population.key( g$gate.name, pops )
        label <- labels.of( e )
        plain <- trimws( label )
        signed <- grepl( positivity.label, plain, perl = TRUE )
        marker <- ifelse( !signed, "", ifelse( is.na( known[ stem( label ) ] ), stem( label ), known[ stem( label ) ] ) )
        positive <- signed & sub( positivity.label, "\\2", plain, perl = TRUE ) %in% positive.signs
        kind <- rep( "phenotype", length( pops ) )
        channel <- rep( "", length( pops ) )
        if ( identical( e$gate.type, "1dsep" ) ) {
            pair <- length( pops ) == 2L && all( signed ) && marker[ 1L ] == marker[ 2L ] && sum( positive ) == 1L
            if ( pair ) {
                kind[ positive ] <- "positivity"
                kind[ !positive & !( keys %in% gated.from ) ] <- "complement"
            } else if ( length( pops ) == 1L && signed ) kind <- "positivity"
            channel[ kind == "positivity" ] <- e$gate.marker.x %||% ""
        } else if ( identical( e$gate.type, "2dsep" ) ) {
            for ( i in which( positive ) ) {
                q <- region.quadrants( e$populations[[ i ]]$region %||% "" )
                axis <- if ( length( q ) != 2L ) NULL else if ( all( substr( q, 2L, 2L ) == "+" ) ) "x" else
                    if ( all( substr( q, 4L, 4L ) == "+" ) ) "y"
                if ( is.null( axis ) ) next
                kind[ i ] <- "positivity"
                channel[ i ] <- e[[ paste0( "gate.marker.", axis ) ]] %||% ""
            }
        }
        d <- if ( parent %in% names( depth ) ) depth[[ parent ]] + 1L else 0L
        depth[ keys ] <- d
        rows[[ length( rows ) + 1L ]] <- data.frame( key = keys, population = pops, label = unname( label ), parent = parent,
            depth = d, kind = kind, marker = ifelse( kind == "positivity", marker, "" ), channel = channel,
            stringsAsFactors = FALSE )
    }
    out <- if ( length( rows ) ) do.call( rbind, rows ) else
        data.frame( key = character( 0 ), population = character( 0 ), label = character( 0 ), parent = character( 0 ),
                    depth = integer( 0 ), kind = character( 0 ), marker = character( 0 ), channel = character( 0 ) )
    rownames( out ) <- out$key
    out
}


#' Populations above and below one
#'
#' @title Lines of Descent
#'
#' @param kinds Table of \code{\link{population.kinds}}.
#' @param key Population key.
#'
#' @return Keys: the ancestors, nearest first, or every population below.
#'
#' @name lines.of.descent
#' @keywords internal
ancestor.keys <- function( kinds, key ) {
    out <- character( 0 )
    at <- kinds[ key, "parent" ]
    while ( at %in% kinds$key && !( at %in% out ) ) {
        out <- c( out, at )
        at <- kinds[ at, "parent" ]
    }
    out
}

#' @rdname lines.of.descent
descendant.keys <- function( kinds, key ) {
    out <- character( 0 )
    at <- key
    while ( length( at ) ) {
        at <- setdiff( kinds$key[ kinds$parent %in% at ], out )
        out <- c( out, at )
    }
    out
}


#' Cell types of the phenotype populations
#'
#' @title Map Cell Types
#'
#' @description
#' A population is recognised by its label joined to the cell type of its
#' nearest recognised ancestor ("CD8" and "Tcm": CD8 Tcm), else by its label
#' or name alone.  A name of another lineage than the ancestors' is refused,
#' so that a B cell gate called "Memory" is not taken for memory T cells.
#'
#' @param kinds Table of \code{\link{population.kinds}}.
#' @param chosen Named character vector, population key to cell type (""
#'   for none), for populations whose cell type is given.
#'
#' @return Data frame with key, cell_type (\code{NA} when not recognised),
#'   lineage and method ("chosen", "name", "name with parent", "other
#'   lineage" or "none"); row names are the keys.
#'
#' @keywords internal
map.cell.types <- function( kinds, chosen = NULL ) {
    types <- enrichment.cell.types()
    names <- cell.type.names( types )
    find <- function( text, lineage ) {
        hit <- names[ names$name == plain.population( text ), , drop = FALSE ]
        list( any = nrow( hit ) > 0L,
              hit = hit[ !nzchar( lineage ) | !nzchar( hit$lineage ) | hit$lineage == lineage, , drop = FALSE ] )
    }
    out <- kinds[ kinds$kind == "phenotype", c( "key", "label", "population" ), drop = FALSE ]
    out$cell_type <- rep( NA_character_, nrow( out ) )
    out$lineage <- rep( "", nrow( out ) )
    out$method <- rep( "none", nrow( out ) )
    for ( key in out$key ) {
        above <- out[ intersect( ancestor.keys( kinds, key ), out$key ), , drop = FALSE ]
        lineage <- c( above$lineage[ nzchar( above$lineage ) ], "" )[ 1L ]
        parent <- c( above$cell_type[ !is.na( above$cell_type ) ], NA )[ 1L ]
        if ( key %in% names( chosen ) ) {
            type <- chosen[[ key ]]
            known <- match( type, types$cell_type )
            out[ key, c( "cell_type", "lineage", "method" ) ] <- list(
                if ( is.na( known ) ) NA_character_ else type,
                if ( !is.na( known ) && nzchar( types$lineage[ known ] ) ) types$lineage[ known ] else lineage, "chosen" )
            next
        }
        label <- out[ key, "label" ]
        hit <- NULL
        method <- "none"
        if ( !is.na( parent ) ) for ( p in unique( c( sub( "\\s+(T cell|Tconv|cell)$", "", parent, ignore.case = TRUE ), parent ) ) )
            for ( text in c( paste( p, label ), paste( label, p ) ) )
                if ( is.null( hit ) ) {
                    f <- find( text, lineage )
                    if ( nrow( f$hit ) ) { hit <- f$hit[ 1L, ]; method <- "name with parent" }
                }
        if ( is.null( hit ) ) {
            f <- find( label, lineage )
            if ( !f$any ) f <- find( out[ key, "population" ], lineage )
            if ( nrow( f$hit ) ) { hit <- f$hit[ 1L, ]; method <- "name" } else if ( f$any ) method <- "other lineage"
        }
        out[ key, c( "cell_type", "lineage", "method" ) ] <- list(
            if ( is.null( hit ) ) NA_character_ else hit$cell_type,
            if ( !is.null( hit ) && nzchar( hit$lineage ) ) hit$lineage else lineage, method )
    }
    out[ c( "key", "label", "cell_type", "lineage", "method" ) ]
}


#' Marker that a channel measures in a population
#'
#' @title Channel Markers
#'
#' @description
#' Panels can use one channel for several markers of different lineages.  The
#' marker is that of the positivity gate on the channel drawn on the
#' population, else on its nearest ancestor, else on the populations below it
#' when they agree; else the channel's antigen, when it is a single marker and
#' no gate on the channel names another.
#'
#' @param kinds Table of \code{\link{population.kinds}}.
#' @param keys,channels Populations and channels, in parallel.
#' @param antigens Named list or vector, channel to antigen (antigens sharing
#'   a channel joined by "_"); a channel not listed is its own antigen.
#'
#' @return Database name of each marker, "" when it cannot be told.
#'
#' @keywords internal
channel.markers <- function( kinds, keys, channels, antigens = NULL ) {
    gates <- kinds[ kinds$kind == "positivity" & nzchar( kinds$channel ), c( "parent", "channel", "marker" ), drop = FALSE ]
    on <- function( parents, channel ) gates$marker[ gates$parent %in% parents & gates$channel == channel ]
    text <- vapply( unique( channels ), function( ch ) as.character( as.list( antigens )[[ ch ]] %||% ch ), "" )
    parts <- strsplit( text, "_", fixed = TRUE )
    names <- unique( c( text, unlist( parts ) ) )
    database <- stats::setNames( canonical.marker( names ), names )
    antigen <- vapply( names( text ), function( ch ) {
        known <- database[ text[[ ch ]] ]
        if ( is.na( known ) ) known <- unique( stats::na.omit( database[ parts[[ ch ]] ] ) )
        others <- setdiff( gates$marker[ gates$channel == ch ], known )
        if ( length( known ) == 1L && length( others ) == 0L ) known else ""
    }, "" )
    out <- unname( antigen[ channels ] )
    gated <- which( channels %in% gates$channel )
    above <- lapply( stats::setNames( nm = unique( keys[ gated ] ) ), function( k ) c( k, ancestor.keys( kinds, k ) ) )
    below <- lapply( stats::setNames( nm = unique( keys[ gated ] ) ), function( k ) descendant.keys( kinds, k ) )
    for ( i in gated ) {
        found <- character( 0 )
        for ( k in above[[ keys[ i ] ]] ) {
            found <- on( k, channels[ i ] )
            if ( length( found ) ) break
        }
        if ( length( found ) ) out[ i ] <- names( which.max( table( factor( found, levels = unique( found ) ) ) ) ) else {
            found <- unique( on( below[[ keys[ i ] ]], channels[ i ] ) )
            if ( length( found ) == 1L ) out[ i ] <- found
        }
    }
    out
}


#' Library rows matched to features
#'
#' @title Match Library
#'
#' @param library Library (\code{\link{enrichment.library}}).
#' @param features Feature table (feature, type, key, parent, marker, depth,
#'   kept, orientation).
#' @param cell.types Table of \code{\link{map.cell.types}}.
#' @param marker.readout "positivity" (the fraction positive when there is a
#'   gate for it, else the median) or "median" (the other way round).
#'
#' @return The library's immune_state, cell_type, feature_kind, marker,
#'   direction, weight and citation with population, feature, sign (1 or -1:
#'   how the feature moves when the state is gained; 0 without a match),
#'   status ("matched", "no population" or "no feature") and detail.
#'
#' @keywords internal
match.library <- function( library, features, cell.types, marker.readout = "positivity" ) {
    features <- features[ nzchar( features$kept ), , drop = FALSE ]
    features <- features[ order( -features$depth ), , drop = FALSE ]
    typed <- cell.types[ !is.na( cell.types$cell_type ), , drop = FALSE ]
    out <- library[ c( "immune_state", "cell_type", "feature_kind", "marker", "direction", "weight", "citation" ) ]
    out$population <- out$feature <- rep( "", nrow( out ) )
    out$sign <- rep( 0L, nrow( out ) )
    out$status <- rep( "no population", nrow( out ) )
    out$detail <- rep( "", nrow( out ) )
    for ( i in seq_len( nrow( out ) ) ) {
        cell <- out$cell_type[ i ]
        keys <- typed$key[ typed$cell_type == cell ]
        via <- NULL
        if ( length( keys ) == 0L && cell %in% names( cell.type.fallback ) ) {
            keys <- typed$key[ typed$cell_type == cell.type.fallback[[ cell ]] ]
            if ( length( keys ) ) via <- paste( "read from", cell.type.fallback[[ cell ]] )
        }
        if ( length( keys ) == 0L ) next
        if ( out$feature_kind[ i ] == "Abund" ) {
            hit <- features[ features$type == "abundance" & features$key %in% keys, , drop = FALSE ]
        } else {
            on <- features[ features$marker == out$marker[ i ], , drop = FALSE ]
            reads <- list( positivity = on[ on$type == "positivity" & on$parent %in% keys, , drop = FALSE ],
                           median = on[ on$type == "marker" & on$key %in% keys, , drop = FALSE ] )
            if ( marker.readout == "median" ) reads <- rev( reads )
            hit <- if ( nrow( reads[[ 1L ]] ) ) reads[[ 1L ]] else reads[[ 2L ]]
        }
        if ( nrow( hit ) == 0L ) {
            out$status[ i ] <- "no feature"
            out$detail[ i ] <- paste( keys, collapse = ", " )
            next
        }
        read.on <- ifelse( hit$type == "positivity", hit$parent, hit$key )
        out$population[ i ] <- read.on[ 1L ]
        out$feature[ i ] <- hit$kept[ 1L ]
        out$sign[ i ] <- ( if ( out$direction[ i ] == "UP" ) 1L else -1L ) * hit$orientation[ 1L ]
        out$status[ i ] <- "matched"
        out$detail[ i ] <- paste( c( via, if ( nrow( hit ) > 1L ) paste( "also:", paste( read.on[ -1L ], collapse = ", " ) ) ),
                                  collapse = "; " )
    }
    out
}


#' Feature sets of the immune states
#'
#' @title State Sets
#'
#' @description
#' A feature matched by several rows of a state counts once; one that they
#' want in opposite directions is left out.
#'
#' @param matches Table of \code{\link{match.library}}.
#' @param min.set.size Fewest features of a state that is tested.
#'
#' @return Named list with, for each state, sign (named by feature), rows
#'   (rows of the library), testable and note.
#'
#' @keywords internal
state.sets <- function( matches, min.set.size ) {
    states <- unique( matches$immune_state )
    lapply( stats::setNames( nm = states ), function( s ) {
        rows <- matches[ matches$immune_state == s, , drop = FALSE ]
        hit <- unique( rows[ rows$status == "matched", c( "feature", "sign" ) ] )
        conflict <- unique( hit$feature[ duplicated( hit$feature ) ] )
        hit <- hit[ !( hit$feature %in% conflict ), , drop = FALSE ]
        testable <- nrow( hit ) >= min.set.size
        list( sign = stats::setNames( hit$sign, hit$feature ), rows = nrow( rows ), testable = testable,
              note = paste( c( if ( length( conflict ) ) sprintf( "%d feature(s) wanted in both directions left out", length( conflict ) ),
                               if ( !testable ) sprintf( "not tested: %d of the %d features needed", nrow( hit ), as.integer( min.set.size ) ) ),
                            collapse = "; " ) )
    } )
}
