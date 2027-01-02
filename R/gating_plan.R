# gating_plan.R
#
# Gating models from population names, without drawn gates.
#
# A gating plan is a data frame with one row per population, parents before
# children, that can be edited before it is built:
#   path          names from the top of the hierarchy, joined by " > "
#   population    the last of them
#   gate_markers  what defines the population within its parent: marker signs
#                 separated by ";" ("+", "-", "hi", "dim"), "not X" (the rest
#                 of the parent after its population X), "any A+;B+" (positive
#                 for one of two markers or both), "clean A-;B-" (a second,
#                 lower cut on lineage markers that the population lacks, on
#                 those that are stained), "scatter:cells", "scatter:singlets"
#                 or "scatter:lymphocytes"; NA when not known
#   cell_type     cell type of the database, for the expected expression
#   note          what was assumed, or why a row cannot be gated
#
# Plans come from the cell type database (plan.populations: each population
# with the populations it is gated from) or from the names in a hierarchy
# (plan.hierarchy, plan.flowjo.hierarchy).  build.gating.model() turns a plan
# into gates:
#   - Signs that a population above already guarantees are left out; a
#     population with none left is its parent and gets no gate of its own.
#   - Siblings on the same markers share a gate: one marker gives a 1dsep
#     gate, two a 2dsep gate.  More than two are gated two at a time, through
#     a population named by its signs.
#   - "hi" is the brighter part of the positive cells (a 3-component mixture
#     cut between its upper two components) and "dim" the rest.
#   - The algorithms come from recommend.algorithm(), and the thresholds of a
#     "clean" definition from clean.up.gate().
#   - A population without a gate is skipped.  Cell types below it are gated
#     from the nearest population above, as their definition does not depend
#     on it; populations named by markers alone ("CD25+") are skipped too.
#
# Gating columns of cell_type_database.csv: gate_parent; gate_markers, with
# alternatives separated by "|", the first of which is used whose markers are
# all stained and do not contradict the populations above; gate_optional
# ("yes": left out when its markers are not stained).  The species column gives
# the species of a row, several separated by ";".

plan.sep <- " > "

# Other names of markers, as compared by plain.marker()
marker.synonyms <- c( NKP46 = "CD335", OX40 = "CD134", CD152 = "CTLA4", CD183 = "CXCR3", CD184 = "CXCR4",
                      CD185 = "CXCR5", CD194 = "CCR4", CD195 = "CCR5", CD196 = "CCR6", CD197 = "CCR7",
                      CD223 = "LAG3", CD278 = "ICOS", CD279 = "PD1", CD303 = "BDCA2", CD366 = "TIM3",
                      LSELECTIN = "CD62L", HLADRDPDQ = "HLADR", CD45R = "B220", CD161C = "NK11",
                      IAIE = "MHCII", MHCCLASSII = "MHCII", TCRB = "TCRBETA", THY12 = "CD902",
                      CD317 = "PDCA1", BST2 = "PDCA1", CD304 = "NEUROPILIN", NRP1 = "NEUROPILIN", NEUROPILIN1 = "NEUROPILIN",
                      CD8A = "CD8", THY11 = "CD901", LY51 = "CD451", LY52 = "CD452",
                      INJECTEDCD45 = "IVCD45", INJCD45 = "IVCD45", INTRAVENOUSCD45 = "IVCD45", CD45IV = "IVCD45",
                      CRTH2 = "CD294", CKIT = "CD117",
                      LIN = "DUMP", LINEAGE = "DUMP", LINEAGECOCKTAIL = "DUMP", DUMPCHANNEL = "DUMP",
                      SIRPA = "CD172A", SIRPALPHA = "CD172A", CD192 = "CCR2", CD170 = "SIGLECF",
                      MMR = "CD206", MRC1 = "CD206", C5AR1 = "CD88", TIMD4 = "TIM4", CLEC1B = "CLEC2", CD169 = "SIGLEC1",
                      CD326 = "EPCAM", LANGERIN = "CD207",
                      TNFRII = "CD120B", TNFR2 = "CD120B", IL7R = "CD127", IL7RA = "CD127", IL7RALPHA = "CD127" )

ag.species <- c( "human", "mouse" )

# Cell types whose markers T cells or B cells carry as well, and the markers of
# which one has to be stained to tell them apart.  On a panel with neither they
# can be gated only when a dump channel takes the other cells out.
ag.told.apart.by <- list( human = list( ILC = c( "CD3", "TCRAB" ), DC = c( "CD19", "CD20" ) ),
                          mouse = list( ILC = c( "CD3", "TCRBETA" ) ) )


#' Rows of a table for one species
#'
#' @title Species Rows
#'
#' @param values Species column of a table, several separated by ";"; an empty
#'   value counts for every species.
#' @param species "human" or "mouse".
#'
#' @return Logical vector.
#'
#' @keywords internal
of.species <- function( values, species ) {
    if ( !( length( species ) == 1L && species %in% ag.species ) )
        stop( "species must be one of: ", paste( ag.species, collapse = ", " ), "." )
    vapply( strsplit( as.character( values ), ";", fixed = TRUE ),
            function( v ) length( v ) == 0L || all( is.na( v ) ) || species %in% trimws( v ), logical( 1 ) )
}


#' Other names of the cell types
#'
#' @title Cell Type Aliases
#'
#' @param species "human" or "mouse".
#'
#' @return Data frame with \code{alias} and \code{cell_type}.
#'
#' @keywords internal
cell.type.aliases <- function( species = "human" ) {
    aliases <- utils::read.csv( system.file( "extdata", "cell_type_aliases.csv", package = "AutoGating" ),
                                encoding = "UTF-8", na.strings = character( 0 ), stringsAsFactors = FALSE )
    aliases[ of.species( aliases$species, species ), c( "alias", "cell_type" ) ]
}


#' Gating rows of the cell type database
#'
#' @title Gating Database
#'
#' @param species "human" or "mouse".
#'
#' @return Data frame of the species' cell types with a gating definition, with
#'   row names equal to \code{cell_type} and, as attribute \code{aliases}, their
#'   other names (\code{\link{cell.type.aliases}}).
#'
#' @keywords internal
gating.database <- function( species = "human" ) {
    db <- utils::read.csv( system.file( "extdata", "cell_type_database.csv", package = "AutoGating" ),
                           encoding = "UTF-8", na.strings = character( 0 ), stringsAsFactors = FALSE )
    db$tissue <- tissue.of( db$notes )
    more <- utils::read.csv( system.file( "extdata", "tissue_cell_types.csv", package = "AutoGating" ),
                             encoding = "UTF-8", na.strings = character( 0 ), stringsAsFactors = FALSE )
    more[ c( "gate_optional", "discovery" ) ] <- ""
    columns <- c( "cell_type", "gate_parent", "gate_markers", "gate_optional", "tissue", "discovery" )
    own <- function( d ) d[ nzchar( d$gate_markers ) & of.species( d$species, species ), columns ]
    db <- own( db )
    more <- own( more )
    db <- rbind( db, more[ !( more$cell_type %in% db$cell_type ), ] )
    rownames( db ) <- db$cell_type
    attr( db, "aliases" ) <- cell.type.aliases( species )
    attr( db, "species" ) <- species
    db
}


#' Comparable form of a marker name
#'
#' @title Plain Marker
#'
#' @param x Character vector.
#'
#' @return Upper-case letters and digits only, with common names for a
#'   viability dye and the invariant TCR alpha chain, and other names of a
#'   marker (\code{marker.synonyms}), made equal.  A note in brackets at the end
#'   of a name ("Foxp3 (Thy1-1)") does not count.
#'
#' @keywords internal
plain.marker <- function( x ) {
    x <- gsub( "[^A-Z0-9]", "", toupper( sub( "(?<=\\S)\\s*\\([^()]*\\)\\s*$", "", x, perl = TRUE ) ) )
    x[ x %in% c( "LIVEDEAD", "VIABILITYDYE", "VIABLE", "DEAD" ) ] <- "VIABILITY"
    x[ x == "TCRVA24JA18" ] <- "TCRVA24"
    other <- x %in% names( marker.synonyms )
    x[ other ] <- marker.synonyms[ x[ other ] ]
    x
}


#' Channels of the stained markers
#'
#' @title Stained Channels
#'
#' @param channel.map Named list or vector, channel to antigen, or an unnamed
#'   vector of antigens that are also the channel names (as in
#'   \code{\link{setup.autogating}}).  Antigens sharing a dye are joined by
#'   "_".
#' @param panel Optional panel, to recognise a viability dye
#'   (\code{\link{viability.channels}}).
#'
#' @return Named character vector, plain marker name to channel.
#'
#' @keywords internal
stained.channels <- function( channel.map, panel = NULL ) {
    map <- unlist( channel.map )
    if ( is.null( names( map ) ) ) names( map ) <- map
    out <- character( 0 )
    for ( ch in names( map ) )
        for ( a in unique( c( map[[ ch ]], strsplit( map[[ ch ]], "_", fixed = TRUE )[[ 1L ]] ) ) )
            if ( !( plain.marker( a ) %in% names( out ) ) ) out[ plain.marker( a ) ] <- ch
    if ( !( "VIABILITY" %in% names( out ) ) ) {
        dye <- viability.channels( names( map ), panel )
        if ( length( dye ) ) out[ "VIABILITY" ] <- dye[ 1L ]
    }
    out
}


#' Signs of a gate definition
#'
#' @title Parse Signs
#'
#' @param text Signs separated by ";", such as "CD45RA-;CCR7+".
#'
#' @return Named character vector, marker to "+", "-", "hi" or "dim".
#'
#' @keywords internal
parse.signs <- function( text ) {
    parts <- trimws( strsplit( text, ";", fixed = TRUE )[[ 1L ]] )
    m <- regmatches( parts, regexec( "^(.+?)(\\+|-|hi|dim)$", parts, perl = TRUE ) )
    if ( any( lengths( m ) == 0L ) )
        stop( sprintf( "'%s' is not a list of markers with +, -, hi or dim.", text ) )
    stats::setNames( vapply( m, `[`, character( 1 ), 3L ), vapply( m, `[`, character( 1 ), 2L ) )
}


#' How a sign relates to what is already known
#'
#' @title Sign Relation
#'
#' @param marker,sign Marker and its sign.
#' @param known Signs of the populations above, named by plain marker.
#'
#' @return \code{"new"}, \code{"implied"} or \code{"contradicts"}.
#'
#' @keywords internal
marker.sign.relation <- function( marker, sign, known ) {
    k <- plain.marker( marker )
    if ( !( k %in% names( known ) ) ) return( "new" )
    before <- known[[ k ]]
    if ( before == sign || ( sign == "+" && before != "-" ) ) "implied"
    else if ( before == "+" ) { if ( sign == "-" ) "contradicts" else "new" }
    else "contradicts"
}


#' The database definition of a cell type that a panel can gate
#'
#' @title Usable Definition
#'
#' @param type Cell type.
#' @param db Gating rows (\code{\link{gating.database}}).
#' @param stained Stained channels (\code{\link{stained.channels}}).
#' @param known Signs of the populations above, named by plain marker.
#' @param above Cell types of the populations above.
#'
#' @return The first alternative whose markers are all stained and do not
#'   contradict \code{known}, or \code{NA}, also when the panel cannot tell the
#'   type from T or B cells (\code{ag.told.apart.by}).  The rest of the parent after
#'   another cell type ("not X") counts only where X is gated from a population
#'   that is there: one that is not optional, one of \code{above}, or one that
#'   only leaves cells out and that the panel has no markers for.
#'
#' @keywords internal
usable.definition <- function( type, db, stained, known = character( 0 ), above = character( 0 ) ) {
    needed <- ag.told.apart.by[[ attr( db, "species" ) %||% "human" ]][[ type ]]
    if ( !is.null( needed ) && !any( c( needed, "DUMP" ) %in% names( stained ) ) ) return( NA_character_ )
    for ( option in strsplit( db[ type, "gate_markers" ], "|", fixed = TRUE )[[ 1L ]] ) {
        if ( startsWith( option, "scatter:" ) ) return( option )
        if ( startsWith( option, "clean " ) ) {
            s <- parse.signs( substring( option, 7L ) )
            s <- s[ plain.marker( names( s ) ) %in% names( stained ) ]
            if ( length( s ) ) return( paste0( "clean ", paste0( names( s ), s, collapse = ";" ) ) )
            next
        }
        if ( startsWith( option, "not " ) ) {
            other <- substring( option, 5L )
            from <- db[ other, "gate_parent" ]
            # A parent of cells with either of two signs leaves out others than X.
            if ( grepl( "(^|\\|)any ", db[ from, "gate_markers" ] ) ) from <- db[ from, "gate_parent" ]
            # Without the markers of a gate that only leaves cells out, such as
            # granulocytes, its parent takes its place.
            skipped <- !grepl( "+", db[ from, "gate_markers" ], fixed = TRUE ) &&
                !startsWith( db[ from, "gate_markers" ], "not " ) && is.na( usable.definition( from, db, stained ) )
            # Panels without CD45 gate from the viable cells.
            skipped <- skipped || ( from == "Leukocyte" && is.na( usable.definition( from, db, stained ) ) )
            if ( db[ from, "gate_optional" ] == "yes" && !( from %in% above ) && !skipped ) next
            if ( !is.na( usable.definition( other, db, stained, known, above ) ) ) return( option )
            next
        }
        # With both alleles stained, leukocytes carry one or the other.
        if ( option == "CD45.2+" && "CD451" %in% names( stained ) ) {
            if ( "CD452" %in% names( stained ) ) return( "any CD45.1+;CD45.2+" )
            next
        }
        any.of <- startsWith( option, "any " )
        s <- parse.signs( sub( "^any ", "", option ) )
        if ( !all( plain.marker( names( s ) ) %in% names( stained ) ) ) next
        if ( any.of ) return( option )
        # Macrophages are autofluorescent, which a dump channel shows as staining.
        if ( length( s ) > 1L && "DUMP" %in% plain.marker( names( s ) ) && identical( attr( db, "species" ), "mouse" ) &&
             any( plain.marker( c( "F4/80", "CD64" ) ) %in% names( stained ) ) ) next
        if ( any( mapply( marker.sign.relation, names( s ), s, MoreArgs = list( known = known ) ) == "contradicts" ) ) next
        # Alpha-beta T cells do not carry the gamma-delta receptor.
        if ( any( known[ names( known ) %in% c( "TCRAB", "TCRBETA" ) ] == "+" ) && "TCRgd" %in% names( s ) && s[[ "TCRgd" ]] == "+" ) next
        return( option )
    }
    NA_character_
}


#' Quadrants that share a side with one quadrant
#'
#' @title Either Quadrants
#'
#' @param region Quadrant where both signs hold, such as "x+y-".
#'
#' @return The quadrants where at least one of the two signs holds, joined by "|".
#'
#' @keywords internal
either.quadrants <- function( region )
    paste( setdiff( ag.quadrant.regions, chartr( "+-", "-+", region ) ), collapse = "|" )


#' Cell type told only by the missing marker of another type
#'
#' @title Stand-in Definition
#'
#' @description
#' CD8 T cells gated as the CD4- T cells are an example.  Backgating uses such a
#' population with care (see \code{backgating.R}).
#'
#' @param type Cell type, or \code{NA}.
#' @param signs Signs that its gate adds.
#' @param known Signs that the populations above guarantee, by plain marker.
#' @param db Gating rows.
#'
#' @return \code{TRUE} when all \code{signs} are negative although the first
#'   definition of the type in the database has a positive marker of its own.
#'
#' @keywords internal
is.stand.in <- function( type, signs, known, db ) {
    if ( !( type %in% db$cell_type ) || !all( signs == "-" ) ) return( FALSE )
    first <- strsplit( db[ type, "gate_markers" ], "|", fixed = TRUE )[[ 1L ]][ 1L ]
    if ( is.na( first ) || grepl( "^(scatter:|not |any |clean |same)", first ) ) return( FALSE )
    own <- parse.signs( first )
    own <- own[ own != "-" ]
    any( !( plain.marker( names( own ) ) %in% names( known )[ known != "-" ] ) )
}


#' Add signs to those already known
#'
#' @title Extend Signs
#'
#' @param known Signs named by plain marker.
#' @param definition A \code{gate_markers} entry.
#'
#' @return The signs with those of \code{definition}.
#'
#' @keywords internal
extend.signs <- function( known, definition ) {
    if ( is.na( definition ) || grepl( "^(scatter:|not |any )", definition ) ) return( known )
    s <- parse.signs( sub( "^clean ", "", definition ) )
    known[ plain.marker( names( s ) ) ] <- s
    known
}


#' Whether a population is only a part of the cell type above it
#'
#' @title Part of a Cell Type
#'
#' @description
#' The PD-1+ cells among central memory T cells are a state of these cells, not another
#' cell type.  They lie wherever the cell type does, so \code{\link{backgate}} does not
#' place the gates above by them.
#'
#' @param path Path of the population in the plan.
#' @param n.markers Number of markers that define it.
#' @param plan Gating plan.
#'
#' @return \code{TRUE} for a population without a cell type of its own and with none
#'   below it, when one marker defines it or the nearest cell type above it is not
#'   divided into other cell types.
#'
#' @keywords internal
is.part.of.type <- function( path, n.markers, plan ) {
    typed <- plan$path[ !is.na( plan$cell_type ) ]
    below <- function( p ) any( startsWith( typed, paste0( p, plan.sep ) ) )
    if ( path %in% typed || below( path ) ) return( FALSE )
    above <- typed[ startsWith( path, paste0( typed, plan.sep ) ) ]
    n.markers == 1L || length( above ) > 0L && !below( above[ which.max( nchar( above ) ) ] )
}


#' Populations above a cell type in the database
#'
#' @title Database Line
#'
#' @param type Cell type.
#' @param db Gating rows.
#'
#' @return Character vector from the top of the hierarchy to \code{type}.
#'
#' @keywords internal
database.line <- function( type, db ) {
    out <- character( 0 )
    while ( nzchar( type ) ) {
        out <- c( type, out )
        type <- db[ type, "gate_parent" ]
    }
    out
}


# Cell types gated on a marker that may share its dye with one of natural killer
# cells, such as CD123 with T-bet, and the population that is gated first in that
# case.  Their marker alone cannot tell them from natural killer cells, so they do
# not move the gates above them (is.stand.in()).
ag.stacked.parents <- c( Basophil = "Neither NK nor ILC" )


#' Whether a cell type is gated on the dye of a natural killer cell marker
#'
#' @title Shares Dye With NK Marker
#'
#' @param type Cell type.
#' @param db Gating rows.
#' @param stained Stained channels.
#'
#' @return \code{TRUE} when a positive marker of \code{type} is on the channel of
#'   a marker that most natural killer cells are expected to carry.
#'
#' @keywords internal
shares.dye.with.nk.marker <- function( type, db, stained ) {
    definition <- usable.definition( type, db, stained )
    if ( is.na( definition ) || grepl( "^(scatter:|not |any |clean |same)", definition ) ) return( FALSE )
    signs <- parse.signs( definition )
    own <- plain.marker( names( signs )[ signs != "-" ] )
    beside <- names( stained )[ unlist( stained ) %in% unlist( stained[ own ] ) & !( names( stained ) %in% own ) ]
    table <- marker.expression( species = "human" )
    for ( marker in beside ) {
        entry <- expression.entry( table, "NK", marker )
        if ( !is.null( entry ) && entry$percent_positive > ag.expression$majority ) return( TRUE )
    }
    FALSE
}


#' Populations that a cell type is gated from on a panel
#'
#' @title Gating Line
#'
#' @param type Cell type.
#' @param db Gating rows.
#' @param stained Stained channels.
#'
#' @return As \code{\link{database.line}}, below the population of
#'   \code{ag.stacked.parents} where \code{type} needs it.
#'
#' @keywords internal
gating.line <- function( type, db, stained ) {
    first <- ag.stacked.parents[ type ]
    if ( first %in% db$cell_type && shares.dye.with.nk.marker( type, db, stained ) &&
         !is.null( resolve.line( unname( first ), db, stained ) ) )
        return( c( database.line( unname( first ), db ), type ) )
    database.line( type, db )
}


# Mouse cell types with a signature of their own, which are also gated on panels
# of myeloid markers that cannot leave lymphocytes out.
ag.without.lymphocyte.gate <- c( "Macrophage", "Monocyte", "Ly6Clo Monocyte", "DC" )


#' Whether a panel of myeloid markers has no means to leave lymphocytes out
#'
#' @title Lacks Lymphocyte Markers
#'
#' @param above Population above the cell type that cannot be gated.
#' @param type Cell type.
#' @param db Gating rows.
#' @param stained Stained channels.
#'
#' @return \code{TRUE} when \code{above} is the gate that leaves lymphocytes out,
#'   none of its markers is stained, and \code{type} belongs to
#'   \code{ag.without.lymphocyte.gate}.
#'
#' @keywords internal
lacks.lymphocyte.markers <- function( above, type, db, stained ) {
    if ( above != "Non-T non-B" || !( "Non-neutrophil" %in% db$cell_type ) ||
         !any( ag.without.lymphocyte.gate %in% database.line( type, db ) ) ) return( FALSE )
    options <- strsplit( db[ above, "gate_markers" ], "|", fixed = TRUE )[[ 1L ]]
    !any( plain.marker( unlist( lapply( options, function( o ) names( parse.signs( o ) ) ) ) ) %in% names( stained ) )
}


#' Resolve a cell type and the populations above it on a panel
#'
#' @title Resolve Line
#'
#' @param type Cell type.
#' @param db Gating rows.
#' @param stained Stained channels.
#'
#' @return Named character vector cell type to definition, from the top, without
#'   the optional populations that cannot be gated; \code{NULL} when a
#'   population that is not optional cannot be gated.
#'
#' @keywords internal
resolve.line <- function( type, db, stained ) {
    known <- character( 0 )
    out <- character( 0 )
    for ( t in gating.line( type, db, stained ) ) {
        d <- usable.definition( t, db, stained, known, names( out ) )
        if ( is.na( d ) ) {
            if ( t != type && ( db[ t, "gate_optional" ] == "yes" || lacks.lymphocyte.markers( t, type, db, stained ) ) ) next
            return( NULL )
        }
        out[ t ] <- d
        known <- extend.signs( known, d )
    }
    out
}


#' Populations that a panel can gate
#'
#' @title Gateable Populations
#'
#' @description
#' The cell types of the database that can be gated with the stained markers,
#' for a list to choose from.
#'
#' @inheritParams stained.channels
#' @param species Species of the cell types, "human" or "mouse".
#' @param tissue Tissues of the samples, such as those \code{\link{detect.tissue}}
#'   finds in the file names, or "Tissue" for one of unknown kind.  Cell types that
#'   live in one tissue are left out unless it is given, and human macrophages
#'   unless a tissue other than blood is.
#'
#' @return Data frame with \code{cell_type}, \code{parent} (the population it
#'   would be gated from) and \code{gate_markers}.
#'
#' @seealso \code{\link{plan.populations}}
#'
#' @export
gateable.populations <- function( channel.map, panel = NULL, species = "human", tissue = NULL ) {
    db <- gating.database( species )
    stained <- stained.channels( channel.map, panel )
    lines <- lapply( db$cell_type, resolve.line, db = db, stained = stained )
    ok <- lengths( lines ) > 0L & offered.in( db$tissue, tissue )
    data.frame( cell_type = db$cell_type[ ok ],
                parent = vapply( lines[ ok ], function( l ) if ( length( l ) > 1L ) names( l )[ length( l ) - 1L ] else "", character( 1 ) ),
                gate_markers = vapply( lines[ ok ], function( l ) l[[ length( l ) ]], character( 1 ) ),
                stringsAsFactors = FALSE )
}


#' Gating plan for chosen populations
#'
#' @title Plan Populations
#'
#' @description
#' The populations, and every population they are gated from, with their
#' definitions in the cell type database.
#'
#' @param populations Cell types of the database, by name or alias
#'   (see \code{\link{gateable.populations}}).
#' @inheritParams gateable.populations
#' @param origin.gates Add gates on the genotype (CD45.1, CD45.2) and on injected
#'   CD45, where they are stained, below every population of a mouse panel (see the
#'   header of \code{genotype_gates.R}).
#'
#' @return Gating plan (see the header of \code{gating_plan.R}).
#'
#' @seealso \code{\link{build.gating.model}}
#'
#' @export
plan.populations <- function( populations, channel.map, panel = NULL, species = "human",
                              origin.gates = species == "mouse" ) {
    db <- gating.database( species )
    stained <- stained.channels( channel.map, panel )
    types <- vapply( populations, function( p ) name.cell.type( p, "", db ), character( 1 ) )
    if ( anyNA( types ) )
        stop( "Not in the cell type database: ", paste( populations[ is.na( types ) ], collapse = ", " ), "." )
    rows <- list()
    for ( type in unique( types ) ) {
        line <- resolve.line( type, db, stained )
        if ( is.null( line ) )
            stop( sprintf( "'%s' cannot be gated with these markers (%s).", type,
                           paste( db[ database.line( type, db ), "gate_markers" ], collapse = ", from " ) ) )
        for ( i in seq_along( line ) ) {
            path <- paste( names( line )[ seq_len( i ) ], collapse = plan.sep )
            rows[[ path ]] <- plan.row( names( line )[ seq_len( i ) ], line[[ i ]], names( line )[ i ] )
        }
    }
    out <- do.call( rbind, unname( rows ) )
    out <- out[ order( lengths( strsplit( out$path, plan.sep, fixed = TRUE ) ), match( out$cell_type, db$cell_type ) ), ]
    if ( species == "mouse" ) out <- plan.lymphocyte.gate( out, channel.map )
    if ( origin.gates ) plan.origin.gates( out, channel.map, panel, species ) else out
}


#' One row of a gating plan
#'
#' @title Plan Row
#'
#' @param names Population names from the top.
#' @param gate.markers,cell.type,note Values of the row.
#'
#' @return Data frame of one row.
#'
#' @keywords internal
plan.row <- function( names, gate.markers = NA_character_, cell.type = NA_character_, note = "" )
    data.frame( path = paste( names, collapse = plan.sep ), population = names[ length( names ) ],
                gate_markers = gate.markers, cell_type = cell.type, note = note, stringsAsFactors = FALSE )


#' Cell type that a population name means
#'
#' @title Name to Cell Type
#'
#' @description
#' Compares the name with the database and the aliases
#' (\code{\link{plain.name}}), then with the lineage of the population above
#' added ("Tcm" below CD4 T cells is "CD4 Tcm", "Naive" below B cells "Naive B
#' cell").  Text in brackets is ignored when the whole name is not known.
#'
#' @param name Population name.
#' @param above Cell type of the nearest population above, or "".
#' @param db Gating rows.
#'
#' @return Cell type with a gating definition, or \code{NA}.
#'
#' @keywords internal
name.cell.type <- function( name, above, db ) {
    aliases <- attr( db, "aliases" )
    # Viable cells stand for leukocytes in the expression table only.
    aliases <- aliases[ aliases$cell_type != "Leukocyte" | grepl( "CD45", aliases$alias ), ]
    from <- plain.name( c( db$cell_type, aliases$alias ) )
    to <- c( db$cell_type, aliases$cell_type )
    lineage <- if ( nzchar( above ) ) rev( intersect( database.line( above, db ), c( "CD4", "CD8", "B cell", "NK", "DC" ) ) )[ 1L ] else NA
    short <- trimws( sub( "\\(.*\\)\\s*$", "", name ) )
    for ( n in unique( c( name, short ) ) ) {
        tries <- c( n, if ( !is.na( lineage ) ) paste( lineage, n ), if ( !is.na( lineage ) ) paste( n, lineage ) )
        # "Naive T cells" below CD8
        if ( isTRUE( lineage %in% c( "CD4", "CD8" ) ) && grepl( "[a-z] T[ -]?cells?$", n, ignore.case = TRUE ) )
            tries <- c( tries, paste( lineage, sub( " T[ -]?cells?$", "", n, ignore.case = TRUE ) ) )
        hit <- to[ match( plain.name( tries ), from ) ]
        hit <- hit[ hit %in% db$cell_type ]
        if ( length( hit ) ) return( hit[ 1L ] )
    }
    if ( grepl( "singlet|single[ -]?cell", name, ignore.case = TRUE ) ) return( "Single cells" )
    if ( grepl( "viab|\\blive\\b|\\balive\\b", name, ignore.case = TRUE ) &&
         !grepl( "\\b(low|non|not|dead)\\b", name, ignore.case = TRUE ) ) return( "Viable cells" )
    NA_character_
}


#' Marker signs of a FlowJo quadrant name
#'
#' @title Quadrant Name
#'
#' @description
#' FlowJo names the parts of a quadrant gate after its two parameters, such as
#' "Q2: ICOS (CD278)-A+ , CD39-A-".
#'
#' @param name Population name.
#'
#' @return The markers with their signs ("ICOS+CD39-"), or \code{name} when it
#'   is not such a name.
#'
#' @keywords internal
quadrant.name <- function( name ) {
    m <- regmatches( name, regexec( "^Q[0-9]+: *(.+?)([+-]) *, *(.+?)([+-]) *$", name, perl = TRUE ) )[[ 1L ]]
    if ( length( m ) == 0L ) return( name )
    marker <- trimws( sub( "\\(.*\\)", "", sub( "-[AHW]$", "", trimws( m[ c( 2L, 4L ) ] ) ) ) )
    paste0( marker, m[ c( 3L, 5L ) ], collapse = "" )
}


#' Marker signs in a population name
#'
#' @title Name to Signs
#'
#' @param name Population name, such as "CD14+CD11b+" or "HLA-DR+ CD38hi".
#' @param markers Marker names that may occur.
#'
#' @return List with \code{signs} (as \code{\link{parse.signs}}) and
#'   \code{rest}, the part of the name that is not a marker with a sign.
#'
#' @keywords internal
name.signs <- function( name, markers ) {
    markers <- markers[ order( -nchar( markers ) ) ]
    spelled <- vapply( strsplit( gsub( "[^A-Za-z0-9]", "", markers ), "" ), paste, character( 1 ), collapse = "[-_ ./\u2215\u2044]?" )
    signs <- c( `+` = "\\+{1,3}|pos(itive)?", hi = "hi(gh)?|bri(ght)?", dim = "dim|int(ermediate)?", `-` = "-|\u2212|neg(ative)?|lo(w)?" )
    # A sign ends where another marker with a sign begins ("CD11b+F4/80-").
    following <- sprintf( "(?:%s) ?(?:%s)", paste( spelled, collapse = "|" ), paste( signs, collapse = "|" ) )
    out <- character( 0 )
    rest <- name
    repeat {
        rest <- sub( "^[ ,;&]+", "", rest )
        found <- FALSE
        for ( i in seq_along( markers ) ) {
            for ( s in names( signs ) ) {
                pattern <- sprintf( "^%s ?(%s)(?![A-Za-z])|^%s ?(%s)(?=CD|HLA|CC?R|CX|Ig|TCR|%s)", spelled[ i ], signs[[ s ]],
                                    spelled[ i ], signs[[ s ]], following )
                if ( grepl( pattern, rest, perl = TRUE, ignore.case = TRUE ) ) {
                    out[ markers[ i ] ] <- s
                    rest <- sub( pattern, "", rest, perl = TRUE, ignore.case = TRUE )
                    found <- TRUE
                    break
                }
            }
            if ( found ) break
        }
        if ( !found ) break
    }
    list( signs = out, rest = trimws( rest ) )
}


#' Gating plan from the names of a hierarchy
#'
#' @title Plan Hierarchy
#'
#' @description
#' Works out what each population is from its name and the populations above
#' it: a cell type of the database, by name or alias; markers with signs
#' ("CD38+", "CD14+CD11b+"); or "non-X", the rest of the parent after its
#' population X.  The hierarchy is kept as given.  When a cell type is gated
#' from a population further up than in the database, the signs of the
#' populations between are added, except the optional ones.  When the panel has
#' a viability dye and no population is named for it, a gate on viable cells is
#' added below the scatter gates.
#'
#' Names that are not understood are kept with \code{gate_markers = NA} and a
#' note.  Fill them in, or remove them, before building the model.
#'
#' @param hierarchy List of character vectors, the names from the top to each
#'   population; or a character vector of such paths joined by " > ".
#' @inheritParams gateable.populations
#'
#' @return Gating plan.
#'
#' @seealso \code{\link{plan.flowjo.hierarchy}}, \code{\link{build.gating.model}}
#'
#' @export
plan.hierarchy <- function( hierarchy, channel.map, panel = NULL, species = "human" ) {
    if ( is.character( hierarchy ) ) hierarchy <- strsplit( hierarchy, plan.sep, fixed = TRUE )
    db <- gating.database( species )
    stained <- stained.channels( channel.map, panel )
    map <- unlist( channel.map )
    antigens <- unique( unlist( strsplit( map, "_", fixed = TRUE ) ) )
    options <- strsplit( db$gate_markers, "|", fixed = TRUE )
    in.db <- unlist( lapply( unlist( options ), function( o ) if ( !grepl( "^(scatter:|not |clean )", o ) ) names( parse.signs( o ) ) ) )
    markers <- unique( c( in.db, antigens[ !( plain.marker( antigens ) %in% plain.marker( in.db ) ) ] ) )
    markers <- unique( c( markers, antigens, names( marker.synonyms ), marker.synonyms ) )
    markers <- markers[ nzchar( gsub( "[^A-Za-z0-9]", "", markers ) ) ]

    rows <- list()
    type.at <- list()      # nearest cell type of each path
    known.at <- list()     # signs known at each path
    base.at <- list()      # signs known at the nearest cell type
    for ( names in hierarchy ) {
        path <- paste( names, collapse = plan.sep )
        if ( path %in% names( rows ) ) next
        up <- paste( utils::head( names, -1L ), collapse = plan.sep )
        above <- type.at[[ up ]] %||% ""
        known <- known.at[[ up ]] %||% character( 0 )
        name <- quadrant.name( names[ length( names ) ] )
        type <- name.cell.type( name, above, db )
        definition <- NA_character_
        note <- ""
        extra <- character( 0 )      # signs in the name beyond the cell type's own

        if ( is.na( type ) ) {
            parsed <- name.signs( name, markers )
            if ( length( parsed$signs ) && !nzchar( parsed$rest ) ) {
                definition <- paste0( names( parsed$signs ), parsed$signs, collapse = ";" )
                off <- names( parsed$signs )[ !( plain.marker( names( parsed$signs ) ) %in% names( stained ) ) ]
                if ( length( off ) ) {
                    definition <- NA_character_
                    note <- paste( "not stained:", paste( off, collapse = ", " ) )
                }
            } else if ( grepl( "^non[- ]?", name, ignore.case = TRUE ) ) {
                other <- sub( "^non[- ]?", "", name, ignore.case = TRUE )
                siblings <- Filter( function( h ) length( h ) == length( names ) && identical( utils::head( h, -1L ), utils::head( names, -1L ) ), hierarchy )
                siblings <- vapply( siblings, function( h ) h[ length( h ) ], character( 1 ) )
                hit <- siblings[ plain.name( siblings ) == plain.name( other ) ]
                if ( length( hit ) == 0L ) {
                    x <- name.cell.type( other, above, db )
                    if ( is.na( x ) ) x <- name.cell.type( paste( other, "cell" ), above, db )
                    if ( !is.na( x ) ) hit <- c( siblings[ vapply( siblings, function( s ) identical( name.cell.type( s, above, db ), x ), logical( 1 ) ) ], x )
                }
                if ( length( hit ) ) definition <- paste( "not", hit[ 1L ] )
            } else if ( nzchar( parsed$rest ) && length( parsed$signs ) &&
                        all( plain.marker( names( parsed$signs ) ) %in% names( stained ) ) ) {
                type <- name.cell.type( parsed$rest, above, db )
                own <- if ( !is.na( type ) ) usable.definition( type, db, stained )
                extra <- parsed$signs[ mapply( marker.sign.relation, names( parsed$signs ), parsed$signs,
                                               MoreArgs = list( known = extend.signs( known, own %||% NA ) ) ) != "implied" ]
            }
            if ( is.na( definition ) && is.na( type ) && !nzchar( note ) )
                note <- if ( grepl( "^[A-Za-z][A-Za-z0-9.-]*[+-]$", name ) ) sprintf( "no marker '%s' in the panel", sub( "[+-]$", "", name ) )
                        else "name not recognised"
        }

        if ( identical( type, "Single cells" ) ) {
            # A second singlet gate uses the next pair of scatter channels.
            definition <- "scatter:singlets"
        } else if ( !is.na( type ) && nzchar( above ) && type %in% database.line( above, db ) ) {
            definition <- "same"
            note <- "same as the population above"
        } else if ( !is.na( type ) ) {
            # From the nearest population shared with the line above, without
            # the optional populations that the hierarchy leaves out.
            line <- database.line( type, db )
            line <- line[ !( line %in% if ( nzchar( above ) ) database.line( above, db ) ) ]
            line <- line[ line == type | db[ line, "gate_optional" ] != "yes" ]
            line <- line[ line == type | !startsWith( db[ line, "gate_markers" ], "scatter:" ) ]
            parts <- character( 0 )
            now <- known
            for ( t in line ) {
                d <- usable.definition( t, db, stained, now, if ( nzchar( above ) ) database.line( above, db ) )
                if ( is.na( d ) ) {
                    note <- sprintf( "%s cannot be gated here: %s", t, db[ t, "gate_markers" ] )
                    parts <- NULL
                    break
                }
                if ( startsWith( d, "not " ) && ( length( line ) > 1L || length( extra ) ) ) {
                    # Joined to other signs, the rest of a gate has to be a sign too.
                    d <- opposite.sign( substring( d, 5L ), db, stained, now )
                    if ( is.na( d ) ) {
                        note <- sprintf( "%s cannot be gated from here in one step", t )
                        parts <- NULL
                        break
                    }
                }
                parts <- c( parts, d )
                now <- extend.signs( now, d )
            }
            if ( length( parts ) ) {
                definition <- paste( parts, collapse = ";" )
                if ( length( line ) > 1L ) note <- paste( "also gated by the definition of", paste( setdiff( line, type ), collapse = ", " ) )
            }
        }

        if ( length( extra ) && !is.na( definition ) ) {
            definition <- paste( c( if ( definition != "same" ) definition, paste0( names( extra ), extra ) ), collapse = ";" )
            note <- ""
            type <- NA_character_
        }
        if ( is.na( type ) && !is.na( definition ) && !startsWith( definition, "not " ) )
            type <- signs.cell.type( extend.signs( known, definition ), base.at[[ up ]] %||% character( 0 ), above, db )
        type.at[[ path ]] <- if ( is.na( type ) ) above else type
        known.at[[ path ]] <- if ( identical( definition, "same" ) ) known else extend.signs( known, definition )
        base.at[[ path ]] <- if ( is.na( type ) ) base.at[[ up ]] %||% character( 0 ) else known.at[[ path ]]
        rows[[ path ]] <- plan.row( names, definition, type, note )
    }
    out <- do.call( rbind, unname( rows ) )
    if ( "VIABILITY" %in% names( stained ) && !any( out$cell_type %in% "Viable cells" ) &&
         !any( grepl( "Viability", out$gate_markers, fixed = TRUE ) ) )
        out <- insert.viable( out )
    out
}


#' Sign of the cells that are not a cell type
#'
#' @title Opposite Sign
#'
#' @param type Cell type of the database.
#' @param db Gating rows.
#' @param stained Stained channels.
#' @param known Signs of the populations above, named by plain marker.
#'
#' @return The opposite of the one sign that separates \code{type} from those
#'   populations, such as "TCRgd-" for gd T cells, or \code{NA} when it takes
#'   more than one marker.
#'
#' @keywords internal
opposite.sign <- function( type, db, stained, known ) {
    d <- usable.definition( type, db, stained, known )
    if ( is.na( d ) || grepl( "^(scatter:|not |any |clean )", d ) ) return( NA_character_ )
    s <- parse.signs( d )
    s <- s[ mapply( marker.sign.relation, names( s ), s, MoreArgs = list( known = known ) ) == "new" ]
    if ( length( s ) != 1L || !( s %in% c( "+", "-" ) ) ) return( NA_character_ )
    paste0( names( s ), if ( s == "+" ) "-" else "+" )
}


#' Cell type defined by a set of signs
#'
#' @title Signs to Cell Type
#'
#' @param known Signs of the population, named by plain marker.
#' @param base Signs of the nearest population above that is a cell type.
#' @param above That cell type, or "".
#' @param db Gating rows.
#'
#' @return A cell type gated from \code{above} (or from the optional
#'   populations below it) one of whose definitions holds exactly the signs
#'   that \code{above} does not have, or \code{NA}.
#'
#' @keywords internal
signs.cell.type <- function( known, base, above, db ) {
    added <- known[ !( paste( names( known ), known ) %in% paste( names( base ), base ) ) ]
    if ( length( added ) == 0L ) return( NA_character_ )
    parents <- above
    repeat {
        more <- setdiff( db$cell_type[ db$gate_parent %in% parents & db$gate_optional == "yes" ], parents )
        if ( length( more ) == 0L ) break
        parents <- c( parents, more )
    }
    for ( type in db$cell_type[ db$gate_parent %in% parents & !nzchar( db$tissue ) ] )
        for ( option in strsplit( db[ type, "gate_markers" ], "|", fixed = TRUE )[[ 1L ]] ) {
            if ( grepl( "^(scatter:|not |clean )", option ) ) next
            s <- parse.signs( option )
            names( s ) <- plain.marker( names( s ) )
            s <- s[ mapply( marker.sign.relation, names( s ), s, MoreArgs = list( known = base ) ) != "implied" ]
            if ( setequal( names( s ), names( added ) ) && all( added[ names( s ) ] == s ) ) return( type )
        }
    NA_character_
}


#' Add a gate on viable cells to a plan
#'
#' @title Insert Viable Cells
#'
#' @param plan Gating plan without one.
#'
#' @return The plan with "Viable cells" below its scatter gates and everything
#'   else below that.
#'
#' @keywords internal
insert.viable <- function( plan ) {
    names.of <- strsplit( plan$path, plan.sep, fixed = TRUE )
    scatter <- plan$cell_type %in% c( "Cells", "Single cells" )
    top <- if ( any( scatter ) ) names.of[[ which( scatter )[ which.max( lengths( names.of[ scatter ] ) ) ] ]] else character( 0 )
    n <- length( top )
    below <- !scatter & vapply( names.of, function( p ) length( p ) > n && identical( p[ seq_len( n ) ], top ), logical( 1 ) )
    names.of[ below ] <- lapply( names.of[ below ], function( p ) c( top, "Viable cells", p[ -seq_len( n ) ] ) )
    if ( n == 0L ) names.of[ below ] <- lapply( strsplit( plan$path[ below ], plan.sep, fixed = TRUE ), function( p ) c( "Viable cells", p ) )
    plan$path <- vapply( names.of, paste, character( 1 ), collapse = plan.sep )
    row <- plan.row( c( top, "Viable cells" ), "Viability-", "Viable cells", "added: the panel has a viability dye" )
    at <- which( below )[ 1L ]
    if ( is.na( at ) ) rbind( plan, row ) else rbind( plan[ seq_len( at - 1L ), ], row, plan[ at:nrow( plan ), ] )
}


#' Gating plan from the names in a FlowJo workspace
#'
#' @title Plan FlowJo Hierarchy
#'
#' @description
#' Reads the population names and their hierarchy from a workspace, not the
#' gates.  With \code{keep.hierarchy = FALSE} only the cell types named in it
#' are taken, and gated as in the database (\code{\link{plan.populations}}).
#' To convert the gates as drawn, use \code{\link{import.flowjo.workspace}}.
#'
#' @param path Workspace path.
#' @inheritParams gateable.populations
#' @param source Name of the group or sample; default as
#'   \code{\link{import.flowjo.workspace}}.
#' @param keep.hierarchy Keep the workspace's hierarchy.
#'
#' @return Gating plan.
#'
#' @export
plan.flowjo.hierarchy <- function( path, channel.map, panel = NULL, source = NULL, keep.hierarchy = TRUE,
                                    species = "human" ) {
    ws <- read.flowjo.workspace( path )
    src <- if ( is.null( source ) ) fj.default.source( ws ) else
        Filter( function( s ) identical( s$name, source ), ws$sources )[ 1L ][[ 1L ]]
    if ( is.null( src ) )
        stop( sprintf( "No gating source%s in '%s'.", if ( is.null( source ) ) "" else sprintf( " named '%s'", source ), path ) )
    plan <- plan.hierarchy( lapply( fj.populations( src ), `[[`, "path" ), channel.map, panel, species )
    if ( keep.hierarchy ) return( plan )
    named <- unique( plan$cell_type[ !is.na( plan$cell_type ) ] )
    plan.populations( intersect( named, gateable.populations( channel.map, panel, species )$cell_type ), channel.map, panel, species )
}


#' Gating model from a plan
#'
#' @title Build Gating Model
#'
#' @description
#' Makes the gates of a gating plan (the header of \code{gating_plan.R}
#' describes how) and chooses their algorithms from the expected expression
#' (\code{\link{recommend.algorithm}}).  Train the model with
#' \code{\link{define.gates}}.
#'
#' @param plan Gating plan from \code{\link{plan.populations}},
#'   \code{\link{plan.hierarchy}} or \code{\link{plan.flowjo.hierarchy}},
#'   edited if needed.
#' @inheritParams stained.channels
#' @param table Expression table.
#' @param species Species of the plan, "human" or "mouse"; kept in the model as
#'   \code{metadata$species}.
#' @param sample "whole blood" draws the scatter gate of human cells for
#'   granulocytes too, which may be smaller than T cells
#'   (\code{\link{calc.landmark.cells}}).  In other samples that would let debris
#'   in.
#'
#' @return Gating model (\code{\link{new.agmodel}}) with, as attributes,
#'   \code{plan}, the plan with the \code{gate} column (key of each population
#'   in the model, \code{NA} when it was not built) and the notes completed,
#'   and \code{reason}, why each threshold has its algorithm.
#'
#' @examples
#' \dontrun{
#' markers <- fcs.setup$fcs.marker
#' gateable.populations( markers, fcs.setup$fcs.panel )
#' plan <- plan.populations( c( "CD4 Treg", "CD8 Tconv EM", "Plasmablast" ),
#'                           markers, fcs.setup$fcs.panel )
#' model <- build.gating.model( plan, markers, fcs.setup$fcs.panel )
#' model <- define.gates( fcs.setup, ap, model )
#' }
#'
#' @export
build.gating.model <- function( plan, channel.map, panel = NULL, table = marker.expression( species = species ),
                                species = "human", sample = c( "default", "whole blood" ) ) {
    sample <- match.arg( sample )
    if ( sample != "default" && species != "human" )
        stop( "sample = \"", sample, "\" is for human samples only." )
    stained <- stained.channels( channel.map, panel )
    map <- unlist( channel.map )
    if ( is.null( names( map ) ) ) names( map ) <- map
    plan$gate <- NA_character_
    if ( anyDuplicated( plan$path ) )
        stop( "The plan has a population twice: ", plan$path[ anyDuplicated( plan$path ) ], "." )
    db <- gating.database( species )
    parent.of <- function( path ) if ( grepl( plan.sep, path, fixed = TRUE ) ) sub( "^(.*) > .*?$", "\\1", path, perl = TRUE ) else ""

    gates <- list()                                        # gate id -> definition
    built <- list( list( key = "", known = character( 0 ), base = character( 0 ), type = "" ) )
    names( built ) <- "<top>"                              # path -> key and signs of the population
    cell.types <- character( 0 )
    gate.of <- function( key ) sub( "\n[^\n]*$", "", key )
    name.of <- function( key ) sub( "(?s)^.*\n", "", key, perl = TRUE )
    note <- function( i, text ) plan$note[ i ] <<- paste( c( if ( nzchar( plan$note[ i ] ) ) plan$note[ i ], text ), collapse = "; " )

    # A population of the gate `id` below `on`, adding the gate when needed.
    place <- function( on, id, name, region, new.gate, type ) {
        id <- paste( on$key, id, sep = "\r" )
        if ( is.null( gates[[ id ]] ) )
            gates[[ id ]] <<- c( new.gate, list( on = on$key, populations = list(), high = character( 0 ) ) )
        name <- fj.safe.name( name )
        while ( name %in% names( gates[[ id ]]$populations ) && !identical( gates[[ id ]]$populations[[ name ]]$region, region ) )
            name <- paste( name, "2" )
        gates[[ id ]]$populations[[ name ]] <<- list( label = name, region = region )
        key <- paste( id, name, sep = "\n" )
        if ( !is.na( type ) ) cell.types[ key ] <<- type
        key
    }

    # Gates for the signs of one population; returns its key, or NA.
    by.signs <- function( on, signs, name, type ) {
        while ( length( signs ) > 2L ) {
            two <- signs[ 1:2 ]
            known <- extend.signs( on$known, paste0( names( two ), two, collapse = ";" ) )
            between <- signs.cell.type( known, on$base, on$type, db )
            key <- by.signs( on, two, paste0( names( two ), two, collapse = "" ), between )
            if ( is.na( key ) ) return( NA_character_ )
            on <- list( key = key, known = known, base = if ( is.na( between ) ) on$base else known,
                        type = if ( is.na( between ) ) on$type else between )
            signs <- signs[ -( 1:2 ) ]
        }
        high <- signs %in% c( "hi", "dim" )
        o <- order( plain.marker( names( signs ) ), high )
        signs <- signs[ o ]; high <- high[ o ]
        ch <- stained[ plain.marker( names( signs ) ) ]
        side <- ifelse( signs %in% c( "+", "hi" ), "+", "-" )
        if ( length( signs ) == 2L && ch[[ 1L ]] == ch[[ 2L ]] ) return( NA_character_ )
        id <- paste0( ch, ifelse( high, "^", "" ), collapse = "|" )
        region <- if ( length( signs ) == 1L ) c( `+` = "above", `-` = "below" )[[ side ]] else sprintf( "x%sy%s", side[ 1L ], side[ 2L ] )
        gate <- list( gate.type = if ( length( signs ) == 1L ) "1dsep" else "2dsep", gate.marker.x = ch[[ 1L ]] )
        if ( length( signs ) == 2L ) gate$gate.marker.y <- ch[[ 2L ]]
        key <- place( on, id, name, region, gate, type )
        gid <- gate.of( key )
        gates[[ gid ]]$high <<- union( gates[[ gid ]]$high, c( "x", "y" )[ which( high ) ] )
        key
    }

    landmarks <- landmark.channels( stained, species )
    side.scatter <- grep( "^SSC.*A$", names( map ), value = TRUE )
    origin <- origin.channels( stained )
    scatter <- function( pattern ) { hit <- grep( pattern, names( map ), value = TRUE ); if ( length( hit ) ) hit[ 1L ] }
    new.signs <- function( definition, known ) {
        s <- parse.signs( definition )
        s <- s[ !duplicated( paste( plain.marker( names( s ) ), s ) ) ]
        relation <- mapply( marker.sign.relation, names( s ), s, MoreArgs = list( known = known ) )
        list( signs = s[ relation == "new" ], contradicts = names( s )[ relation == "contradicts" ] )
    }

    for ( i in order( lengths( strsplit( plan$path, plan.sep, fixed = TRUE ) ) ) ) {
        path <- plan$path[ i ]
        definition <- plan$gate_markers[ i ]
        if ( is.na( definition ) || !nzchar( definition ) ) next
        type <- plan$cell_type[ i ]
        up <- parent.of( path )
        direct <- !nzchar( up ) || up %in% names( built )
        if ( !direct && ( is.na( type ) || startsWith( definition, "not " ) ) ) {
            note( i, "not built: the population above is not" )
            next
        }
        while ( nzchar( up ) && !( up %in% names( built ) ) ) up <- parent.of( up )
        on <- built[[ if ( nzchar( up ) ) up else "<top>" ]]
        if ( !direct ) note( i, sprintf( "gated from %s", if ( nzchar( up ) ) sub( "^.* > ", "", up ) else "all events" ) )
        if ( definition == "same" ) {
            built[[ path ]] <- on
            plan$gate[ i ] <- on$key
            next
        }

        key <- NA_character_
        known <- on$known
        if ( definition == "scatter:lymphocytes" ) {
            x <- scatter( "^FSC.*A$" ); y <- scatter( "^SSC.*A$" )
            if ( is.null( x ) || is.null( y ) ) {
                note( i, "no scatter channels; same as the population above" )
                key <- on$key
            } else key <- place( on, "lymphocytes", plan$population[ i ], "inside",
                                 list( gate.type = "free", algorithm = "lymphocytes", gate.marker.x = x, gate.marker.y = y,
                                       gate.param = list( landmarks = landmarks[ setdiff( names( landmarks ), c( "viability", "cd45" ) ) ] ) ), type )
        } else if ( startsWith( definition, "scatter:" ) ) {
            cells <- definition == "scatter:cells"
            pairs <- if ( cells ) list( c( "^FSC.*A$", "^SSC.*A$" ) ) else list( c( "^FSC.*A$", "^FSC.*H$" ), c( "^SSC.*A$", "^SSC.*H$" ) )
            for ( p in pairs ) {
                x <- scatter( p[ 1L ] ); y <- scatter( p[ 2L ] )
                id <- paste( "scatter", x, y )
                if ( is.null( x ) || is.null( y ) || id %in% on$scatter ) next
                key <- place( on, id, plan$population[ i ], "inside",
                              c( list( gate.type = if ( cells ) "free" else "singlets",
                                       algorithm = if ( !cells ) "singlets_mixture" else if ( is.null( landmarks ) ) "cells" else "landmarks",
                                       gate.marker.x = x, gate.marker.y = y ),
                                 if ( cells && !is.null( landmarks ) ) list( gate.param = c(
                                     list( landmarks = landmarks ), if ( sample != "default" ) list( sample = sample ) ) ) ), type )
                on$scatter <- c( on$scatter, id )
                if ( cells && is.null( landmarks ) ) {
                    note( i, "no lymphocyte marker is stained to find the cells by; the gate is a rectangle" )
                    message( sprintf( "Gate for '%s' is a rectangle: no lymphocyte marker is stained to find the cells by.",
                                      plan$population[ i ] ) )
                }
                break
            }
            if ( is.na( key ) ) {
                note( i, "no further scatter channels; same as the population above" )
                key <- on$key
            }
        } else if ( startsWith( definition, "not " ) ) {
            other <- substring( definition, 5L )
            j <- which( vapply( plan$path, parent.of, "" ) == parent.of( path ) &
                        ( plan$population == other | plan$cell_type %in% other ) & !is.na( plan$gate_markers ) &
                        !startsWith( as.character( plan$gate_markers ), "not " ) )[ 1L ]
            d <- if ( !is.na( j ) ) plan$gate_markers[ j ] else if ( other %in% db$cell_type ) usable.definition( other, db, stained, known ) else NA
            s <- if ( !is.na( d ) && !grepl( "^(scatter:|not |any |clean |same)", d ) ) new.signs( d, known )$signs
            if ( length( s ) %in% 1:2 ) {
                key <- by.signs( on, s, plan$population[ i ], type )
                if ( !is.na( key ) ) {
                    gid <- gate.of( key )
                    name <- name.of( key )
                    region <- gates[[ gid ]]$populations[[ name ]]$region
                    gates[[ gid ]]$populations[[ name ]]$region <- if ( length( s ) == 1L ) setdiff( c( "above", "below" ), region )
                        else paste( setdiff( ag.quadrant.regions, region ), collapse = "|" )
                    if ( length( s ) == 1L && !( s %in% c( "hi", "dim" ) ) )
                        known[ plain.marker( names( s ) ) ] <- if ( s == "+" ) "-" else "+"
                }
            } else note( i, sprintf( "not built: the rest after '%s' needs one or two markers", other ) )
        } else if ( startsWith( definition, "any " ) ) {
            key <- by.signs( on, parse.signs( substring( definition, 5L ) ), plan$population[ i ], type )
            if ( is.na( key ) ) note( i, "not built: two of its markers share a dye" ) else
                gates[[ gate.of( key ) ]]$populations[[ name.of( key ) ]]$region <-
                    either.quadrants( gates[[ gate.of( key ) ]]$populations[[ name.of( key ) ]]$region )
        } else if ( startsWith( definition, "clean " ) ) {
            before <- names( gates )
            key <- by.signs( on, parse.signs( substring( definition, 7L ) ), plan$population[ i ], type )
            if ( is.na( key ) ) note( i, "not built: two of its markers share a dye" )
            for ( id in setdiff( names( gates ), before ) ) gates[[ id ]]$clean <- TRUE
            known <- extend.signs( known, definition )
        } else {
            s <- new.signs( definition, known )
            off <- names( s$signs )[ !( plain.marker( names( s$signs ) ) %in% names( stained ) ) ]
            if ( length( off ) ) {
                note( i, paste( "not built: not stained:", paste( off, collapse = ", " ) ) )
            } else if ( length( s$contradicts ) ) {
                note( i, sprintf( "not built: %s contradicts a population above", paste( s$contradicts, collapse = ", " ) ) )
            } else if ( length( s$signs ) == 0L ) {
                note( i, "same as the population above" )
                key <- on$key
            } else {
                key <- by.signs( on, s$signs, plan$population[ i ], type )
                if ( is.na( key ) ) note( i, "not built: two of its markers share a dye" )
                else if ( is.stand.in( type, s$signs, known, db ) || isTRUE( ag.stacked.parents[ type ] == on$type ) )
                    gates[[ gate.of( key ) ]]$populations[[ name.of( key ) ]]$stand.in <- TRUE
                else if ( is.part.of.type( path, length( s$signs ), plan ) )
                    gates[[ gate.of( key ) ]]$populations[[ name.of( key ) ]]$subset <- TRUE
                known <- extend.signs( known, definition )
            }
        }
        if ( is.na( key ) ) next
        plan$gate[ i ] <- key
        built[[ path ]] <- list( key = key, known = known, scatter = on$scatter, base = if ( is.na( type ) ) on$base else known,
                                 type = if ( is.na( type ) || !( type %in% db$cell_type ) ) on$type else type )
    }
    if ( length( gates ) == 0L )
        stop( "No population of the plan can be gated." )

    # Names for the gates, then keys "gate/population".
    pops <- vapply( gates, function( g ) {
        n <- names( g$populations )
        paste( c( utils::head( n, 4L ), if ( length( n ) > 4L ) sprintf( "%d more", length( n ) - 4L ) ), collapse = " & " ) }, character( 1 ) )
    above <- vapply( gates, function( g ) name.of( g$on ), character( 1 ) )
    title <- ifelse( pops %in% pops[ duplicated( pops ) ] & nzchar( above ), sprintf( "%s (%s)", pops, above ), pops )
    title <- make.unique( unname( title ), sep = " " )
    names( title ) <- names( gates )
    final <- function( key ) unname( ifelse( nzchar( key ), population.key( title[ gate.of( key ) ], name.of( key ) ), key ) )

    defs <- lapply( names( gates ), function( id ) {
        g <- gates[[ id ]]
        on <- if ( nzchar( g$on ) ) c( title[[ gate.of( g$on ) ]], name.of( g$on ) )
        c( list( gate.name = title[[ id ]], gate.number = match( id, names( gates ) ), gate.type = g$gate.type,
                 gate.marker.x = g$gate.marker.x, gate.marker.y = g$gate.marker.y, parent.gate = on[ 1L ], parent.popul = on[ 2L ],
                 populations = g$populations, algorithm = g$algorithm %||% "blend", gate.param = g$gate.param %||% list() ) )
    } )
    names( cell.types ) <- final( names( cell.types ) )
    types <- population.cell.types( defs, cell.types, table, species )
    types[ types == "Viable cells" ] <- "Leukocyte"
    # Only the populations that the plan names: a part of a gate that merely
    # leads to one of them also has its type.
    planned <- stats::setNames( plan$cell_type, final( plan$gate ) )
    tissue <- db[ planned, "tissue" ]
    tissue[ is.na( tissue ) ] <- ""
    reason <- list()
    for ( k in seq_along( defs ) ) {
        if ( isTRUE( gates[[ k ]]$clean ) ) {
            defs[[ k ]] <- clean.up.gate( defs[[ k ]], types, map )
            next
        }
        chosen <- recommend.for.types( defs[[ k ]], defs, map, types, table )
        g <- chosen$gate.def
        for ( axis in gates[[ k ]]$high ) {
            s <- if ( g$gate.type == "2dsep" ) paste0( ".", axis ) else ""
            g$gate.param[[ paste0( "mixture.components", s ) ]] <- 3L
            g$gate.param[[ paste0( "mixture.cut", s ) ]] <- "upper"
            g$gate.param[ paste0( c( "replicate.", "expected.", "borrowed." ), axis ) ] <- NULL
            if ( g$gate.type == "2dsep" ) g$gate.param[[ paste0( "algorithm.", axis ) ]] <- "mixture"
            if ( axis == "x" ) g$algorithm <- "mixture"
            chosen$reason[[ axis ]] <- "the brighter part of the positive cells"
        }
        above <- parent.line( g, defs, types )
        chosen <- apply.marker.rules( g, above, map, chosen$reason, species, types )
        chosen <- apply.origin.rules( chosen$gate.def, origin, chosen$reason )
        # A few dead cells lie beyond the tail of the living ones.
        if ( "Viable cells" %in% planned[ population.key( g$gate.name, names( g$populations ) ) ] ) {
            chosen$gate.def$gate.param$stop.at.valley <- TRUE
            if ( species == "human" ) chosen$gate.def <- slope.along.scatter( chosen$gate.def, side.scatter )
        }
        g <- apply.tail.fractions( chosen$gate.def, planned, species )
        rule <- find.split.rule( g, above[ !is.na( above ) ][ 1L ], map )
        if ( !is.null( rule ) ) {
            for ( axis in if ( is.null( rule$other ) ) rule$axis else threshold.axes( g ) )
                g$gate.param[ paste0( c( "algorithm.", "mixture.components.", "mixture.cut.", "replicate.", "expected.", "borrowed." ), axis ) ] <- NULL
            g$gate.param[ c( "mixture.components", "mixture.cut" ) ] <- NULL
            g <- give.split.boundary( g, rule )
            g$algorithm <- g$gate.param$algorithm.x %||% rule$algorithm
            chosen$reason[[ rule$axis ]] <- sprintf( "%s on the cells negative for the other marker, robust tail on the positive ones", rule$algorithm )
        } else if ( g$gate.type == "2dsep" ) g <- give.slopes( g, map )
        g <- give.bright.outline( g, planned, map )
        for ( p in names( g$populations ) ) {
            lives.in <- unique( tissue[ names( planned ) %in% population.key( g$gate.name, p ) ] )
            if ( length( lives.in ) == 1L && nzchar( lives.in ) ) g$populations[[ p ]]$tissue <- lives.in
        }
        defs[[ k ]] <- g
        if ( length( chosen$reason ) ) reason[[ g$gate.name ]] <- chosen$reason
    }

    for ( k in seq_along( defs ) ) {
        name <- defs[[ k ]]$gate.name
        steadier <- threshold.from.steadier( list( gate.def = defs[[ k ]], reason = reason[[ name ]] ), defs, map, types, table )
        defs[[ k ]] <- steadier$gate.def
        reason[[ name ]] <- steadier$reason
    }

    defs <- give.lead.marker( defs, types, stained, species )
    passed <- pass.down.thresholds( defs, types, map, reason )
    defs <- passed$gate.defs
    reason <- passed$reason
    for ( k in seq_along( defs ) ) {
        name <- defs[[ k ]]$gate.name
        naive <- naive.threshold( list( gate.def = defs[[ k ]], reason = reason[[ name ]] ), defs, map, types, table, species )
        defs[[ k ]] <- naive$gate.def
        if ( length( naive$reason ) ) reason[[ name ]] <- naive$reason
    }
    defs <- give.transitional.outline( defs, planned, map )
    straight <- unlist( lapply( defs, function( g ) if ( identical( g$gate.type, "2dsep" ) && !identical( g$gate.param$outline, "diagonal" ) )
        population.key( g$gate.name, names( g$populations ) ) ) )
    for ( i in which( plan$cell_type %in% names( ag.transitional$populations ) & final( plan$gate ) %in% straight & species == "human" ) )
        note( i, sprintf( "straight thresholds; the diagonal gate needs %s, gated on IgD and CD27", ag.transitional$naive ) )
    defs <- replicate.origin.gates( defs, origin )

    model <- new.agmodel( defs, channel.map = as.list( map ), metadata = list( species = species, backgating = TRUE ) )
    done <- !is.na( plan$gate )
    plan$gate[ done ] <- final( plan$gate[ done ] )
    skipped <- plan$population[ !done ]
    message( sprintf( "%d gate(s) for %d of %d populations.", length( defs ), sum( done ), nrow( plan ) ) )
    if ( length( skipped ) )
        message( sprintf( "Not built (see the plan's notes): %s", paste( unique( skipped ), collapse = ", " ) ) )
    attr( model, "plan" ) <- plan
    attr( model, "reason" ) <- reason
    model
}
