# marker_expression.R
#
# Expected expression of markers by cell type, and the choice of threshold
# algorithms from it.
#
# inst/extdata/marker_expression.csv has one row per cell type and marker
# (cell types and markers named as in cell_type_database.csv):
#   percent_positive   cells above the marker's threshold, averaged over the
#                      studies on the logit scale; percent_low and
#                      percent_high are the lowest and highest study (with
#                      one study, all three are over its samples)
#   peaks              density peaks of the marker on the cell type
#   level              median brightness, from 1 (negative cells) to 10 (the
#                      brightest cell type) of that marker; level_negative and
#                      level_positive are the medians of the cells below and
#                      above the threshold, level_sd the standard deviation of
#                      level between studies (with one study, its samples)
#   studies, sources   number of studies and their names; "set by hand" where the
#                      percentage is a chosen starting point.  CD28 is one:
#                      surface staining can miss it on most T cells.  Its
#                      subsets have no entry and use the one of CD4 or CD8.
# Human markers without flow cytometry data have percentages from other public
# data, the first of these that has the marker: antibodies counted by sequencing
# with "BD AbSeq"; on T, B and NK cells an antibody screen by mass cytometry,
# "LEGENDScreen (Amir 2019)", doi 10.3389/fimmu.2019.01315, four donors; and
# "CITE-seq (Hao 2021)".  Those under 10% are entered as 10% in a single peak,
# since they do not tell a rare marker from a weak antibody; percent_low and
# percent_high keep the estimates.  They have no level.  Where the screen and
# CITE-seq differ by more than 20 points on T, B or NK cells, their subsets have
# no entry and use the one of the population above.  CD39 and CCR6 have flow cytometry
# data, but their percentages on B cells, monocytes (CD39) and the populations
# above them are medians of public data sets counted by sequencing; subsets
# without an entry use the one of the population above.
# Mouse macrophages, monocytes, granulocytes and dendritic cells have percentages
# from two public data sets, Zenodo 22228367 (lung of four naive mice) and 5593273
# (lung, liver and gut of ageing mice), measured on the cells that this package
# gates.  Neither has FMO controls.  Macrophages are autofluorescent and seem to
# carry markers that they lack, so markers they are not known for have no entry, and
# neither have those on which the two sets differ by more than 40 points.
#
# Choice for a marker on a parent population:
#   1. When a population of the gate is a cell type that is much brighter than
#      the parent's own positive cells (by ag.expression$high.margin levels),
#      the threshold has to lie above those positive cells: a 3-component
#      mixture, cut between its upper two components.
#   2. Else the threshold is calculated where both populations are clear: a
#      2-component mixture on the nearest population, from the parent upwards,
#      with 10 to 90% positive cells and at least two peaks.
#   3. Else by the parent's percentage: under 10% robust_tail, up to 50% blend,
#      over 90% on it and on every population above, positive_tail.
#      Over 50% in a single peak, that peak is the positive cells and does not
#      show where the negative ones are: the nearest population above with at
#      most 50% is used, by the same limits, or, without one, blend on the
#      largest population with a cell type.
#   4. Where 2 or 3 would leave the T, B or NK cells for a larger population
#      above them, or find no negative cells at all, the threshold is taken from
#      the one of the other two of these three with the fewest positive cells,
#      by the limits of 2 and 3.  They resemble the gated cells more than all
#      leukocytes do.  Where neither has enough negative cells, 2 and 3 stand.
#   5. MAIT cells vary much in number and activation between donors.  A gate with
#      one marker whose threshold 1 to 4 would calculate on them takes the one of
#      the CD4 Tconv cells (ag.expression$steadier), or, where the model does not
#      gate those, of the population above: copied from their gate on the marker,
#      or, without one, calculated on them by 1 to 4.
#   6. Activation markers on CD4 and CD8 T cells: where the model gates the naive cells
#      of the lineage, the threshold is the robust tail of the naive cells
#      (naive.threshold()), the same for all its subsets, regulatory T cells
#      included.  Markers that most naive cells carry (ag.expression$on.naive, and by
#      the table) and markers with a rule of their own are left to 1 to 5.
#      Human naive T cells often carry CD38, so its threshold is the mixture on the
#      central and effector memory CD4 T cells (ag.expression$on.memory), one for all
#      T cells.  For HLA-DR the tail of the naive cells has an upper limit
#      (ag.expression$limited): where their background is wide, the tail can lie above
#      all cells.
# A marker without an entry gets the blend algorithm.
#
# A threshold calculated on the parent itself, or by rule 5 on a steadier
# population, is marked as chosen this way (gate.param$expected.x/y).  When the gate is trained, the cells can overrule the
# choice (population_shape.R).  The viability dye is not marked: its threshold is set
# before there is a clean population to compare with.

ag.expression <- list(
    rare          = 10,
    common        = 90,
    majority      = 50,
    high.margin   = 2,
    high.positive = 5,
    lymphocytes   = c( "T cell", "B cell", "NK" ),
    steadier      = c( MAIT = "CD4 Tconv" ),
    naive         = list( CD4 = "Na\u00efve CD4 Tconv", CD8 = c( "Na\u00efve CD8", "Na\u00efve CD8 Tconv" ) ),
    on.naive      = c( "CD2", "CD3", "TCRab", "TCRbeta", "CD5", "CD6", "CD7", "CD27", "CD28", "CD31", "CD45", "CD45RA",
                       "CD45RB", "CD62L", "CD90", "CD90.2", "CD127", "CCR7", "Bcl-2", "LEF1", "TCF1" ),
    on.memory     = list( human = "CD38" ),
    memory        = c( "CD4 Tconv CM", "CD4 Tconv EM" ),
    limited       = c( `HLA-DR` = 0.005 )
)


#' Expected marker expression by cell type
#'
#' @title Marker Expression
#'
#' @description
#' The expression table that \code{\link{recommend.algorithm}} uses; its
#' columns are described in the header of \code{marker_expression.R}.
#'
#' @param file CSV file; by default the table shipped with the package.
#' @param species "human" or "mouse".  A table without a species column counts
#'   for both.
#'
#' @return Data frame, one row per cell type and marker.
#'
#' @export
marker.expression <- function( file = system.file( "extdata", "marker_expression.csv", package = "AutoGating" ),
                               species = "human" ) {
    table <- utils::read.csv( file, encoding = "UTF-8", stringsAsFactors = FALSE )
    needed <- c( "cell_type", "marker", "percent_positive", "peaks", "level", "level_positive" )
    missing <- setdiff( needed, names( table ) )
    if ( length( missing ) )
        stop( "The expression table lacks: ", paste( missing, collapse = ", " ), "." )
    if ( is.null( table$species ) ) table else table[ of.species( table$species, species ), ]
}


#' Comparable form of a name
#'
#' @title Plain Name
#'
#' @param x Character vector.
#'
#' @return Lower-case letters, digits, "+" and "-" only, without accents and
#'   without a plural or the word "cells" at the end.
#'
#' @keywords internal
plain.name <- function( x ) {
    x <- tolower( gsub( "\u00ef", "i", enc2utf8( as.character( x ) ), fixed = TRUE ) )
    x <- gsub( "[^a-z0-9+-]", "", x )
    sub( "(cells?|s)$", "", x )
}


#' Cell types of a model's populations
#'
#' @title Population Cell Types
#'
#' @description
#' Matches population names to the cell types of the expression table, by name
#' or by an alias (\code{inst/extdata/cell_type_aliases.csv}); case,
#' punctuation, accents and a final "cells" are ignored.  Viable cells count as
#' leukocytes, for panels without CD45.
#'
#' @param gate.defs List of gate definitions.
#' @param cell.types Optional named character vector, population key to cell
#'   type, for populations whose name does not say what they are.
#' @param table Expression table.
#' @param species Species of the cell types, "human" or "mouse".
#'
#' @return Named character vector, population key to cell type, of the
#'   populations recognised.
#'
#' @export
population.cell.types <- function( gate.defs, cell.types = NULL, table = marker.expression( species = species ),
                                   species = "human" ) {
    keys <- population.keys( gate.defs )
    by.name <- gates.by.name( gate.defs )
    names.of <- vapply( keys, function( k ) parse.population.key( k, by.name )[ 2L ], character( 1 ) )
    aliases <- cell.type.aliases( species )
    known <- unique( table$cell_type )
    from <- plain.name( c( known, aliases$alias ) )
    to <- c( known, aliases$cell_type )
    found <- stats::setNames( to[ match( plain.name( names.of ), from ) ], keys )
    unknown <- setdiff( names( cell.types ), keys )
    if ( length( unknown ) )
        warning( "No such population: ", paste( unknown, collapse = ", " ), ".", call. = FALSE )
    given <- cell.types[ names( cell.types ) %in% keys ]
    found[ names( given ) ] <- unname( given )
    found[ !is.na( found ) ]
}


#' Expected expression of a channel on a cell type
#'
#' @title Expression Entry
#'
#' @param table Expression table.
#' @param cell.type Cell type.
#' @param antigen Antigen of the channel; several, joined by "_", when
#'   antigens told apart by lineage share a dye.  The first with an entry for
#'   the cell type is used.
#'
#' @return One row of \code{table}, or \code{NULL}.
#'
#' @keywords internal
expression.entry <- function( table, cell.type, antigen ) {
    rows <- which( table$cell_type == cell.type )
    for ( a in unique( c( antigen, strsplit( antigen, "_", fixed = TRUE )[[ 1L ]] ) ) ) {
        i <- rows[ gsub( "[^a-z0-9]", "", tolower( table$marker[ rows ] ) ) == gsub( "[^a-z0-9]", "", tolower( a ) ) ]
        if ( length( i ) )
            return( table[ i[ 1L ], ] )
    }
    NULL
}


#' Choose how one threshold is calculated
#'
#' @title Choose Threshold
#'
#' @param antigen Antigen of the channel.
#' @param line Named character vector: the parent population and those above
#'   it, nearest first, population key to cell type (\code{NA} when not
#'   recognised).
#' @param daughters Cell types of the gate's populations above the threshold.
#' @param table Expression table.
#' @param others Named character vector like \code{line}: the T, B and NK cells
#'   that are not on it.
#'
#' @return List with \code{algorithm}; \code{components} and \code{cut} of a
#'   mixture; \code{population}, the key of the population the threshold is
#'   calculated on, \code{NULL} for the parent; and \code{reason}.
#'
#' @keywords internal
choose.threshold <- function( antigen, line, daughters, table, others = character( 0 ) ) {
    chosen <- choose.threshold.on.line( antigen, line, daughters, table )
    lymphocyte <- which( line %in% ag.expression$lymphocytes )
    if ( length( lymphocyte ) == 0L || length( others ) == 0L )
        return( chosen )
    used <- match( chosen$population %||% names( line )[ 1L ], names( line ) )
    if ( used <= max( lymphocyte ) && !identical( chosen$algorithm, "positive_tail" ) )
        return( chosen )
    entries <- Filter( Negate( is.null ), lapply( others, expression.entry, table = table, antigen = antigen ) )
    if ( length( entries ) == 0L )
        return( chosen )
    percent <- vapply( entries, function( e ) as.numeric( e$percent_positive ), numeric( 1 ) )
    peaks <- vapply( entries, function( e ) as.numeric( e$peaks ), numeric( 1 ) )
    usable <- percent <= ag.expression$majority | percent <= ag.expression$common & peaks >= 2
    if ( !any( usable ) )
        return( chosen )
    from <- names( which.min( percent[ usable ] ) )
    mixture <- percent[[ from ]] >= ag.expression$rare && peaks[[ from ]] >= 2
    c( list( algorithm = if ( mixture ) "mixture" else if ( percent[[ from ]] >= ag.expression$rare ) "blend" else "robust_tail" ),
       if ( mixture ) list( components = 2L, cut = "outer" ),
       list( population = from, reason = sprintf( "%s; %s%% on %s, which has negative cells",
             sub( ";.*", "", chosen$reason ), format( signif( percent[[ from ]], 2 ) ), others[[ from ]] ) ) )
}


#' Choose a threshold from the parent and those above
#'
#' @title Choose Threshold on Line
#'
#' @inheritParams choose.threshold
#'
#' @return As \code{\link{choose.threshold}}.
#'
#' @keywords internal
choose.threshold.on.line <- function( antigen, line, daughters, table ) {
    entries <- lapply( line, function( type ) if ( !is.na( type ) ) expression.entry( table, type, antigen ) )
    known <- which( lengths( entries ) > 0L )
    if ( length( known ) == 0L )
        return( list( algorithm = "blend", reason = sprintf( "no expected expression of %s on this population or those above", antigen ) ) )
    percent <- vapply( entries, function( e ) if ( is.null( e ) ) NA_real_ else e$percent_positive, numeric( 1 ) )
    peaks <- vapply( entries, function( e ) if ( is.null( e ) ) NA_real_ else as.numeric( e$peaks ), numeric( 1 ) )
    says <- function( i ) sprintf( "%s expected %s%% positive on %s", antigen, format( signif( percent[ i ], 2 ) ), line[ i ] )
    on <- function( i ) if ( i > 1L ) names( line )[ i ]
    own <- known[ 1L ]

    for ( d in daughters ) {
        bright <- expression.entry( table, d, antigen )
        if ( !is.null( bright ) && percent[ own ] >= ag.expression$high.positive &&
             isTRUE( bright$level >= entries[[ own ]]$level_positive + ag.expression$high.margin ) )
            return( list( algorithm = "mixture", components = 3L, cut = "upper", reason = sprintf(
                "%s is brighter on %s (level %.1f) than on the positive cells of %s (%.1f)",
                antigen, d, bright$level, line[ own ], entries[[ own ]]$level_positive ) ) )
    }

    common <- percent >= ag.expression$rare & percent <= ag.expression$common
    clear <- which( common & peaks >= 2 )
    if ( length( clear ) )
        return( list( algorithm = "mixture", components = 2L, cut = "outer", population = on( clear[ 1L ] ),
                      reason = paste0( says( clear[ 1L ] ), ", in two peaks" ) ) )
    i <- which( percent <= ag.expression$majority )[ 1L ]
    if ( is.na( i ) && all( percent[ known ] > ag.expression$common ) )
        return( list( algorithm = "positive_tail", population = on( own ), reason = paste0( says( own ), ", in one peak" ) ) )
    if ( is.na( i ) ) {
        top <- max( which( !is.na( line ) ) )
        return( list( algorithm = "blend", population = on( top ),
                      reason = sprintf( "%s, in one peak; calculated on %s", says( own ), line[ top ] ) ) )
    }
    list( algorithm = if ( percent[ i ] < ag.expression$rare ) "robust_tail" else "blend",
          population = if ( i != own ) on( i ),
          reason = if ( i == own ) says( i ) else paste0( says( own ), "; ", says( i ) ) )
}


#' Choose the threshold algorithms of a gate
#'
#' @title Recommend Algorithm
#'
#' @description
#' Chooses, for each threshold of a gate, the algorithm and the population it
#' is calculated on from the expected expression of the marker
#' (\code{\link{marker.expression}}; the rules are in the header of
#' \code{marker_expression.R}).  Cell types come from the population names
#' (\code{\link{population.cell.types}}).  A marker without an entry gets
#' \code{"blend"}; a manual threshold is kept.
#'
#' @param gate.def Gate definition, with its populations named.
#' @param gate.defs List of the model's gate definitions.
#' @param channel.map Named list or vector, channel to antigen.
#' @param cell.types See \code{\link{population.cell.types}}.
#' @param table Expression table.
#' @param species Species of the cell types, "human" or "mouse"; a model made
#'   by \code{\link{build.gating.model}} has it in \code{metadata$species}.
#'
#' @return List with \code{gate.def}, the definition with the algorithms set,
#'   and \code{reason}, a named character vector with the reason for each axis
#'   (empty for gates without thresholds).
#'
#' @examples
#' \dontrun{
#' chosen <- recommend.algorithm( model$gate.definitions[[ 1 ]],
#'                                model$gate.definitions, model$channel.map )
#' chosen$reason
#' }
#'
#' @export
recommend.algorithm <- function( gate.def, gate.defs, channel.map, cell.types = NULL,
                                 table = marker.expression( species = species ), species = "human" ) {
    keys <- names( cell.types ) %in% population.keys( gate.defs )
    if ( any( !keys & !( names( cell.types ) %in% population.keys( list( gate.def ) ) ) ) )
        warning( "No such population: ", paste( names( cell.types )[ !keys ], collapse = ", " ), ".", call. = FALSE )
    types <- population.cell.types( gate.defs, cell.types[ keys ], table, species )
    own <- population.cell.types( list( gate.def ), cell.types[ names( cell.types ) %in% population.keys( list( gate.def ) ) ], table, species )
    types[ names( own ) ] <- own
    chosen <- recommend.for.types( gate.def, gate.defs, channel.map, types, table )
    chosen <- threshold.from.steadier( chosen, gate.defs, channel.map, types, table )
    chosen <- naive.threshold( chosen, gate.defs, channel.map, types, table, species )
    apply.origin.rules( chosen$gate.def, origin.channels( stained.channels( channel.map ) ), chosen$reason )
}


#' Parent populations of a gate with their cell types
#'
#' @title Parent Line
#'
#' @inheritParams recommend.for.types
#'
#' @return Named character vector, population key to cell type, nearest first.
#'
#' @keywords internal
parent.line <- function( gate.def, gate.defs, types ) {
    by.name <- gates.by.name( gate.defs )
    line <- character( 0 )
    g <- gate.def
    while ( !is.null( g ) && has.value( g$parent.gate ) ) {
        line <- c( line, population.key( g$parent.gate, g$parent.popul %||% "" ) )
        g <- by.name[[ g$parent.gate ]]
    }
    stats::setNames( types[ line ], line )
}


#' Populations that are the T, B or NK cells of a model
#'
#' @title Lymphocyte Populations
#'
#' @description
#' Several populations can have the type of one cell type: those that merely
#' lead to it are typed by their markers.  Where one of them bears the cell
#' type's own name, only that one counts.
#'
#' @param types Named character vector, population key to cell type.
#'
#' @return Population keys.
#'
#' @keywords internal
lymphocyte.populations <- function( types ) {
    unlist( lapply( ag.expression$lymphocytes, function( type ) {
        keys <- names( types )[ which( types == type ) ]
        own <- plain.name( sub( "^.*/", "", keys ) ) == plain.name( type )
        if ( any( own ) ) keys[ own ] else keys
    } ) )
}


#' T, B and NK cells gated beside a gate's parent
#'
#' @title Other Lymphocytes
#'
#' @inheritParams recommend.for.types
#' @param line Result of \code{\link{parent.line}}.
#'
#' @return Named character vector, population key to cell type: the T, B and
#'   NK cells of the model that are not on \code{line} and do not depend on
#'   this gate.  Empty when none of the three is on \code{line}.
#'
#' @keywords internal
other.lymphocytes <- function( gate.def, gate.defs, types, line ) {
    keys <- lymphocyte.populations( types )
    if ( !any( keys %in% names( line ) ) )
        return( character( 0 ) )
    keys <- keys[ !( types[ keys ] %in% types[ intersect( keys, names( line ) ) ] ) ]
    keys <- keys[ !duplicated( types[ keys ] ) ]
    types[ independent.populations( keys, gate.def, gate.defs ) ]
}


#' Populations that do not depend on a gate
#'
#' @title Independent Populations
#'
#' @param keys Character vector of population keys.
#' @param gate.def Gate definition.
#' @param gate.defs List of gate definitions of the hierarchy.
#'
#' @return Those of \code{keys} whose gate, and every gate it depends on, is not
#'   \code{gate.def}.
#'
#' @keywords internal
independent.populations <- function( keys, gate.def, gate.defs ) {
    by.name <- gates.by.name( gate.defs )
    independent <- vapply( keys, function( key ) {
        open <- parse.population.key( key, by.name )[ 1L ]
        seen <- character( 0 )
        while ( length( open ) ) {
            seen <- c( seen, open )
            open <- setdiff( unlist( lapply( by.name[ open ], gate.dependencies ) ), seen )
            open <- intersect( open, names( by.name ) )
        }
        !( gate.def$gate.name %in% seen )
    }, logical( 1 ) )
    keys[ independent ]
}


#' Take the threshold of a gate from a steadier population
#'
#' @title Threshold from a Steadier Population
#'
#' @description
#' A threshold calculated on a cell type that varies much between donors moves
#' with the donors at hand.  For the parents named in
#' \code{ag.expression$steadier}, a gate with one marker whose threshold would be
#' calculated on the parent takes the one of a larger population.
#'
#' @param chosen List with \code{gate.def} and \code{reason}, the choice for the
#'   gate itself (\code{\link{recommend.for.types}}).
#' @param gate.defs List of gate definitions of the hierarchy, with their
#'   algorithms chosen.
#' @param channel.map Named list channel -> marker name.
#' @param types Named character vector, population key to cell type.
#' @param table Expression table.
#'
#' @return \code{chosen}, with the threshold copied from the gate for the same
#'   marker on the steadier population, or calculated on that population when
#'   there is no such gate.
#'
#' @keywords internal
threshold.from.steadier <- function( chosen, gate.defs, channel.map, types, table ) {
    gate.def <- chosen$gate.def
    single <- function( g ) gate.type.of( g ) %in% ag.threshold.types && identical( threshold.axes( g ), "x" ) &&
        ( g$gate.param$mixture.components %||% 2L ) <= 2L && !has.value( g$gate.param$within.x )
    if ( !single( gate.def ) || !has.value( gate.def$gate.param$expected.x ) )
        return( chosen )
    line <- parent.line( gate.def, gate.defs, types )
    if ( !( line[ 1L ] %in% names( ag.expression$steadier ) ) )
        return( chosen )
    wanted <- names( types )[ types %in% ag.expression$steadier[[ line[[ 1L ]] ]] ]
    source <- c( independent.populations( wanted, gate.def, gate.defs ), names( line )[ -1L ][ !is.na( line[ -1L ] ) ] )
    if ( length( source ) == 0L )
        return( chosen )
    source <- source[ 1L ]
    on.source <- function( g ) {
        key <- parse.population.key( source )
        g$parent.gate <- key[ 1L ]
        g$parent.popul <- key[ 2L ]
        g
    }
    same <- Filter( function( g ) g$gate.name != gate.def$gate.name && single( g ) &&
        identical( g$gate.marker.x, gate.def$gate.marker.x ) &&
        identical( population.key( g$parent.gate %||% "", g$parent.popul %||% "" ), source ) &&
        length( independent.populations( population.key( g$gate.name, "" ), gate.def, gate.defs ) ), gate.defs )
    if ( length( same ) ) {
        gate.def$algorithm <- "replicate"
        gate.def$gate.param$replicate.x <- list( gate = same[[ 1L ]]$gate.name )
        gate.def$gate.param$expected.x <- NULL
    } else {
        other <- recommend.for.types( on.source( gate.def ), gate.defs, channel.map, types, table )$gate.def
        if ( !identical( other$algorithm, "replicate" ) )
            other <- threshold.on.population( other, "x", source )
        gate.def[ c( "algorithm", "gate.param" ) ] <- other[ c( "algorithm", "gate.param" ) ]
    }
    chosen$gate.def <- gate.def
    chosen$reason[[ "x" ]] <- sprintf( "%s vary between donors; threshold of the %s", line[[ 1L ]], types[[ source ]] )
    chosen
}


#' Replace tail thresholds on markers that most cells carry
#'
#' @title Avoid Tail on Positives
#'
#' @description
#' \code{tail} mirrors the negative population.  On a parent that is expected
#' to be mostly positive for the marker there may be too few negative cells to
#' find it, and the positive one is mirrored instead: the threshold ends above
#' all cells.  Those axes get the algorithm of
#' \code{\link{recommend.algorithm}}; the others are left as they are.
#'
#' @inheritParams recommend.for.types
#'
#' @return As \code{\link{recommend.algorithm}}, with reasons for the changed
#'   axes only.
#'
#' @keywords internal
avoid.tail.on.positives <- function( gate.def, gate.defs, channel.map, types, table ) {
    out <- list( gate.def = gate.def, reason = character( 0 ) )
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) )
        return( out )
    line <- parent.line( gate.def, gate.defs, types )
    two <- identical( gate.def$gate.type, "2dsep" )
    advice <- NULL
    for ( axis in threshold.axes( gate.def ) ) {
        channel <- axis.channel( gate.def, axis )
        if ( !identical( axis.algorithm( gate.def, axis ), "tail" ) ||
             has.value( gate.def$gate.param[[ paste0( "within.", axis ) ]] ) ) next
        entries <- lapply( line[ !is.na( line ) ], expression.entry, table = table,
                           antigen = as.character( channel.map[[ channel ]] %||% channel ) )
        nearest <- Filter( Negate( is.null ), entries )
        if ( length( nearest ) == 0L || nearest[[ 1L ]]$percent_positive <= ag.expression$majority ) next
        if ( is.null( advice ) )
            advice <- recommend.for.types( gate.def, gate.defs, channel.map, types, table )
        if ( two ) {
            for ( key in paste0( c( "algorithm.", "mixture.components.", "mixture.cut.", "replicate." ), axis ) )
                out$gate.def$gate.param[[ key ]] <- advice$gate.def$gate.param[[ key ]]
        } else {
            out$gate.def <- advice$gate.def
        }
        out$reason[[ axis ]] <- advice$reason[[ axis ]]
    }
    out
}


#' Choose algorithms with known cell types
#'
#' @title Recommend for Types
#'
#' @inheritParams recommend.algorithm
#' @param types Named character vector, population key to cell type, of the
#'   populations of the model and of \code{gate.def}
#'   (\code{\link{population.cell.types}}).
#'
#' @return As \code{\link{recommend.algorithm}}.
#'
#' @keywords internal
recommend.for.types <- function( gate.def, gate.defs, channel.map, types, table ) {
    out <- list( gate.def = gate.def, reason = character( 0 ) )
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) )
        return( out )
    line <- parent.line( gate.def, gate.defs, types )
    others <- other.lymphocytes( gate.def, gate.defs, types, line )
    regions <- population.regions( gate.def )
    two <- identical( gate.def$gate.type, "2dsep" )
    viability <- unlist( stained.channels( channel.map )[ "VIABILITY" ] )
    for ( axis in threshold.axes( gate.def ) ) {
        gp <- gate.def$gate.param %||% list()
        if ( has.value( gp[[ paste0( "fixed.threshold.", axis ) ]] ) ) {
            out$reason[[ axis ]] <- "manual threshold kept"
            next
        }
        above <- vapply( regions, function( r ) if ( two ) all( grepl( paste0( axis, "+" ), region.quadrants( r ), fixed = TRUE ) )
                         else identical( r, "above" ), logical( 1 ) )
        daughters <- types[ population.key( gate.def$gate.name, names( regions )[ above ] ) ]
        channel <- gate.def[[ paste0( "gate.marker.", axis ) ]]
        antigen <- as.character( channel.map[[ channel ]] %||% channel )
        chosen <- choose.threshold( antigen, line, unname( daughters[ !is.na( daughters ) ] ), table, others )

        s <- if ( two ) paste0( ".", axis ) else ""
        mixture <- identical( chosen$algorithm, "mixture" ) && chosen$components > 2L
        gp[[ paste0( "mixture.components", s ) ]] <- if ( mixture ) chosen$components
        gp[[ paste0( "mixture.cut", s ) ]] <- if ( mixture ) chosen$cut
        gp[[ paste0( "replicate.", axis ) ]] <- NULL
        if ( two ) gp[[ paste0( "algorithm.", axis ) ]] <- chosen$algorithm
        else gate.def$algorithm <- chosen$algorithm
        gp[[ paste0( "expected.", axis ) ]] <- if ( is.null( chosen$population ) && !( channel %in% viability ) ) chosen$algorithm
        gp[[ paste0( "borrowed.", axis ) ]] <- if ( isTRUE( chosen$population %in% names( others ) ) ) chosen$algorithm
        gate.def$gate.param <- gp
        if ( !is.null( chosen$population ) )
            gate.def <- threshold.on.population( gate.def, axis, chosen$population )
        out$reason[[ axis ]] <- chosen$reason
    }
    if ( two )
        gate.def$algorithm <- gate.def$gate.param$algorithm.x %||% gate.def$algorithm
    out$gate.def <- gate.def
    out
}

# Markers with a rule of their own, by the population that is split:
#   marker     the marker whose threshold it sets, or several with the same rule
#   on         cell types of the parent population
#   to         in place of on: cell types of which the gate selects one
#   algorithm, components, cut   as in the gate parameters
#   within     second marker of the gate and the side of it whose cells are used
#   beside     only for a gate on two markers, of which this is the other one
#   from       calculate on this population instead of the parent: one above it, or
#              else the first population of the model with this cell type
#   otherwise  algorithm used on the parent where the model has no such population
#   own        algorithm tried first on the parent; its threshold is used unless it lies
#              below the median of the cells of from, which lack the marker
#   tail       fraction of the cells of from left above a tail threshold, where it is
#              not the default
#   species    species the rule is for, both when absent
#   negatives.may.lack   lower the threshold where nearly all cells are positive
#              (threshold.without.negatives())
#   outline    by the second marker, "ellipse": in tissues where the dim cells form
#              a population of their own, their outline is used instead of the
#              thresholds (add.tissue.outlines())
#   lower.on   the first of these markers that is stained is shown beside the
#              marker, and its positive cells get a lower threshold where they
#              are dimmer (stepped.threshold())
#   straight   the threshold does not follow the other marker of the gate
#   settled    backgating does not move the threshold; a rule for "Cells" then also
#              holds for a gate at the top of the hierarchy
#   bright     the population is a small group brighter than cells that carry some
#              of the marker themselves: the threshold is the dip below it, and
#              algorithm is used where there is no dip (checked.on.parent())
#   rare       the same for a group so small that the dip shows only among the cells
#              beyond the edge of the negative ones (dip.beyond.edge())
#   pass.down  the gates below the same CD4 or CD8 T cells copy both thresholds of
#              the gate instead of calculating their own (pass.down.thresholds())
# CD45 divides the viable cells by a mixture: debris, erythrocytes and tissue
# cells can outnumber the leukocytes.  Without a viability gate above it, it is
# cut at the edge of the negative events, so that cells with little CD45
# (monocytes, basophils) are kept.
# CCR7 has three levels on memory CD4 T cells (absent, intermediate on central
# memory, high) and CD45RA three on CD8 T cells; the lowest two are parted.
# CD44 of the mouse rises gradually on CD4 T cells, and the naive cells alone have
# two levels in some stains, so neither all T cells nor a mixture show where the
# memory cells begin.  It does show on the CD62L+ cells, nearly all naive in the
# lymphoid organs of young mice and in two groups where central memory is common
# (threshold.naive()).  In tissues hardly any T cell carries CD62L, and a mixture
# would divide the negative ones, so CD62L is cut by the blend.  CD4 and CD8 T cells
# each have thresholds of their own; regulatory T cells, which are less clearly
# divided, and other gates below them copy these.
# CD123 leaves a gap below basophils and plasmacytoid dendritic cells that is
# found more reliably than the edge of the negative cells, which are a mixture
# of cell types.  Most conventional dendritic cells carry CD1c, so its negative
# cells are taken from all dendritic cells, and the CD56-negative cells of the
# natural killer gate from all cells that are neither T nor B cells.  Human dendritic
# cells often form one peak in CD56, and a cut made on them can fall below it.  Where it
# is lower than the middle of the B cells, which lack CD56, the robust tail of the
# B cells is used.  It leaves 1% of them above, as on natural killer cells, many of
# which are only a little brighter.
# CD15 and CD66b part the granulocytes from the other cells before natural killer,
# dendritic and innate lymphoid cells are gated: neutrophils carry CD16 and are
# bright in many channels.  T cells lack CD15, so their robust tail sets its cut: one
# calculated on a mixture of all these cells changes with the share of granulocytes
# and can fall among the natural killer cells.  Monocytes carry a little
# CD15, so neutrophils are taken out of the CD16+ ones at the robust tail of those
# without CD16.
# Plasmablasts are the brightest B cells in CD38, but memory B cells reach into
# the first cut.  Among the CD27+ CD38+ B cells they lack CD20, or, where CD20 is
# not stained, are the brighter part in CD38.
# Invariant natural killer T cells are a few bright cells, far fewer than the edge
# of the other T cells would add to them: they are cut at the dip below them.
# gamma-delta T cells are often too dim in TCRgd to stand clear of the other
# T cells, and are then cut by a mixture, which the blend uses where it fits.
# Macrophages of the mouse with little CD45 are parted from the others where they
# form a population of their own, else at the lower edge of the other leukocytes.
# On blood CD4 T cells the CXCR5+ and the PD-1+ cells are a shoulder on the
# negative ones, and the negative ones are not centred on zero for PD-1, so that
# the mirror image of their lower half ends beyond nearly all positive cells.
# The blend is cut where the shoulder begins.  Follicular regulatory cells are few
# and get the thresholds of the follicular helper cells.
# CD123 is often on the dye of a marker of natural killer cells
# (ag.stacked.parents).  Basophils are then gated once these are out, at the
# threshold found on dendritic cells, whose plasmacytoid ones are a clear CD123+
# group.  Human conventional dendritic cells carry some CD123 and CD141.  Plasmacytoid
# ones are parted from them at the gap in CD303 where it is stained, and cDC1 are the
# cells brighter for CD141 than the robust tail of the CD14+ monocytes.
# CD64, F4/80, Ly6C and Ly6G (or Gr-1) tell the myeloid cells of the mouse from
# each other, and each is carried a little by cells that are not meant.  They are
# cut above these, on all leukocytes, so that macrophages, monocytes, dendritic
# cells and neutrophils part at the same place wherever the marker is used.  Where
# the bright cells are no separate group, the cut is a valley above the others, or
# the tail of the negative cells.  Most other markers are shared, so cells found
# without one of the four are largely of another of these types, and backgating
# leaves the thresholds where they are.
# Where CD64 stains weakly, as on Kupffer cells, its cut comes from the F4/80+
# cells: between two groups of them, or below all of them.
# The antibody to Gr-1 also binds Ly6C, so Ly6C high monocytes are intermediate, and
# neutrophils are the brightest of the cells that are neither T nor B cells.  Both
# groups are CD11b+, so a threshold that follows CD11b could fall below the monocytes.
# Plasmacytoid dendritic cells carry less CD11c and MHC class II than the others, so they are
# gated before these, as the brightest cells in PDCA-1 or Siglec H.  These cells are not
# divided further: CD11c varies on them, and B220 is dim on those of the lung.
# NK cells are gated without macrophages, where the cells bright in Siglec F are eosinophils.
# T cells and many others carry some Ly6C, so for monocytes it is cut on the CD11b+
# cells that are not neutrophils.
# Nearly all macrophages of a tissue can carry a marker of their subsets, such as
# Siglec F in the lung or TIM-4 in the liver, and all of them are brighter than
# other cells from autofluorescence.  These markers are cut on all leukocytes too.
# The share of CD45+ cells in mouse tissues runs from a few percent (brain, gut)
# to nearly all (spleen, lymph node, blood).
ag.ungated.leukocytes <- c( "Cells", "Single cells", "Viable cells", "Leukocyte" )
ag.marker.rules <- list(
    list( marker = "CD45", on = "Leukocyte", algorithm = "mixture", cut = "separate",
          within = c( CD11b = "+", CD64 = "+", `F4/80` = "+" ), outline = c( CD11b = "ellipse" ) ),
    list( marker = "CD45", on = c( "Cells", "Single cells", "Leukocyte" ), species = "mouse", algorithm = "mixture",
          negatives.may.lack = TRUE, lower.on = c( "CD11b", "CD64", "F4/80" ) ),
    list( marker = "CD45", on = "Leukocyte", species = "human", algorithm = "mixture", negatives.may.lack = TRUE ),
    list( marker = "F4/80", on = c( ag.ungated.leukocytes, "Non-eosinophil", "Non-neutrophil" ), species = "mouse", algorithm = "mixture",
          cut = "brightest", from = "Leukocyte", settled = TRUE ),
    list( marker = "CD64", on = c( ag.ungated.leukocytes, "Non-eosinophil", "Non-neutrophil" ), species = "mouse", algorithm = "mixture", cut = "edge",
          within = c( `F4/80` = "+" ), from = "Leukocyte", settled = TRUE ),
    list( marker = "CD64", on = c( ag.ungated.leukocytes, "Non-eosinophil", "Non-T non-B", "Non-neutrophil", "Non-macrophage", "DC" ),
          species = "mouse", algorithm = "mixture", cut = "brightest", from = "Leukocyte", settled = TRUE ),
    list( marker = "Gr-1", on = c( ag.ungated.leukocytes, "Non-T non-B", "Macrophage" ), species = "mouse",
          algorithm = "mixture", cut = "brightest", from = "Non-T non-B", settled = TRUE, straight = TRUE ),
    list( marker = "Ly6G", on = c( ag.ungated.leukocytes, "Non-T non-B", "Macrophage" ), species = "mouse",
          algorithm = "mixture", cut = "brightest", from = "Leukocyte", settled = TRUE ),
    list( marker = "Ly6C", on = c( "Non-neutrophil", "Non-macrophage" ), species = "mouse", algorithm = "mixture", cut = "brightest",
          within = c( CD11b = "+" ), settled = TRUE ),
    list( marker = "Ly6C", on = c( "Non-neutrophil", "Non-macrophage", "Macrophage", "Intestinal Mac" ), species = "mouse",
          algorithm = "mixture", cut = "brightest", from = "Leukocyte", settled = TRUE ),
    list( marker = c( "Siglec F", "TIM-4", "CX3CR1", "CLEC4F", "CLEC2", "VSIG4", "CD11b", "CD11c", "CD206", "LYVE1", "MHCII" ),
          on = c( "Macrophage", "Interstitial Mac", "Kupffer cell", "Intestinal Mac" ), species = "mouse", algorithm = "mixture",
          cut = "brightest", from = "Leukocyte", settled = TRUE ),
    list( marker = "Siglec F", on = "Macrophage marker low", species = "mouse", algorithm = "mixture", cut = "brightest",
          settled = TRUE ),
    list( marker = c( "PDCA-1", "Siglec H" ), on = "Non-macrophage", species = "mouse", algorithm = "mixture", cut = "brightest",
          settled = TRUE ),
    list( marker = "CD11c", on = "Microglia", algorithm = "robust_tail" ),
    list( marker = "CD9", on = "Microglia", algorithm = "robust_tail" ),
    list( marker = "CD45", on = c( "Cells", "Single cells" ), algorithm = "robust_tail" ),
    list( marker = "CCR7", on = c( "CD4", "CD4 Tconv" ), algorithm = "mixture", components = 3L, cut = "lower",
          within = c( CD45RA = "-", CD45RO = "+" ) ),
    list( marker = "CCR7", on = c( "CD8", "CD8 Tconv" ), algorithm = "mixture", within = c( CD45RA = "-", CD45RO = "+" ) ),
    list( marker = "CD45RA", on = c( "CD8", "CD8 Tconv" ), algorithm = "mixture", components = 3L, cut = "lower" ),
    list( marker = "CD44", on = c( "CD4", "CD4 Tconv", "CD8", "CD8 Tconv" ), species = "mouse", algorithm = "mixture",
          cut = "naive", within = c( CD62L = "+", CCR7 = "+" ), pass.down = TRUE ),
    list( marker = "CD62L", on = c( "CD4", "CD4 Tconv" ), species = "mouse", algorithm = "blend", beside = "CD44" ),
    list( marker = "CD62L", on = c( "CD8", "CD8 Tconv" ), species = "mouse", algorithm = "blend", beside = "CD44", from = "T cell" ),
    list( marker = "CD15", on = "Non-T non-B", species = "human", algorithm = "robust_tail", from = "T cell",
          otherwise = "mixture", settled = TRUE ),
    list( marker = "CD66b", on = "Non-T non-B", species = "human", algorithm = "mixture" ),
    list( marker = "CD15", to = c( "CD14+CD16+ Monocyte", "CD16 Monocyte" ), species = "human", algorithm = "robust_tail",
          from = "CD14 Monocyte", tail = 5e-2, otherwise = "mixture", settled = TRUE ),
    list( marker = "CD66b", to = c( "CD14+CD16+ Monocyte", "CD16 Monocyte" ), species = "human", algorithm = "mixture",
          from = "Non-T non-B", settled = TRUE ),
    list( marker = "CD123", on = c( "Non-T non-B", "Non-granulocyte", "DC" ), algorithm = "kde_min" ),
    list( marker = "CD123", on = "Neither NK nor ILC", species = "human", algorithm = "kde_min", from = "DC",
          bright = TRUE ),
    list( marker = "CD303", on = "DC", species = "human", algorithm = "kde_min" ),
    list( marker = "CD141", on = "cDC", species = "human", algorithm = "robust_tail", from = "CD14 Monocyte",
          settled = TRUE ),
    list( marker = "CD20", on = "CD27+CD38+ B cell", algorithm = "mixture" ),
    list( marker = "CD38", on = "CD27+CD38+ B cell", algorithm = "mixture" ),
    list( marker = "CD38", on = "B cell", species = "human", algorithm = "mixture", components = 3L, cut = "upper" ),
    list( marker = "CD1c", on = "cDC", algorithm = "robust_tail", from = "DC" ),
    list( marker = "CD56", on = "NK or ILC", algorithm = "blend", from = "Non-T non-B" ),
    list( marker = "CD56", on = "DC", species = "human", algorithm = "robust_tail", from = "B cell",
          tail = 1e-2, own = "blend", otherwise = "blend", settled = TRUE ),
    list( marker = "CXCR5", on = "CD4 Tconv", species = "human", algorithm = "blend", beside = "PD-1" ),
    list( marker = "PD-1", on = "CD4 Tconv", species = "human", algorithm = "blend", beside = "CXCR5" ),
    list( marker = "CXCR5", on = "CD4 Treg", species = "human", algorithm = "blend", beside = "PD-1", from = "CD4 Tconv" ),
    list( marker = "PD-1", on = "CD4 Treg", species = "human", algorithm = "blend", beside = "CXCR5", from = "CD4 Tconv" ),
    list( marker = "TCR Va24", on = c( "ab T cell", "T cell" ), species = "human", algorithm = "robust_tail", rare = TRUE ),
    list( marker = "TCRgd", on = "T cell", species = "human", algorithm = "blend" ),
    list( marker = "TCRgd", on = "T cell", species = "mouse", algorithm = "mixture", components = 3L, cut = "upper" ) )

# Markers whose threshold backgating can lower but not raise.  B cells with little CD19
# lie just above the threshold.  A few of them among rare cells that should lack CD19,
# such as basophils, would pull it up, and more of them would reach the dendritic cells.
# Monocytes share every marker of conventional dendritic cells but CD14, and outnumber
# them: found without CD14, these cells are mostly monocytes, and the threshold would
# move up to the far edge of the monocytes.
ag.never.raised <- list( human = c( "CD19", "CD14" ), mouse = character( 0 ) )


# Fraction of the negative cells left above a tail threshold, by the population
# that a gate selects, where it differs from ag.defaults$tail.fraction.  Many of
# these cells are only a little brighter than the negative ones (CD25 and FOXP3
# on regulatory T cells, CD56 on natural killer cells).  CD141 spreads widely on the
# CD14+ monocytes, and a smaller fraction would place the cut among the cDC1.
ag.tail.fractions <- list(
    human = c( "CD4 Treg" = 1e-2, "CD8 Tconv" = 1e-2, "NK" = 1e-2, "cDC1" = 1e-3 ),
    mouse = numeric( 0 ) )


# Cells that lack a marker, and show how far its negative cells reach.  Of two
# entries for a marker, the first one that the model gates is used.
ag.clean.up.reference <- c( CD3 = "B cell", CD14 = "T cell", CD11c = "T cell",
                            IgD = "T cell", IgM = "T cell", IgD = "CD14 Monocyte", IgM = "CD14 Monocyte" )
ag.clean.up.tail <- 1e-2


#' Second, lower cut on markers that a rare cell type lacks
#'
#' @title Clean-up Gate
#'
#' @description
#' The first cuts on lineage markers lie between the negative and the positive
#' cells, so dim T cells or monocytes remain among the cells that lack them.
#' They are few beside the common cell types but outnumber innate lymphoid
#' cells and stem cells.  B cells with little CD19 outnumber human dendritic cells
#' in the same way, and carry IgD or IgM.  Here each marker is cut at the upper end of the cells
#' that certainly lack it (\code{ag.clean.up.reference}), or of the negative
#' cells of the parent when the model does not gate those.
#'
#' @param gate.def Gate definition.
#' @param types Named character vector, population key to cell type.
#' @param channel.map Named list channel -> marker name.
#'
#' @return The gate definition.
#'
#' @keywords internal
clean.up.gate <- function( gate.def, types, channel.map ) {
    two <- identical( gate.def$gate.type, "2dsep" )
    gate.def$algorithm <- "robust_tail"
    gate.def$gate.param <- list( tail.fraction = ag.clean.up.tail, clean.up = TRUE )
    for ( axis in threshold.axes( gate.def ) ) {
        gate.def$gate.param[[ boundary.shape.key( gate.def, axis ) ]] <- "straight"
        if ( two ) gate.def$gate.param[[ paste0( "algorithm.", axis ) ]] <- "robust_tail"
        marker <- plain.marker( as.character( channel.map[[ axis.channel( gate.def, axis ) ]] ) )
        lacking <- ag.clean.up.reference[ plain.marker( names( ag.clean.up.reference ) ) %in% marker ]
        from <- unlist( lapply( unname( lacking ), function( l ) names( types )[ types %in% l ] ) )
        if ( length( from ) ) gate.def <- threshold.on.population( gate.def, axis, from[ 1L ] )
    }
    gate.def
}


#' Give a gate the tail fraction of its populations
#'
#' @title Apply Tail Fractions
#'
#' @param gate.def Gate definition.
#' @param types Named character vector, population key to cell type, of the
#'   populations that the plan asks for.
#' @param species "human" or "mouse".
#'
#' @return The gate definition, with \code{gate.param$tail.fraction} where one of
#'   its populations is listed in \code{ag.tail.fractions}.
#'
#' @keywords internal
apply.tail.fractions <- function( gate.def, types, species = "human" ) {
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) ) return( gate.def )
    keys <- population.key( gate.def$gate.name, names( population.regions( gate.def ) ) )
    listed <- ag.tail.fractions[[ species ]]
    fraction <- listed[ names( listed ) %in% types[ keys ] ]
    if ( length( fraction ) ) gate.def$gate.param$tail.fraction <- max( fraction )
    gate.def <- shared.naive.tail( gate.def )
    gate.def
}


#' Give a gate the rules of its markers
#'
#' @title Apply Marker Rules
#'
#' @param gate.def Gate definition.
#' @param line Cell types of the parent and the populations above it
#'   (\code{\link{parent.line}}).
#' @param channel.map Named list channel -> marker name.
#' @param reason Named character vector axis -> reason for its algorithm.
#' @param species "human" or "mouse".
#' @param types Named character vector, population key to cell type, of the
#'   model's populations.
#'
#' @return List: \code{gate.def} with the settings of the first rule in
#'   \code{ag.marker.rules} that fits each threshold, and \code{reason}.
#'
#' @keywords internal
apply.marker.rules <- function( gate.def, line, channel.map, reason = character( 0 ), species = "human",
                                types = character( 0 ) ) {
    out <- list( gate.def = gate.def, reason = reason )
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) ) return( out )
    type <- line[ !is.na( line ) ][ 1L ]
    selected <- types[ population.key( gate.def$gate.name, names( gate.def$populations ) ) ]
    two <- identical( gate.def$gate.type, "2dsep" )
    stained <- stained.channels( channel.map )
    is.marker <- function( axis, name ) {
        channel <- axis.channel( gate.def, axis )
        carried <- strsplit( as.character( channel.map[[ channel ]] %||% channel ), "_", fixed = TRUE )[[ 1L ]]
        plain.marker( name ) %in% plain.marker( carried )
    }
    for ( axis in threshold.axes( gate.def ) )
        if ( any( vapply( ag.never.raised[[ species ]], is.marker, logical( 1 ), axis = axis ) ) )
            gate.def$gate.param[[ paste0( "never.raised.", axis ) ]] <- TRUE
    for ( axis in threshold.axes( gate.def ) ) for ( rule in ag.marker.rules ) {
        applies <- if ( !is.null( rule$to ) ) any( selected %in% rule$to ) else
            type %in% rule$on || is.na( type ) && "Cells" %in% rule$on && isTRUE( rule$settled )
        if ( !applies || !( species %in% ( rule$species %||% species ) ) || !any( is.marker( axis, rule$marker ) ) ) next
        if ( !is.null( rule$beside ) && !( two && is.marker( setdiff( c( "x", "y" ), axis ), rule$beside ) ) ) next
        side <- NULL
        if ( !is.null( rule$within ) ) {
            if ( !two ) next
            hit <- which( vapply( names( rule$within ), function( w ) is.marker( setdiff( c( "x", "y" ), axis ), w ), logical( 1 ) ) )
            if ( length( hit ) == 0L ) next
            side <- rule$within[ hit[ 1L ] ]
        }
        s <- if ( two ) paste0( ".", axis ) else ""
        gp <- gate.def$gate.param %||% list()
        gp[ paste0( c( "replicate.", "expected.", "borrowed." ), axis ) ] <- NULL
        gp[[ paste0( "bright.group.", axis ) ]] <- if ( isTRUE( rule$bright ) ) rule$algorithm
        gp[[ paste0( "rare.group.", axis ) ]] <- if ( isTRUE( rule$rare ) ) rule$algorithm
        gp[[ paste0( "settled.", axis ) ]] <- rule$settled
        gp[[ paste0( "mixture.components", s ) ]] <- rule$components
        gp[[ paste0( "mixture.cut", s ) ]] <- rule$cut
        if ( two && isTRUE( rule$straight ) ) gp[[ boundary.shape.key( gate.def, axis ) ]] <- "straight"
        if ( !is.null( side ) ) gp[[ paste0( "within.", axis ) ]] <- unname( side )
        if ( axis == "y" && isTRUE( names( side ) %in% names( rule$outline ) ) ) gp$outline <- rule$outline[[ names( side ) ]]
        if ( !two ) gp$negatives.may.lack <- rule$negatives.may.lack
        beside <- if ( !two ) Filter( function( m ) plain.marker( m ) %in% names( stained ), rule$lower.on )
        if ( length( beside ) ) {
            gate.def$gate.marker.y <- stained[[ plain.marker( beside[[ 1L ]] ) ]]
            gp$lower.on.positive <- TRUE
        }
        candidates <- c( line, types )
        from <- if ( !is.null( rule$from ) ) names( candidates )[ candidates %in% rule$from ]
        # A part of a gate that leads to a cell type also has its type.
        named <- plain.marker( sub( "^.*/", "", from ) ) %in% plain.marker( rule$from )
        from <- c( from[ named ], from[ !named ] )[ 1L ]
        found <- length( from ) && !is.na( from ) && nzchar( from )
        algorithm <- if ( found ) rule$algorithm else rule$otherwise %||% rule$algorithm
        if ( two ) gp[[ paste0( "algorithm.", axis ) ]] <- algorithm else gate.def$algorithm <- algorithm
        gate.def$gate.param <- gp
        if ( found && !is.null( rule$tail ) ) gate.def$gate.param[[ paste0( "tail.fraction", s ) ]] <- rule$tail
        if ( found ) gate.def <- threshold.on.population( gate.def, axis, from )
        if ( found && !is.null( rule$own ) ) gate.def$gate.param[[ paste0( "replicate.", axis ) ]]$own <- rule$own
        out$reason[[ axis ]] <- sprintf( "rule for %s on %s", rule$marker[ is.marker( axis, rule$marker ) ][ 1L ],
                                         if ( is.null( rule$to ) ) type else intersect( rule$to, selected )[ 1L ] )
        break
    }
    if ( two ) gate.def$algorithm <- gate.def$gate.param$algorithm.x %||% gate.def$algorithm
    out$gate.def <- gate.def
    out
}


#' Lineage of the T cells that a gate divides
#'
#' @title T Cell Lineage
#'
#' @param gate.def Gate definition.
#' @param gate.defs List of gate definitions of the hierarchy.
#' @param types Named character vector, population key to cell type.
#'
#' @return "CD4" or "CD8" for a threshold gate below one of them, else "".
#'
#' @keywords internal
tcell.lineage <- function( gate.def, gate.defs, types ) {
    if ( !( gate.type.of( gate.def ) %in% ag.threshold.types ) || !has.value( gate.def$parent.gate ) ) return( "" )
    line <- parent.line( gate.def, gate.defs, types )
    found <- intersect( c( "CD4", "CD8" ), sub( " Tconv$", "", line[ !is.na( line ) ] ) )
    if ( length( found ) == 1L ) found else ""
}


#' Keep the thresholds taken from naive T cells the same for all subsets
#'
#' @title Shared Naive Tail
#'
#' @description
#' Some populations have a tail fraction of their own (\code{ag.tail.fractions}).  On a
#' threshold taken from naive T cells (\code{\link{naive.threshold}}) it would make the
#' threshold of one subset differ from that of the others, so it is kept in
#' \code{otherwise$tail}, for samples with too few naive cells.
#'
#' @param gate.def Gate definition.
#'
#' @return The gate definition.
#'
#' @keywords internal
shared.naive.tail <- function( gate.def ) {
    gp <- gate.def$gate.param
    axes <- threshold.axes( gate.def )
    naive <- Filter( function( a ) is.list( gp[[ paste0( "replicate.", a ) ]]$otherwise ), axes )
    own <- lapply( stats::setNames( axes, axes ), function( a ) axis.tail.fraction( gate.def, a, NULL ) )
    if ( length( naive ) == 0L || all( lengths( own[ naive ] ) == 0L ) ) return( gate.def )
    gp[ c( "tail.fraction", paste0( "tail.fraction.", axes ) ) ] <- NULL
    for ( a in axes )
        if ( a %in% naive ) gp[[ paste0( "replicate.", a ) ]]$otherwise$tail <- own[[ a ]]
        else gp[[ paste0( "tail.fraction.", a ) ]] <- own[[ a ]]
    gate.def$gate.param <- gp
    gate.def
}


#' Take the thresholds of activation markers from naive T cells
#'
#' @title Threshold of Naive Cells
#'
#' @description
#' Naive T cells are largely negative for activation markers, so the robust tail of
#' these cells (\code{\link{threshold.robust.tail}}) is steadier than a threshold
#' calculated on activated cells.  It is calculated once for CD4 (on the naive CD4 Tconv
#' cells) and once for CD8, and every subset of the lineage copies it, so that the subsets
#' can be compared.
#'
#' Left as they are: thresholds set by hand, with a rule for the marker or on one side of
#' the gate's other marker; the markers that the gate of the naive cells uses, or that a
#' gate above it uses; the brighter part of positive cells; and markers that naive cells
#' carry (\code{ag.expression$on.naive}, or more than \code{ag.expression$majority} percent
#' of them by the expression table).
#'
#' When the gates are trained, the threshold of the other lineage's naive cells is used
#' where it is more than \code{ag.edge$carried} lower: naive CD8 T cells of mice carry
#' CD103.  With fewer than \code{ag.edge$min.events} naive cells, the threshold is
#' calculated as it would be without this rule (\code{\link{without.naive.cells}}).
#'
#' Human naive T cells often carry CD38 (\code{ag.expression$on.memory}).  Its threshold
#' is a mixture on the central and effector memory CD4 T cells together, the same for
#' CD4 and CD8 T cells.  Without a gate of these cells CD38 is left as it is.
#'
#' The threshold of HLA-DR leaves at least 0.5% of the naive cells above it
#' (\code{ag.expression$limited}).
#'
#' @inheritParams threshold.from.steadier
#' @param species Species of the cell types.
#'
#' @return \code{chosen}, with the thresholds concerned calculated on naive cells.
#'
#' @keywords internal
naive.threshold <- function( chosen, gate.defs, channel.map, types, table, species = "human" ) {
    g <- chosen$gate.def
    lineage <- tcell.lineage( g, gate.defs, types )
    if ( !nzchar( lineage ) || identical( g$algorithm, "imported" ) ) return( chosen )
    by.name <- gates.by.name( gate.defs )
    first <- function( type ) c( independent.populations( names( types )[ types %in% type ], g, gate.defs ), NA_character_ )[ 1L ]
    naive <- vapply( ag.expression$naive, first, character( 1 ) )
    memory <- vapply( ag.expression$memory, first, character( 1 ), USE.NAMES = FALSE )
    own <- naive[[ lineage ]]
    if ( is.na( own ) ) return( chosen )
    beside <- naive[[ setdiff( names( naive ), lineage ) ]]
    source <- by.name[[ parse.population.key( own, by.name )[ 1L ] ]]
    taken <- c( unlist( source[ c( "gate.marker.x", "gate.marker.y" ) ] ), origin.channels( stained.channels( channel.map ) ) )
    line <- c( types[ own ], parent.line( source, gate.defs, types ) )
    gp <- g$gate.param %||% list()
    two <- identical( g$gate.type, "2dsep" )
    if ( identical( gp$slope.negatives, "split" ) || has.value( gp$outline ) || isTRUE( gp$clean.up ) ) return( chosen )
    for ( axis in threshold.axes( g ) ) {
        channel <- axis.channel( g, axis )
        s <- if ( two ) paste0( ".", axis ) else ""
        ours <- function( name ) gp[[ paste0( name, axis ) ]]
        cut <- gp[[ paste0( "mixture.cut", s ) ]]
        antigen <- as.character( channel.map[[ channel ]] %||% channel )
        markers <- plain.marker( strsplit( antigen, "_", fixed = TRUE )[[ 1L ]] )
        if ( channel %in% taken || any( markers %in% plain.marker( ag.expression$on.naive ) ) ||
             has.value( ours( "fixed.threshold." ) ) || is.matrix( ours( "fixed.curve." ) ) ||
             has.value( ours( "within." ) ) || has.value( ours( "bright.group." ) ) ||
             identical( cut, "upper" ) || identical( cut, "naive" ) ||
             isTRUE( startsWith( as.character( chosen$reason[ axis ] ), "rule for " ) ) ||
             is.list( ours( "replicate." )$otherwise ) ) next
        on.memory <- any( markers %in% plain.marker( ag.expression$on.memory[[ species ]] ) )
        if ( on.memory && anyNA( memory ) ) next
        entries <- lapply( line[ !is.na( line ) ], expression.entry, table = table, antigen = antigen )
        nearest <- Filter( Negate( is.null ), entries )
        if ( !on.memory && length( nearest ) && nearest[[ 1L ]]$percent_positive > ag.expression$majority ) next
        otherwise <- Filter( Negate( is.null ), list(
            algorithm = axis.algorithm( g, axis ), replicate = ours( "replicate." ), expected = ours( "expected." ),
            borrowed = ours( "borrowed." ), components = gp[[ paste0( "mixture.components", s ) ]], cut = cut ) )
        gp[ c( paste0( c( "expected.", "borrowed." ), axis ), paste0( c( "mixture.components", "mixture.cut" ), s ) ) ] <- NULL
        above <- ag.expression$limited[ plain.marker( names( ag.expression$limited ) ) %in% markers ]
        gp[[ paste0( "replicate.", axis ) ]] <- c(
            if ( on.memory ) list( population = memory[ 1L ], algorithm = "mixture", with = list( population = memory[ 2L ] ) )
            else list( population = own, algorithm = "robust_tail" ),
            if ( length( above ) ) list( at.least.above = above[[ 1L ]] ),
            if ( !on.memory && !is.na( beside ) ) list( beside = list( population = beside ) ),
            list( otherwise = otherwise ) )
        if ( two ) {
            gp[[ paste0( "algorithm.", axis ) ]] <- "replicate"
            gp[[ boundary.shape.key( g, axis ) ]] <- "straight"
        } else g$algorithm <- "replicate"
        chosen$reason[[ axis ]] <- if ( on.memory ) "mixture on the memory CD4 T cells, the same for all T cells" else
            sprintf( "robust tail of the naive %s T cells, the same for all %s T cells", lineage, lineage )
    }
    g$gate.param <- gp
    if ( two ) g$algorithm <- gp$algorithm.x %||% g$algorithm
    chosen$gate.def <- shared.naive.tail( g )
    chosen
}


#' Copy thresholds to the gates below the same T cells
#'
#' @title Pass Thresholds Down
#'
#' @description
#' A rule with \code{pass.down} (CD44 in \code{ag.marker.rules}) sets the two
#' thresholds of a gate for a lineage, CD4 or CD8 T cells.  Every other threshold gate
#' of that lineage copies them for the same channels, unless the gate with the
#' rule depends on it.
#'
#' @param gate.defs List of gate definitions with their algorithms chosen.
#' @param types Named character vector, population key to cell type.
#' @param channel.map Named list channel -> marker name.
#' @param reason Named list gate -> named character vector axis -> reason.
#'
#' @return List with \code{gate.defs} and \code{reason}.
#'
#' @keywords internal
pass.down.thresholds <- function( gate.defs, types, channel.map, reason = list() ) {
    lineage <- vapply( gate.defs, tcell.lineage, "", gate.defs = gate.defs, types = types )
    sources <- which( vapply( gate.defs, has.naive.cut, logical( 1 ) ) & nzchar( lineage ) )
    for ( from in unique( lineage[ sources ] ) ) {
        source <- gate.defs[[ sources[ lineage[ sources ] == from ][ 1L ] ]]
        given <- vapply( threshold.axes( source ), function( a ) axis.channel( source, a ), "" )
        for ( k in which( lineage == from ) ) {
            g <- gate.defs[[ k ]]
            if ( g$gate.name == source$gate.name ||
                 length( independent.populations( population.key( source$gate.name, "" ), g, gate.defs ) ) == 0L ) next
            two <- identical( g$gate.type, "2dsep" )
            s <- function( axis ) if ( two ) paste0( ".", axis ) else ""
            for ( axis in threshold.axes( g ) ) {
                channel <- axis.channel( g, axis )
                if ( !( channel %in% given ) || has.value( g$gate.param[[ paste0( "fixed.threshold.", axis ) ]] ) ) next
                g$gate.param[ c( paste0( c( "expected.", "borrowed.", "bright.group.", "rare.group.", "within." ), axis ),
                                 paste0( c( "mixture.components", "mixture.cut" ), s( axis ) ) ) ] <- NULL
                g$gate.param[[ paste0( "replicate.", axis ) ]] <- list( gate = source$gate.name )
                if ( two ) g$gate.param[[ paste0( "algorithm.", axis ) ]] <- "replicate" else g$algorithm <- "replicate"
                reason[[ g$gate.name ]][[ axis ]] <- sprintf( "%s threshold of the %s T cells", channel.map[[ channel ]] %||% channel, from )
            }
            if ( two ) g$algorithm <- g$gate.param$algorithm.x %||% g$algorithm
            gate.defs[[ k ]] <- g
        }
    }
    list( gate.defs = gate.defs, reason = reason )
}


#' Whether a gate cuts between naive and memory cells
#'
#' @title Has Naive Cut
#'
#' @param gate.def Gate definition.
#' @param axes Axes to look at.
#'
#' @return \code{TRUE} when one of the axes has the mixture cut "naive".
#'
#' @keywords internal
has.naive.cut <- function( gate.def, axes = c( "x", "y" ) )
    "naive" %in% unlist( gate.def$gate.param[ paste0( "mixture.cut.", axes ) ] )
