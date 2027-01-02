# marker_combinations.R
#
# Counts of every combination of several markers, such as the cytokines one cell
# makes at the same time.
#
# The markers are gated one by one below the same parent population.  A
# combination says for each of them whether the cell is in its population:
# IFNg+ IL-2- TNF+ is one of the eight combinations of three markers.  Every
# cell of the parent is in exactly one combination, so their shares add up to
# 100%.  The choice is stored in the model's metadata and saved with it.

max.combined <- 8L


#' Count the combinations of several markers
#'
#' @title Add Combinations
#'
#' @description
#' Chooses populations whose combinations \code{\link{run.autogating}} counts in
#' every sample, such as the positive cells of several cytokines or inhibitory
#' receptors on the same T cells.  The populations come from different gates
#' below the same parent population.  Two to eight can be combined; \code{k}
#' populations give \code{2^k} combinations, so the cells of each become few with
#' more than four or five.
#'
#' The counts are in the \code{combinations} table of the result.  Compare them
#' between groups with \code{\link{combination.statistics}} and draw them with
#' \code{\link{combination.figure}}.
#'
#' @param model Gating model, or a list of models named by batch.
#' @param populations Population keys (\code{"gate/population"}); none
#'   (\code{character(0)}) takes the combinations called \code{name} away.
#' @param name Name of these combinations, by default the label of the parent
#'   population.  Combinations of that name already in the model are replaced.
#'
#' @return \code{model} with the choice in \code{metadata$combinations}.
#'
#' @examples
#' \dontrun{
#' model  <- add.combinations( model, c( "IFNg (CD4)/IFNg+", "IL-2 (CD4)/IL-2+", "TNF (CD4)/TNF+" ) )
#' gating <- run.autogating( fcs.setup, model, ap )
#' gating$combinations
#' }
#'
#' @seealso \code{\link{combination.statistics}}, \code{\link{combination.figure}}
#'
#' @export
add.combinations <- function( model, populations, name = NULL ) {
    if ( is.batch.models( model ) ) return( lapply( model, add.combinations, populations = populations, name = name ) )
    populations <- unique( populations )
    stored <- model$metadata$combinations
    if ( length( populations ) == 0L ) {
        if ( is.null( name ) ) stop( "Give the name of the combinations to take away.", call. = FALSE )
        model$metadata$combinations <- Filter( function( s ) !identical( s$name, name ), stored )
        return( model )
    }
    by.name <- gates.by.name( model$gate.definitions )
    unknown <- setdiff( populations, population.keys( model$gate.definitions ) )
    if ( length( unknown ) )
        stop( sprintf( "No population: %s.", paste( unknown, collapse = ", " ) ), call. = FALSE )
    if ( length( populations ) < 2L || length( populations ) > max.combined )
        stop( sprintf( "Choose 2 to %d populations.", max.combined ), call. = FALSE )
    gates <- vapply( populations, function( k ) parse.population.key( k, by.name )[ 1L ], character( 1 ) )
    if ( anyDuplicated( gates ) )
        stop( sprintf( "Two of the populations are of gate '%s': each marker needs a gate of its own.", gates[ duplicated( gates ) ][ 1L ] ),
              call. = FALSE )
    parents <- unique( vapply( by.name[ gates ], function( g )
        if ( has.value( g$parent.gate ) ) population.key( g$parent.gate, g$parent.popul %||% "" ) else "root", character( 1 ) ) )
    if ( length( parents ) > 1L )
        stop( sprintf( "The populations have different parents: %s.", paste( parents, collapse = ", " ) ), call. = FALSE )
    if ( is.null( name ) ) {
        k <- parse.population.key( parents, by.name )
        label <- by.name[[ k[ 1L ] ]]$populations[[ k[ 2L ] ]]$label
        name <- if ( parents == "root" ) "All events" else if ( has.value( label ) ) label else k[ 2L ]
    }
    model$metadata$combinations <- c( Filter( function( s ) !identical( s$name, name ), stored ),
                                      list( list( name = name, populations = as.list( unname( populations ) ) ) ) )
    model
}


#' Combinations after a gate was renamed
#' @title Renamed Combinations
#' @param model Gating model.
#' @param rename.key Function of a population key giving its present one.
#' @return The model; its combinations name the populations as they are now.
#' @keywords internal
renamed.combinations <- function( model, rename.key ) {
    if ( length( model$metadata$combinations ) )
        model$metadata$combinations <- lapply( model$metadata$combinations, function( set ) {
            set$populations <- lapply( unlist( set$populations ), rename.key )
            set
        } )
    model
}


#' Words for the two sides of a combined population
#'
#' @title Combination Words
#'
#' @param key Population key.
#' @param by.name Named list of gate definitions.
#'
#' @return Character vector with names \code{inside} and \code{outside}:
#'   the marker with "+" and "-" for the cells above one threshold, else the
#'   label of the population and the label after "not".
#'
#' @keywords internal
combination.words <- function( key, by.name ) {
    k <- parse.population.key( key, by.name )
    eff <- effective.gate.def( by.name[[ k[ 1L ] ]], by.name )
    if ( identical( eff$gate.type, "1dsep" ) && identical( unname( population.regions( eff )[[ k[ 2L ] ]] ), "above" ) )
        return( c( inside = paste0( eff$gate.marker.x, "+" ), outside = paste0( eff$gate.marker.x, "-" ) ) )
    label <- eff$populations[[ k[ 2L ] ]]$label
    if ( !has.value( label ) ) label <- k[ 2L ]
    if ( endsWith( label, "+" ) ) c( inside = label, outside = sub( "\\+$", "-", label ) ) else
        c( inside = label, outside = paste( "not", label ) )
}


#' Cells in each combination of the chosen populations
#'
#' @title Combination Table
#'
#' @param model Gating model with \code{metadata$combinations}
#'   (\code{\link{add.combinations}}).
#' @param result Gating result of one sample (\code{\link{run.gating}}).
#' @param sample Sample name.
#'
#' @return \code{data.frame} with the columns of \code{\link{population.table}},
#'   after \code{sample} and before \code{n.positive}, the number of the
#'   populations a combination is inside of; \code{gate} is the name of the
#'   combinations and \code{population} the combination.  \code{NULL} when none
#'   are chosen.  Combinations of populations that the model no longer has, or
#'   whose gates were not applied, are left out.
#'
#' @keywords internal
combination.table <- function( model, result, sample ) {
    by.name <- gates.by.name( model$gate.definitions )
    known <- if ( length( model$metadata$combinations ) ) population.keys( model$gate.definitions )
    rows <- lapply( model$metadata$combinations, function( set ) {
        keys <- unlist( set$populations )
        if ( !all( keys %in% known ) ) return( NULL )
        parts <- lapply( keys, parse.population.key, gates = by.name )
        gates <- vapply( parts, `[`, "", 1L )
        if ( !all( gates %in% names( result$parent.events ) ) ) return( NULL )
        parent <- result$parent.events[[ gates[ 1L ] ]]
        first <- by.name[[ gates[ 1L ] ]]
        code <- integer( length( parent ) )
        for ( i in seq_along( keys ) )
            code <- code + 2L^( i - 1L ) * ( parent %in% result$events[[ parts[[ i ]][ 1L ] ]][[ parts[[ i ]][ 2L ] ]] )
        codes <- rev( seq_len( 2L^length( keys ) ) - 1L )
        bits <- vapply( seq_along( keys ), function( i ) bitwAnd( codes, as.integer( 2L^( i - 1L ) ) ) > 0L, logical( length( codes ) ) )
        words <- lapply( keys, combination.words, by.name = by.name )
        text <- apply( bits, 1L, function( b ) paste( mapply( function( w, inside ) w[[ if ( inside ) "inside" else "outside" ]], words, b ),
                                                      collapse = " " ) )
        n <- tabulate( code + 1L, length( codes ) )[ codes + 1L ]
        data.frame( sample = sample, key = population.key( set$name, text ), gate = set$name, population = text,
                    label = paste0( set$name, ": ", text ), n.events = n,
                    parent.key = if ( has.value( first$parent.gate ) ) population.key( first$parent.gate, first$parent.popul %||% "" ) else "root",
                    n.parent = length( parent ), fraction.of.parent = if ( length( parent ) ) n / length( parent ) else NaN,
                    stats.parent = NA_character_, n.stats.parent = NA_integer_, fraction.of.stats.parent = NA_real_,
                    stats.parent.missing = FALSE, n.positive = as.integer( rowSums( bits ) ), stringsAsFactors = FALSE )
    } )
    do.call( rbind, rows )
}


#' Compare marker combinations between groups of samples
#'
#' @title Combination Statistics
#'
#' @description
#' Tests the share of the parent population in each combination of markers
#' (\code{\link{add.combinations}}) between groups of samples, with the test
#' \code{\link{differential.statistics}} uses for the population frequencies.
#' The shares of one parent add up to 100%, so a combination also falls when
#' another rises: read the results of one set together.
#'
#' @param gating Result of \code{\link{run.autogating}} with combinations.
#' @param sample.table,... See \code{\link{differential.statistics}}.
#' @param output.dir Optional folder for the tables and figures.  Use another
#'   one than for the populations: the files have the same names.
#'
#' @return The result of \code{\link{differential.statistics}}, whose
#'   \code{frequencies} are those of the combinations.
#'
#' @seealso \code{\link{combination.figure}}
#'
#' @export
combination.statistics <- function( gating, sample.table, ..., output.dir = NULL ) {
    if ( is.null( gating$combinations ) )
        stop( "The run counted no combinations: choose them with add.combinations() before run.autogating().", call. = FALSE )
    gating$population.table <- gating$combinations
    differential.statistics( gating, sample.table, ..., run.markers = FALSE, run.counts = FALSE, output.dir = output.dir )
}


#' Draw marker combinations by group
#'
#' @title Combination Figure
#'
#' @description
#' The share of the parent population in each combination of markers, one dot per
#' sample and a bar at the median of each group.  Combinations are sorted by
#' how many of the markers they are positive for; the one negative for all is
#' left out, because its share is what remains.  The axis has a square-root
#' scale, on which rare combinations stay visible.
#'
#' @param gating Result of \code{\link{run.autogating}} with combinations.
#' @param groups Group of each sample (named by sample).
#' @param group.levels Groups shown, in order.
#' @param name Name of the combinations (\code{\link{add.combinations}}), by
#'   default the first in the run.
#' @param stats Result of \code{\link{combination.statistics}}: a star marks
#'   the significant combinations.
#'
#' @return A \pkg{ggplot2} object.
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_errorbar position_dodge position_jitterdodge
#' @importFrom ggplot2 facet_grid vars scale_colour_manual scale_x_sqrt labs theme_bw theme element_blank element_text
#'
#' @export
combination.figure <- function( gating, groups, group.levels = unique( groups ), name = NULL, stats = NULL ) {
    d <- gating$combinations
    if ( is.null( d ) ) stop( "The run counted no combinations.", call. = FALSE )
    if ( is.null( name ) ) name <- d$gate[ 1L ]
    if ( !( name %in% d$gate ) ) stop( sprintf( "The run has no combinations called '%s'.", name ), call. = FALSE )
    d <- d[ d$gate == name & d$n.positive > 0L, , drop = FALSE ]
    d$panel <- factor( d$n.positive, levels = sort( unique( d$n.positive ), decreasing = TRUE ) )
    share.figure( d, groups, group.levels, name, stats, "Sorted by the number of positive markers" )
}


#' Draw the share of groups of cells in each sample
#'
#' @title Share Figure
#'
#' @param d \code{data.frame} with the columns of the population table, for one parent, and
#'   panel, a factor: the panels from top to bottom.
#' @param groups,group.levels,stats See \code{\link{combination.figure}}.
#' @param name Name of the parent in the title and on the axis.
#' @param subtitle Line below the title.
#'
#' @return A \pkg{ggplot2} object.
#'
#' @keywords internal
share.figure <- function( d, groups, group.levels, name, stats = NULL, subtitle = NULL ) {
    d <- d[ d$sample %in% names( groups ), , drop = FALSE ]
    d$group <- unname( groups[ d$sample ] )
    d$value <- 100 * d$fraction.of.parent
    d <- d[ d$group %in% group.levels & is.finite( d$value ), , drop = FALSE ]
    if ( nrow( d ) == 0L ) stop( "No sample of these groups has cells of the parent population.", call. = FALSE )
    hit <- unique( stats$frequencies$feature[ stats$frequencies$significant %in% TRUE ] )
    d$display <- paste0( d$population, ifelse( d$key %in% hit, " *", "" ) )
    d$display <- factor( d$display, levels = rev( unique( d$display ) ) )
    d$group <- factor( d$group, levels = group.levels )
    middle <- stats::aggregate( value ~ display + group + panel, data = d, FUN = stats::median )
    ggplot( d, aes( x = value, y = display, colour = group ) ) +
        geom_point( position = position_jitterdodge( jitter.width = 0.15, jitter.height = 0, dodge.width = 0.7, seed = 1L ), size = 1.6, alpha = 0.8 ) +
        geom_errorbar( data = middle, aes( xmin = value, xmax = value, group = group ), colour = "black", linewidth = 0.8, width = 0.6,
                       position = position_dodge( width = 0.7 ), show.legend = FALSE ) +
        facet_grid( vars( panel ), scales = "free_y", space = "free_y", switch = "y" ) +
        scale_colour_manual( values = group.colours( group.levels ), drop = FALSE ) +
        scale_x_sqrt( limits = c( 0, NA ) ) +
        labs( x = sprintf( "%% of %s (square-root scale)", name ), y = NULL, colour = NULL, title = name,
              subtitle = subtitle ) +
        theme_bw() +
        theme( panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), strip.placement = "outside",
               plot.title = element_text( size = 11 ), plot.subtitle = element_text( size = 9 ), legend.position = "top" )
}
