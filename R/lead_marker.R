# lead_marker.R
#
# The marker that leads the macrophage gate.
#
# CD64, F4/80 and CD206 all tell macrophages of the mouse from other cells, but
# which of them does it best depends on the tissue and the panel: F4/80 on Kupffer
# cells, CD64 in the lung, CD206 where the other two stain weakly.  Where at least
# two are stained, the cells decide when the gates are trained.
#
# The markers are compared on the cells that are neither T cells, B cells nor
# neutrophils (on the parent of the macrophages in a model without that population),
# in each tissue by itself: macrophages are too rare among all
# leukocytes, and tissues mixed together can look like two groups.
#   1. Hartigan's dip test.  Its statistic is the distance between the distribution
#      and the nearest one with a single peak.  It grows with the gap between two
#      groups and with the size of the smaller one.  A marker is considered where
#      the test rejects a single peak in at least one tissue (level), and where two normal
#      components of all tissues together lie apart (apart): the threshold is set there,
#      and with many cells the test also rejects a single peak that is only slightly uneven.
#   2. Of the markers whose mean statistic over the tissues is close to the highest
#      (close), the one with the highest fraction of positive cells leads.
# The lead marker is cut between the two groups.  Each of the other markers is on
# cells that are not macrophages (F4/80 on eosinophils, CD64 and F4/80 on monocytes,
# F4/80 on dendritic cells of the gut), and the second marker leaves these out: among the
# cells that carry the lead marker it is cut between two groups, or below all of
# them where the dip test finds one.  A dim marker, as F4/80 often is in the lung
# (doi:10.1165/rcmb.2013-0086MA), then takes no macrophages away.  CD206 is missing on many macrophages, so as the second
# marker it leaves none out.
# Where no marker has two groups, a gate of CD64 and F4/80 stays as the marker rules
# set it, and one with CD206 is led by its classical marker.
#
# The markers differ between tissues in brightness, so the gate of all tissues can miss the
# macrophages of one: F4/80 on spleen cells sets a cut above the dim F4/80 of
# alveolar macrophages.  A tissue in which a marker meets both conditions by itself has its
# own lead marker and its own two cuts (tissue.cuts in the boundary entries) where the gate of
# all tissues misses more than a share (missed) of the cells that carry this marker.
# Otherwise, and in tissues without such a marker, with too few cells or of unknown kind, the
# gate of all tissues holds.
# A choice is kept: gates trained again, or for another batch, have the same markers.
#
# Settings:
#   level       significance level of the dip test
#   apart       smallest distance of the two components (Ashman's D)
#   missed      largest share of the cells with a tissue's own marker that the gate of all
#               tissues may miss
#   close       smallest mean statistic that competes, as a share of the highest
#   min.events  fewest cells of a tissue
#   max.events  most cells of a tissue that are tested
ag.lead <- list(
    markers    = c( "CD64", "F4/80", "CD206" ),
    classical  = c( "CD64", "F4/80" ),
    level      = 0.01,
    apart      = 2.5,
    missed     = 0.5,
    close      = 0.75,
    min.events = 200L,
    max.events = 20000L
)


#' Gates whose lead marker is chosen from the cells
#'
#' @title Give Lead Marker
#'
#' @description
#' Marks the macrophage gate, and the gate of the cells that are left without
#' macrophages, for \code{\link{choose.lead.markers}}.
#'
#' @param gate.defs List of gate definitions.
#' @param types Named character vector, population key to cell type.
#' @param stained Result of \code{\link{stained.channels}}.
#' @param species "human" or "mouse".
#'
#' @return The gate definitions, those concerned with \code{gate.param$lead}: the
#'   \code{channels} of the markers and the \code{population} they are compared on.
#'   Training adds the chosen \code{marker} and, as \code{tissues}, the marker that
#'   divides the cells best in each tissue.
#'
#' @keywords internal
give.lead.marker <- function( gate.defs, types, stained, species ) {
    markers <- Filter( function( m ) plain.marker( m ) %in% names( stained ), ag.lead$markers )
    if ( species != "mouse" || length( markers ) < 2L ) return( gate.defs )
    channels <- stats::setNames( unlist( stained[ plain.marker( markers ) ] ), markers )
    on <- NULL
    for ( type in c( "Non-neutrophil", "Non-T non-B" ) ) {
        keys <- names( types )[ types %in% type ]
        keys <- keys[ sub( "^.*/", "", keys ) == type ]
        if ( is.null( on ) && length( keys ) ) on <- keys[ 1L ]
    }
    lapply( gate.defs, function( g ) {
        named <- intersect( names( g$populations ), c( "Macrophage", "Non-macrophage" ) )
        if ( length( named ) && identical( g$gate.type, "2dsep" ) && all( c( g$gate.marker.x, g$gate.marker.y ) %in% channels ) )
            g$gate.param$lead <- list( channels = as.list( channels ),
                                       population = on %||% if ( has.value( g$parent.gate ) ) paste0( g$parent.gate, "/", g$parent.popul ) )
        g
    } )
}


#' Hartigan's dip test on a sample of the values
#'
#' @title Dip of Values
#'
#' @param x Values of a marker, all finite.
#'
#' @return Named numeric vector: \code{dip}, the statistic, and \code{p}.
#'
#' @keywords internal
dip.of.values <- function( x ) {
    n <- length( x )
    test <- diptest::dip.test( x[ unique( round( seq( 1, n, length.out = min( n, ag.lead$max.events ) ) ) ) ] )
    c( dip = unname( test$statistic ), p = test$p.value )
}


#' Threshold between two groups, or below a single one
#'
#' @title Parted Threshold
#'
#' @param x Values of the marker.
#'
#' @return Where the dip test rejects a single peak, the crossing of two normal
#'   components, else the lower edge of the values.
#'
#' @keywords internal
threshold.parted <- function( x ) {
    x <- as.numeric( x )
    x <- x[ is.finite( x ) ]
    if ( has.two.groups( x ) ) return( threshold.mixture( x, 2L ) )
    threshold.positive.tail( x, ag.resident$below )
}


#' Whether the dip test finds more than one group
#' @title Has Two Groups
#' @param x Values of a marker, all finite.
#' @return \code{TRUE} or \code{FALSE}, which it also is for too few values.
#' @keywords internal
has.two.groups <- function( x ) length( x ) >= ag.lead$min.events && dip.of.values( x )[[ "p" ]] < ag.lead$level


#' How well markers divide cells into two groups
#'
#' @title Compare Lead Markers
#'
#' @param data Matrix of the cells, display scale.
#' @param channels Named character vector, marker to channel.
#' @param tissue Tissue of each cell, or \code{NULL}.
#'
#' @return Data frame, one row per marker and tissue: \code{marker}, \code{tissue},
#'   \code{dip}, \code{p}, \code{fraction}, the share of positive cells, and the distance of
#'   two components in the tissue (\code{apart}) and in all tissues (\code{together}).
#'
#' @keywords internal
compare.lead.markers <- function( data, channels, tissue = NULL ) {
    tissue <- if ( is.null( tissue ) ) rep( "", nrow( data ) ) else ifelse( is.na( tissue ), "", tissue )
    apart <- function( x ) component.separation( fit.mixture( x[ is.finite( x ) ], 2L ) )
    together <- if ( nrow( data ) >= ag.lead$min.events ) vapply( channels, function( ch ) apart( data[ , ch ] ), numeric( 1 ) )
    rows <- list()
    for ( t in unique( tissue ) ) for ( m in names( channels ) ) {
        x <- data[ tissue == t, channels[[ m ]] ]
        x <- x[ is.finite( x ) ]
        if ( length( x ) < ag.lead$min.events ) next
        cut <- threshold.mixture( x, 2L )
        test <- dip.of.values( x )
        rows[[ length( rows ) + 1L ]] <- data.frame( marker = m, tissue = t, dip = test[[ "dip" ]], p = test[[ "p" ]],
                                                     fraction = mean( x > cut ), apart = apart( x ), together = together[[ m ]] )
    }
    do.call( rbind, rows )
}


#' Lead marker of a comparison
#'
#' @title Best Lead Marker
#'
#' @param compared Result of \code{\link{compare.lead.markers}}.
#'
#' @return Name of the marker, or \code{NA} where none has two groups.
#'
#' @keywords internal
best.lead.marker <- function( compared ) {
    if ( is.null( compared ) ) return( NA_character_ )
    dip <- tapply( compared$dip, compared$marker, mean )
    dip <- dip[ names( dip ) %in% compared$marker[ compared$p < ag.lead$level & compared$together >= ag.lead$apart ] ]
    if ( length( dip ) == 0L ) return( NA_character_ )
    near <- names( dip )[ dip >= ag.lead$close * max( dip ) ]
    fraction <- tapply( compared$fraction, compared$marker, mean )[ near ]
    near[ which.max( fraction ) ]
}


#' Lead marker of each tissue
#'
#' @title Tissue Lead Markers
#'
#' @param compared Result of \code{\link{compare.lead.markers}}.
#'
#' @return Character vector named by tissue, with the tissues in which a marker has two
#'   groups; empty where the events are of one tissue only.
#'
#' @keywords internal
tissue.lead.markers <- function( compared ) {
    if ( length( unique( compared$tissue ) ) < 2L ) return( character( 0 ) )
    compared$together <- compared$apart
    own <- vapply( split( compared, compared$tissue ), best.lead.marker, character( 1 ) )
    own[ !is.na( own ) & nzchar( names( own ) ) ]
}


#' Second marker of the macrophage gate
#'
#' @title Second Marker
#'
#' @param lead Lead marker.
#' @param markers Markers that are stained.
#'
#' @return Name of the marker, a classical one where there is another.
#'
#' @keywords internal
second.marker <- function( lead, markers )
    setdiff( intersect( c( ag.lead$classical, "CD206" ), markers ), lead )[ 1L ]


#' Cuts of the macrophage gate in single tissues
#'
#' @title Add Tissue Cuts
#'
#' @description
#' Calculates the two cuts of each tissue that has a lead marker of its own
#' (\code{gate.param$lead$tissues}), on the cells of that tissue in the population that the
#' markers are compared on, where the gate of all tissues misses these cells.  A gate with a
#' stored boundary keeps its cuts, so that a single sample never sets them, and a gate with a
#' threshold set by hand has none.
#'
#' @param gate.def Effective gate definition.
#' @param boundary Boundary entries of the gate.
#' @param data Event matrix.
#' @param result Gating result so far.
#' @param tissue Tissue of each event, or \code{NULL}.
#' @param reference Boundary entries calculated before, or \code{NULL}.
#'
#' @return The boundary entries, each with \code{tissue.cuts}: a list with \code{tissue},
#'   \code{channel.x} (the lead marker), \code{channel.y}, \code{threshold.x} and, where the
#'   second marker divides the cells further, \code{threshold.y} for each tissue.
#'
#' @keywords internal
add.tissue.cuts <- function( gate.def, boundary, data, result, tissue = NULL, reference = NULL ) {
    gp <- gate.def$gate.param
    lead <- gp$lead
    if ( length( lead$tissues ) == 0L || length( boundary ) == 0L ||
         has.value( gp$fixed.threshold.x ) || has.value( gp$fixed.threshold.y ) )
        return( boundary )
    if ( length( reference ) ) {
        for ( p in names( boundary ) ) boundary[[ p ]]$tissue.cuts <- reference[[ 1L ]]$tissue.cuts
        return( boundary )
    }
    cuts <- list()
    shared <- gate.def
    shared$populations <- list( both = list( region = "x+y+" ) )
    entry <- boundary[[ 1L ]]
    entry$region <- "x+y+"
    all.tissues <- function( rows ) population.masks( shared, list( both = entry ), data[ rows, , drop = FALSE ] )$both
    channels <- unlist( lead$channels )
    key <- parse.population.key( lead$population )
    idx <- result$events[[ key[ 1L ] ]][[ key[ 2L ] ]]
    for ( t in names( lead$tissues ) ) {
        first <- lead$tissues[[ t ]]
        second <- second.marker( first, names( channels ) )
        use <- unname( channels[ c( first, second ) ] )
        rows <- idx[ tissue[ idx ] %in% t ]
        if ( length( rows ) < ag.lead$min.events || !all( use %in% colnames( data ) ) ) next
        x <- data[ rows, use[ 1L ] ]
        tx <- threshold.mixture( x[ is.finite( x ) ], 2L )
        if ( !is.finite( tx ) || mean( all.tissues( rows[ which( x >= tx ) ] ) ) >= 1 - ag.lead$missed ) next
        positive <- data[ rows[ which( x >= tx ) ], use[ 2L ] ]
        positive <- positive[ is.finite( positive ) ]
        cut <- list( tissue = t, channel.x = use[ 1L ], channel.y = use[ 2L ], threshold.x = tx )
        if ( second %in% ag.lead$classical && has.two.groups( positive ) ) cut$threshold.y <- threshold.mixture( positive, 2L )
        cuts[[ length( cuts ) + 1L ]] <- cut
    }
    if ( length( cuts ) ) for ( p in names( boundary ) ) boundary[[ p ]]$tissue.cuts <- cuts
    boundary
}


#' Message on the macrophage gate in single tissues
#'
#' @title Report Tissue Cuts
#'
#' @param gate.defs List of gate definitions, trained.
#' @param boundaries Trained boundaries.
#'
#' @return \code{NULL}, invisibly.
#'
#' @keywords internal
report.tissue.cuts <- function( gate.defs, boundaries ) {
    gates <- Filter( function( g ) length( g$gate.param$lead$tissues ) > 0L && length( boundaries[[ g$gate.name ]] ) > 0L, gate.defs )
    if ( length( gates ) == 0L ) return( invisible( NULL ) )
    lead <- gates[[ 1L ]]$gate.param$lead
    own <- unlist( lead$tissues )
    cut <- names( own ) %in% vapply( boundaries[[ gates[[ 1L ]]$gate.name ]][[ 1L ]]$tissue.cuts, `[[`, character( 1 ), "tissue" )
    named <- function( which ) paste( sprintf( "%s (%s first)", names( own )[ which ], own[ which ] ), collapse = ", " )
    if ( any( cut ) )
        message( sprintf( "The macrophage gate of all tissues misses most macrophages of some, which have their own marker and cuts: %s.", named( cut ) ) )
    other <- !cut & own != lead$marker
    if ( any( other ) )
        message( sprintf( "Another macrophage marker separates the cells better in %s. Train such a tissue by itself to use it.", named( other ) ) )
    invisible( NULL )
}


#' A gate as it holds in one tissue
#'
#' @title Gate in Tissue
#'
#' @param gate.def Effective gate definition.
#' @param boundary Boundary entries of the gate.
#' @param tissue One tissue.
#'
#' @return List with \code{gate.def} and \code{boundary}, with the channels and thresholds
#'   of the tissue (\code{\link{add.tissue.cuts}}), or \code{NULL} where it has none.  A second
#'   marker that does not divide the cells has the threshold \code{-Inf}.
#'
#' @keywords internal
gate.in.tissue <- function( gate.def, boundary, tissue ) {
    if ( length( boundary ) == 0L || length( tissue ) != 1L ) return( NULL )
    cut <- Filter( function( c ) c$tissue == tissue, boundary[[ 1L ]]$tissue.cuts )
    if ( length( cut ) == 0L ) return( NULL )
    cut <- cut[[ 1L ]]
    gate.def$gate.marker.x <- cut$channel.x
    gate.def$gate.marker.y <- cut$channel.y
    boundary <- lapply( boundary, function( e ) {
        e$threshold.x <- cut$threshold.x
        e$threshold.y <- cut$threshold.y %||% -Inf
        e[ c( "curve.x", "curve.y", "tissue.cuts" ) ] <- NULL
        e
    } )
    list( gate.def = gate.def, boundary = boundary )
}


#' Choose the lead marker of the macrophage gate
#'
#' @title Choose Lead Markers
#'
#' @description
#' Compares CD64, F4/80 and CD206, as far as they are stained, on the cells that are
#' neither lymphocytes nor neutrophils, and lets the one that divides them best lead
#' the gates marked by \code{\link{give.lead.marker}}, in all tissues, and notes
#' the one that does in each (\code{\link{tissue.lead.markers}}).  The rules are in the header of
#' \code{lead_marker.R}.
#'
#' @param gate.defs List of gate definitions.
#' @param data Training events, display scale.
#' @param transforms,done,tissue See \code{\link{train.boundaries}}.  Gates in
#'   \code{done} are left as they are.
#'
#' @return List with \code{gate.defs} and \code{compared}, the table of
#'   \code{\link{compare.lead.markers}} (\code{NULL} without such a gate).  The choice is
#'   reported in a message.
#'
#' @keywords internal
choose.lead.markers <- function( gate.defs, data, transforms = NULL, done = NULL, tissue = NULL ) {
    open.choice <- function( g ) {
        gp <- g$gate.param
        is.list( gp$lead ) && !has.value( gp$lead$marker ) && !( g$gate.name %in% names( done ) ) &&
            all( c( g$gate.marker.x, g$gate.marker.y ) %in% unlist( gp$lead$channels ) ) &&
            !has.value( gp$fixed.threshold.x ) && !has.value( gp$fixed.threshold.y )
    }
    marked <- which( vapply( gate.defs, open.choice, logical( 1 ) ) )
    if ( length( marked ) == 0L ) return( list( gate.defs = gate.defs, compared = NULL ) )
    lead <- gate.defs[[ marked[ 1L ] ]]$gate.param$lead
    channels <- unlist( lead$channels )
    if ( !has.value( lead$population ) || !all( channels %in% colnames( data ) ) ) return( list( gate.defs = gate.defs, compared = NULL ) )

    key <- parse.population.key( lead$population )
    by.name <- gates.by.name( gate.defs )
    needed <- character( 0 )
    open <- key[ 1L ]
    while ( length( open ) ) {
        needed <- c( needed, open )
        open <- setdiff( intersect( unlist( lapply( by.name[ open ], gate.dependencies ) ), names( by.name ) ), needed )
    }
    above <- train.boundaries( unname( by.name[ needed ] ), data, done = done[ intersect( names( done ), needed ) ],
                               transforms = transforms, tissue = tissue )
    idx <- above$events[[ key[ 1L ] ]][[ key[ 2L ] ]]
    compared <- if ( length( idx ) ) compare.lead.markers( data[ idx, , drop = FALSE ], channels, if ( length( tissue ) ) tissue[ idx ] )
    best <- best.lead.marker( compared )
    clear <- !is.na( best )
    own <- tissue.lead.markers( compared )
    if ( !clear ) {
        used <- names( channels )[ channels %in% unlist( gate.defs[[ marked[ 1L ] ]][ c( "gate.marker.x", "gate.marker.y" ) ] ) ]
        both <- all( used %in% ag.lead$classical )
        best <- if ( both ) "both" else intersect( used, ag.lead$classical )[ 1L ]
        message( sprintf( "Macrophages: none of %s shows two groups of cells; %s.", paste( names( channels ), collapse = ", " ),
                          if ( both ) "the gate needs both of its markers" else paste( best, "leads the gate" ) ) )
    }
    for ( i in marked ) {
        if ( best != "both" ) {
            second <- second.marker( best, names( channels ) )
            gate.defs[[ i ]] <- lead.gate( gate.defs[[ i ]], channels[[ best ]], channels[[ second ]],
                                           if ( second %in% ag.lead$classical ) "parted" else "below", lead$population )
            if ( !clear ) gate.defs[[ i ]]$gate.param$mixture.cut.x <- "brightest"
        }
        gate.defs[[ i ]]$gate.param$lead$marker <- best
        gate.defs[[ i ]]$gate.param$lead$tissues <- if ( length( own ) ) as.list( own )
    }
    if ( !clear ) return( list( gate.defs = gate.defs, compared = compared ) )
    dip <- sort( tapply( compared$dip, compared$marker, mean ), decreasing = TRUE )
    message( sprintf( "Macrophages are gated by %s first, which separates them best (dip statistic %s).", best,
                      paste( sprintf( "%s %.3f", names( dip ), dip ), collapse = ", " ) ) )
    list( gate.defs = gate.defs, compared = compared )
}


#' Gate led by one marker
#'
#' @title Lead Gate
#'
#' @param gate.def Gate definition with two markers.
#' @param lead,second Channels.
#' @param cut Cut of the second marker, as \code{mixture.cut} in
#'   \code{\link{compute.threshold}}.
#' @param population Key of the population both thresholds are calculated on.
#'
#' @return The gate definition.
#'
#' @keywords internal
lead.gate <- function( gate.def, lead, second, cut, population ) {
    gate.def$gate.marker.x <- lead
    gate.def$gate.marker.y <- second
    gp <- gate.def$gate.param
    gp[ c( outer( c( "replicate.", "expected.", "borrowed.", "within.", "bright.group.", "rare.group.", "mixture.components.",
                     "mixture.cut.", "algorithm." ), c( "x", "y" ), paste0 ) ) ] <- NULL
    gp$algorithm.x <- gp$algorithm.y <- gate.def$algorithm <- "mixture"
    gp$mixture.cut.y <- cut
    gp$within.y <- "+"
    gp$settled.x <- gp$settled.y <- TRUE
    gate.def$gate.param <- gp
    for ( axis in c( "x", "y" ) ) gate.def <- threshold.on.population( gate.def, axis, population )
    gate.def
}
