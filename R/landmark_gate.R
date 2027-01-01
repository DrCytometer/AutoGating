# Cells gate on scatter from lineage landmarks.  Cells are found first by their
# markers, without a scatter gate: viable, CD45+ where stained, and positive for
# a lineage marker.  The gate is drawn round the scatter of these landmark
# cells, so it holds monocytes as well as lymphocytes however the debris lies.

# Landmark markers:
#   human   all of those in `human` that are stained, in a panel with CD3 and CD14.
#           Without one of the two, all of those in `human.other`: the small round
#           cells are then those of the first lymphocyte marker found on enough
#           cells, and the viable cells without any marker stand in for the
#           monocytes where CD14 is not stained
#   mouse   one marker of lymphocytes and one of myeloid cells: the first of each
#           list that is stained and found on enough cells.  CD4 and CD11b come
#           first.  With a CD45 stain, cells without it (tissue cells) do not
#           count as cells that lack a landmark.  In a panel without a myeloid
#           marker, the viable cells without any lymphocyte marker stand in for
#           the myeloid cells.  Autofluorescent cells look
#           positive for everything, so the lymphocytes are those without the
#           markers of other lineages, and T cells carry CD3 where it is stained.
#
# Settings of the landmark gate:
#   markers      landmark markers (see above)
#   min.events   fewest events of a landmark
#   keep         share of each landmark's events inside its density contour
#   max.events   events a contour is calculated on
#   grid         grid points of the density on each axis
#   small.dip    deepest point between small and full-sized T cells, as a
#                fraction of the small cells' peak
#   small.dead   small T cells are cut off as dying when the dead share among the
#                events of their size is at least this many times that at full size
#                (human); in mouse tissues small T cells are always cut off
#   small.peak   smallest peak of T cell size, as a fraction of the highest (mouse)
#   small.size   largest size of small T cells, as a fraction of the others' (mouse)
#   unmarked     largest share of the viable events that may lie outside the gate
#                above the T cells on side scatter: more are cells without a
#                landmark, such as the granulocytes of whole blood
#   granulocyte  landmark that neutrophils carry; in whole blood its cells may be
#                smaller than the T cells
ag.landmark <- list(
    markers    = list( human = c( "CD3", "CD4", "CD14", "CD16", "CD56" ),
                       human.other = c( "CD3", "CD4", "CD8", "CD19", "CD20", "CD56", "CD14", "CD16" ),
                       mouse = list( lymphoid = c( "CD4", "CD3", "CD19", "B220", "CD8" ),
                                     myeloid  = c( "CD11b", "Gr-1", "Ly6G", "Ly6C", "F4/80" ) ) ),
    min.events = 100L,
    keep       = 0.95,
    max.events = 4000L,
    grid       = 100L,
    small.dip  = 0.9,
    small.dead = 3,
    small.peak = 0.05,
    small.size = 0.75,
    unmarked   = 0.2,
    granulocyte = "CD16"
)


#' Landmark channels of a panel
#'
#' @title Landmark Channels
#'
#' @param stained Stained channels (\code{\link{stained.channels}}).
#' @param species "human" or "mouse".
#'
#' @return List with \code{markers} (named list marker -> channel) for human,
#'   \code{lymphoid} and, where stained, \code{myeloid} (the same, first choice first) for mouse;
#'   \code{viability} and \code{cd45} (channel, where stained).  \code{NULL}
#'   when no lymphocyte marker is stained.
#'
#' @keywords internal
landmark.channels <- function( stained, species = "human" ) {
    ch <- function( m ) if ( plain.marker( m ) %in% names( stained ) ) unname( stained[[ plain.marker( m ) ]] )
    among <- function( markers ) {
        found <- stats::setNames( lapply( markers, ch ), markers )
        found[ lengths( found ) > 0L ]
    }
    markers <- if ( species == "mouse" ) lapply( ag.landmark$markers$mouse, among )
               else list( markers = among( ag.landmark$markers$human ) )
    if ( species != "mouse" && !all( c( "CD3", "CD14" ) %in% names( markers$markers ) ) )
        markers <- list( markers = among( ag.landmark$markers$human.other ) )
    if ( !length( setdiff( names( markers[[ 1L ]] ), c( "CD14", "CD16" ) ) ) )
        return( NULL )
    out <- c( markers, list( viability = ch( "VIABILITY" ), cd45 = ch( "CD45" ) ) )
    out[ lengths( out ) > 0L ]
}


#' Landmarks that a gate is drawn from
#'
#' @title Landmark Roles
#'
#' @param channels Channels from \code{\link{landmark.channels}}.
#' @param found Named list marker -> logical vector of its cells.
#'
#' @return Named character vector: the marker of the small round cells
#'   (\code{lymphoid}) and that of the larger ones (\code{myeloid}).
#'
#' @keywords internal
landmark.roles <- function( channels, found ) {
    first <- function( markers ) {
        n <- vapply( found[ markers ], sum, numeric( 1 ) )
        markers[ c( which( n >= ag.landmark$min.events ), which.max( n ) )[ 1L ] ]
    }
    human <- names( channels$markers )
    if ( all( c( "CD3", "CD14" ) %in% human ) ) return( c( lymphoid = "CD3", myeloid = "CD14" ) )
    if ( length( human ) )
        return( c( lymphoid = first( setdiff( human, c( "CD14", "CD16" ) ) ),
                   myeloid = if ( "CD14" %in% human ) "CD14" else "unmarked" ) )
    c( lymphoid = first( names( channels$lymphoid ) ),
       myeloid = if ( length( channels$myeloid ) ) first( names( channels$myeloid ) ) else "unmarked" )
}


#' Give a landmark gate the channels of its landmarks
#'
#' @title Give Landmarks
#'
#' @param gate.def Gate definition.
#' @param channel.map Named list channel -> marker name.
#' @param panel Panel table (\code{\link{stained.channels}}), or \code{NULL}.
#'
#' @return The definition; with algorithm "landmarks" and no landmarks yet,
#'   \code{gate.param$landmarks} is set to those of the panel.
#' @param species "human" or "mouse".
#'
#' @keywords internal
give.landmarks <- function( gate.def, channel.map, panel = NULL, species = "human" ) {
    if ( identical( gate.def$algorithm, "landmarks" ) && is.null( gate.def$gate.param$landmarks ) )
        gate.def$gate.param$landmarks <- landmark.channels( stained.channels( channel.map, panel ), species )
    gate.def
}


#' Landmark cells among ungated events
#'
#' @title Landmark Cells
#'
#' @description
#' Events on scale on both scatter channels that are viable, CD45+ and positive
#' for a landmark marker, each cut by \code{\link{threshold.mixture}} on the events
#' left by the one before.  Events positive for both the lymphoid and the myeloid
#' landmark (\code{\link{landmark.roles}}) are left out, and NK and monocyte
#' landmarks (CD16, CD56) are taken from the cells without the lymphoid one.  In a
#' panel without a myeloid marker (mouse) or CD14 (human), the cells negative for
#' every marker are the \code{unmarked} landmark, which takes the place of the
#' myeloid one.
#'
#' @param data Numeric matrix of events on the display scale.
#' @param scatter The two scatter channels.
#' @param channels Channels from \code{\link{landmark.channels}}.
#' @param transforms Named list channel -> transform parameters.
#'
#' @return List with \code{on.scale}, \code{viable} and \code{live} (viable and
#'   CD45+), all logical vectors,
#'   \code{landmarks} (named list of logical vectors) and \code{roles}.
#'
#' @keywords internal
landmark.cells <- function( data, scatter, channels, transforms = NULL ) {
    on <- is.finite( rowSums( data[ , scatter, drop = FALSE ] ) )
    for ( ch in scatter ) {
        pile <- saturation.cut( data[ , ch ], 5e-4 )
        if ( !is.null( pile ) ) on <- on & data[ , ch ] < pile
    }
    cut <- function( ch, among ) {
        x <- data[ among, ch ]
        threshold.mixture( x[ x > -0.5 & x < 1.2 ] )
    }
    live <- on
    mouse <- is.null( channels$markers )
    leukocytes <- function( among ) {
        if ( !has.value( channels$cd45 ) ) return( among )
        t <- cut( channels$cd45, among )
        if ( mouse && !is.null( transforms[[ channels$cd45 ]] ) )
            t <- threshold.without.negatives( data[ among, channels$cd45 ], t,
                                              make.transform( transforms[[ channels$cd45 ]] )$forward( 0 ) )
        among & data[ , channels$cd45 ] > t
    }
    # In mouse tissues most events may be debris without CD45, which would set
    # the viability threshold.
    if ( mouse ) live <- leukocytes( live )
    if ( has.value( channels$viability ) )
        live <- live & data[ , channels$viability ] < cut( channels$viability, live )
    viable <- live
    if ( !mouse ) live <- leukocytes( live )
    found <- lapply( c( channels$markers, channels$lymphoid, channels$myeloid ),
                     function( ch ) live & data[ , ch ] > cut( ch, live ) )
    unmarked <- if ( length( channels$myeloid ) == 0L && is.null( channels$markers[[ "CD14" ]] ) )
        live & !Reduce( `|`, found )
    if ( mouse ) found <- clean.lymphocytes( found )
    found$unmarked <- unmarked
    roles <- landmark.roles( channels, found )
    if ( mouse ) {
        rare <- sum( found[[ roles[[ "lymphoid" ]] ]] ) < ag.landmark$min.events
        if ( rare ) found[[ roles[[ "lymphoid" ]] ]] <- Reduce( `|`, found[ names( channels$lymphoid ) ] )
        found <- found[ roles ]
    }
    t.cells <- found[[ roles[[ "lymphoid" ]] ]]
    both <- t.cells & found[[ roles[[ "myeloid" ]] ]]
    found <- lapply( found, function( p ) p & !both )
    for ( m in setdiff( intersect( c( "CD16", "CD56" ), names( found ) ), roles ) ) found[[ m ]] <- found[[ m ]] & !t.cells
    list( on.scale = on, viable = viable, live = live, landmarks = found, roles = roles )
}


#' Lymphocytes without the markers of other lineages
#'
#' @title Clean Lymphocytes
#'
#' @param found Named list marker -> logical vector of its cells.
#'
#' @return \code{found}: the B cells without a T cell and a myeloid marker, the T
#'   cells without a B cell and a myeloid marker and with CD3 where that is among
#'   the markers.  Each lineage is told by its first marker there is.
#'
#' @keywords internal
clean.lymphocytes <- function( found ) {
    without <- function( ... ) {
        first <- unlist( lapply( list( ... ), function( m ) intersect( m, names( found ) )[ 1L ] ) )
        first <- first[ !is.na( first ) ]
        if ( length( first ) ) !Reduce( `|`, found[ first ] ) else TRUE
    }
    t.cell  <- c( "CD3", "CD4", "CD8" )
    b.cell  <- c( "CD19", "B220" )
    myeloid <- c( "CD11b", "Ly6G", "F4/80" )
    out <- found
    for ( m in intersect( t.cell, names( found ) ) )
        out[[ m ]] <- found[[ m ]] & without( b.cell, myeloid ) & ( found[[ "CD3" ]] %||% TRUE )
    for ( m in intersect( b.cell, names( found ) ) )
        out[[ m ]] <- found[[ m ]] & without( t.cell, myeloid )
    out
}


#' Debris cut from the size of T cells
#'
#' @title Landmark Debris Cut
#'
#' @description
#' T cells have one size, so a second peak of smaller ones on forward
#' scatter (looked for at the side scatter of T cells) is dying cells, provided that dead cells are much more frequent at
#' that size than at full size (\code{ag.landmark$small.dead}).  The cut is the
#' lowest density between the two peaks.
#'
#' In mouse tissues the small cells may outnumber the others, and large
#' autofluorescent cells may be left among the T cells, so the T cells' own peak is
#' the one with the least side scatter.  The small ones are always cut off.
#'
#' @param forward,side Scatter values of all events.
#' @param cells Landmark cells (\code{\link{landmark.cells}}).
#' @param mouse Whether the cells are from a mouse.
#'
#' @return The cut on forward scatter, or \code{NULL} when none is needed.
#'
#' @keywords internal
landmark.debris.cut <- function( forward, side, cells, mouse = FALSE ) {
    lymphoid <- cells$landmarks[[ cells$roles[[ "lymphoid" ]] ]]
    top <- stats::quantile( side[ lymphoid ], 0.95, names = FALSE )
    low <- cells$on.scale & side < top
    x <- forward[ lymphoid & low ]
    k <- kde.grid( x[ x <= stats::quantile( x, 0.99, names = FALSE ) ] )
    main <- which.max( k$density )
    peaks <- find.peaks( k$density )
    if ( mouse ) {
        near <- 5 * ( k$grid[ 2L ] - k$grid[ 1L ] )
        peaks <- peaks[ k$density[ peaks ] > ag.landmark$small.peak * k$density[ main ] ]
        height <- vapply( peaks, function( p ) stats::median( side[ lymphoid & low & abs( forward - k$grid[ p ] ) < near ] ), numeric( 1 ) )
        if ( length( peaks ) ) main <- peaks[ which.min( height ) ]
        peaks <- peaks[ k$grid[ peaks ] < ag.landmark$small.size * k$grid[ main ] ]
    }
    peaks <- peaks[ peaks < main & k$density[ peaks ] > 0.05 * k$density[ main ] ]
    if ( !length( peaks ) )
        return( NULL )
    small <- peaks[ which.max( k$density[ peaks ] ) ]
    dip <- small + which.min( k$density[ small:main ] ) - 1L
    if ( k$density[ dip ] > ag.landmark$small.dip * k$density[ small ] )
        return( NULL )
    cut <- k$grid[ dip ]
    if ( mouse ) return( cut )
    sized <- low & forward > stats::quantile( x, 0.01, names = FALSE )
    dead <- function( events ) mean( !cells$live[ events ] )
    if ( dead( sized & forward < cut ) < ag.landmark$small.dead * dead( sized & forward >= cut ) )
        return( NULL )
    cut
}


#' Outline of the densest part of a set of events
#'
#' @title Density Outline
#'
#' @param xy Two-column matrix.
#' @param limits Range of the grid, \code{c(x.lo, x.hi, y.lo, y.hi)}.
#' @param keep Share of the events inside the outline.
#'
#' @return Two-column matrix of outline points; pieces smaller than 5\% of the
#'   largest are left out.
#'
#' @keywords internal
outline.densest.part <- function( xy, limits, keep = ag.landmark$keep ) {
    if ( nrow( xy ) > ag.landmark$max.events )
        xy <- xy[ round( seq( 1, nrow( xy ), length.out = ag.landmark$max.events ) ), , drop = FALSE ]
    width <- apply( xy, 2L, function( v ) {
        b <- MASS::bandwidth.nrd( v )
        if ( is.finite( b ) && b > 0 ) b else max( diff( range( v ) ), 1e-6 ) * 0.01
    } )
    d <- MASS::kde2d( xy[ , 1L ], xy[ , 2L ], h = width, n = ag.landmark$grid, lims = limits )
    z <- sort( d$z, decreasing = TRUE )
    level <- z[ which( cumsum( z ) / sum( z ) >= keep )[ 1L ] ]
    lines <- grDevices::contourLines( d$x, d$y, d$z, levels = level )
    size <- vapply( lines, function( l ) {
        i <- c( seq_along( l$x )[ -1L ], 1L )
        abs( sum( l$x * l$y[ i ] - l$x[ i ] * l$y ) ) / 2
    }, numeric( 1 ) )
    do.call( rbind, lapply( lines[ size > 0.05 * max( size ) ], function( l ) cbind( l$x, l$y ) ) )
}


#' Cells gate from lineage landmarks
#'
#' @title Landmark Cells Gate Boundary
#'
#' @description
#' The convex hull of the density outlines (\code{\link{outline.densest.part}}) of all
#' landmark populations (\code{\link{landmark.cells}}) on forward against side
#' scatter.  T cells are the smallest cells wanted, so landmark cells smaller
#' than nearly all T cells are left out; the T cells themselves lose the small
#' dying ones that \code{\link{landmark.debris.cut}} finds.  Each landmark counts
#' the same whatever its size, so a sample with few monocytes keeps them.
#' The gate is a \code{\link{calc.cells}} rectangle without enough T cells or
#' myeloid cells, and where more than \code{ag.landmark$unmarked} of the viable cells
#' lie outside it and high on side scatter (granulocytes of whole blood).
#'
#' With \code{gate.param$sample} "whole blood" the gate is drawn for
#' granulocytes too.  Neutrophils can be smaller than T cells on forward scatter,
#' so CD16+ cells are kept whatever their size, and where many viable cells high
#' on side scatter carry no landmark marker, those of at least the size of T cells
#' are a landmark of their own instead of a reason for the rectangle.
#'
#' @inheritParams calculate.gate
#' @param pops Populations (\code{\link{free.populations}}).
#'
#' @return Named list of boundary entries (\code{\link{free.entries}}).
#'
#' @keywords internal
calc.landmark.cells <- function( data, gate.def, ctx, pops ) {
    scatter <- c( gate.def$gate.marker.x, gate.def$gate.marker.y )
    channels <- gate.def$gate.param$landmarks
    rectangle <- function( why ) {
        ctx$notes <- c( ctx$notes, paste( why, "a rectangle was used" ) )
        calc.cells( data, gate.def, ctx, pops )
    }
    if ( is.null( channels ) || !all( unlist( channels ) %in% colnames( data ) ) )
        return( rectangle( "the landmark markers are not all measured;" ) )
    cells <- landmark.cells( data, scatter, channels, ctx$transforms )
    mouse <- is.null( channels$markers )
    lymphoid <- cells$roles[[ "lymphoid" ]]
    enough <- function() vapply( cells$landmarks, sum, numeric( 1 ) ) >= ag.landmark$min.events
    if ( !all( enough()[ cells$roles ] ) )
        return( rectangle( sprintf( "too few %s or %s cells to place the gate;", lymphoid, cells$roles[[ "myeloid" ]] ) ) )
    forward <- data[ , scatter[ 1L ] ]
    side <- data[ , scatter[ 2L ] ]
    top <- stats::quantile( side[ cells$landmarks[[ lymphoid ]] ], 0.95, names = FALSE )
    small <- landmark.debris.cut( forward, side, cells, mouse )
    note <- character( 0 )
    if ( !is.null( small ) ) {
        cells$landmarks[[ lymphoid ]] <- cells$landmarks[[ lymphoid ]] & forward >= small
        note <- sprintf( "small dying cells below %.3g on %s were left out", small, scatter[ 1L ] )
    }
    lowest <- stats::quantile( forward[ cells$landmarks[[ lymphoid ]] ], ( 1 - ag.landmark$keep ) / 2, names = FALSE )
    blood <- identical( gate.def$gate.param$sample, "whole blood" )
    sized <- setdiff( names( cells$landmarks ), if ( blood ) ag.landmark$granulocyte )
    cells$landmarks[ sized ] <- lapply( cells$landmarks[ sized ], `&`, forward >= lowest )
    outline <- function() {
        use <- lapply( cells$landmarks[ enough() ], function( p ) data[ p, scatter, drop = FALSE ] )
        span <- apply( do.call( rbind, use ), 2L, range )
        span <- span + rep( apply( span, 2L, diff ), each = 2L ) * c( -0.05, 0.05 )
        points <- do.call( rbind, lapply( use, outline.densest.part, limits = as.numeric( span ) ) )
        hull <- points[ grDevices::chull( points ), , drop = FALSE ]
        rbind( hull, hull[ 1L, ] )
    }
    hull <- outline()
    if ( mouse ) for ( k in 1:2 ) {    # events beyond the scale stay outside
        pile <- saturation.cut( data[ , scatter[ k ] ], 5e-4 )
        if ( !is.null( pile ) ) hull[ , k ] <- pmin( hull[ , k ], pile )
    }
    whole <- if ( mouse ) cells$live else cells$viable
    beyond <- whole & side > top
    outside <- beyond & !inside.polygon( forward, side, hull )
    many <- sum( outside ) > ag.landmark$unmarked * sum( whole )
    if ( many && blood ) {
        cells$landmarks$unmarked <- ( cells$landmarks$unmarked %||% FALSE ) | ( outside & forward >= lowest )
        hull <- outline()
    } else if ( many )
        return( rectangle( "many cells high on side scatter carry no landmark marker;" ) )
    ctx$notes <- c( ctx$notes, note )
    free.entries( list( boundary = unname( hull ),
                        threshold.x = NA_real_, threshold.y = NA_real_, region = "inside" ), pops )
}
