# display_scales.R
#
# Display scales stored with an experiment: the biexponential, logicle and
# log scales of a FlowJo workspace (.wsp, .wspt), and those of the gates and
# plots of a SpectroFlo experiment (.Expt) or worksheet (.WTML).  They are
# read as transform parameters (see transform.R) and matched to the panel by
# parameter name, fluorophore or label, as the gates of a workspace are.
#
# SpectroFlo stores, for each axis with a biexponential scale, a negative
# range R in raw units.  The scale is a logicle with T = 4194304 (the range
# of the parameter), M = 4.5 and W = (M - log10(T / |R|)) / 2, the rule of
# Parks, Roederer & Moore 2006.
# Every plot has its own R, so a marker can have several scales in one
# experiment; the marker takes the median W of the plots its gates are drawn
# on.  R is 0 on plots of a population with no negative events, which says
# nothing about the spread of the negative cells: such plots count only when
# a marker has no other.


spectroflo.logicle <- list( scale.t = 4194304, logicle.m = 4.5 )


#' Read the display scales of a FlowJo or SpectroFlo file
#'
#' @title Read Display Scales
#'
#' @description
#' Reads the logarithmic and biexponential display scales of the
#' fluorescence parameters from a FlowJo workspace (\code{.wsp},
#' \code{.wspt}) or a SpectroFlo experiment or worksheet (\code{.Expt},
#' \code{.WTML}).
#'
#' A FlowJo workspace has one set of scales per sample.  Its biexponential
#' scales are logicles without the extra negative decades some of them have
#' (\code{\link{flowjo.biex.to.logicle}}); arcsinh, hyperlog and linear
#' scales are not taken.
#'
#' A SpectroFlo file has one scale per plot axis.  A parameter takes the
#' median width of the plots its gates are drawn on; without gates, that of
#' the axis ranges set for the tubes, then of the plots whose range was set
#' by hand.
#'
#' @param path Path to the file.
#' @param source Name of the FlowJo group or sample whose scales are read,
#'   or a gating source of \code{\link{read.flowjo.workspace}}.  Default:
#'   the group with the most populations, else the sample with the most;
#'   a group has the scales of its first sample.
#'
#' @return List with \code{path}, \code{source} (name), \code{labels}
#'   (parameter -> label), \code{affixes} (matrix prefixes and suffixes, or
#'   \code{NULL}), \code{transforms} (parameter -> transform parameters, see
#'   \code{\link{make.transform}}) and \code{shortened} (parameters whose
#'   extra negative decades are left out).
#'
#' @seealso \code{\link{import.transform}}
#'
#' @export
read.display.scales <- function( path, source = NULL ) {
    if ( !file.exists( path ) )
        stop( "File not found: ", path )
    root <- tryCatch( xml2::read_xml( path, options = c( "NOBLANKS", "HUGE" ) ), error = function( e )
        stop( sprintf( "'%s' is not a FlowJo workspace or a SpectroFlo experiment or worksheet.", basename( path ) ), call. = FALSE ) )
    scales <- switch( xml2::xml_name( root ),
        Workspace = flowjo.scales( read.flowjo.workspace( path ), source ),
        Experiment = , WorksheetTemplate = spectroflo.scales( root ),
        stop( sprintf( "'%s' is not a FlowJo workspace or a SpectroFlo experiment or worksheet.", basename( path ) ), call. = FALSE ) )
    if ( length( scales$transforms ) == 0L )
        stop( sprintf( "'%s' has no logarithmic or biexponential scale.", basename( path ) ), call. = FALSE )
    c( list( path = path ), scales )
}


#' Is a file one that display scales are read from?
#' @title Display Scale File
#' @param path Path.
#' @return Logical.
#' @keywords internal
is.scale.file <- function( path )
    tolower( tools::file_ext( path ) ) %in% c( "wsp", "wspt", "expt", "wtml" )


#' Display scales of a FlowJo workspace
#' @title FlowJo Scales
#' @param ws Parsed workspace (see \code{\link{read.flowjo.workspace}}).
#' @param source Gating source, its name, or \code{NULL}.
#' @return List with source, labels, affixes, transforms and shortened.
#' @keywords internal
flowjo.scales <- function( ws, source = NULL ) {
    if ( is.character( source ) ) {
        names <- vapply( ws$sources, `[[`, character( 1 ), "name" )
        if ( !( source %in% names ) )
            stop( sprintf( "No group or sample '%s' in the workspace. It has: %s.", source,
                           paste( names, collapse = ", " ) ), call. = FALSE )
        source <- ws$sources[[ match( source, names ) ]]
    }
    source <- source %||% fj.default.source( ws )
    if ( is.null( source ) && length( ws$sources ) )
        source <- ws$sources[[ 1L ]]
    shortened <- character( 0 )
    params <- list()
    for ( p in names( source$transforms ) ) {
        fjt <- source$transforms[[ p ]]
        v <- vapply( fjt$params, fj.num, numeric( 1 ) )
        value <- function( key, default ) {
            x <- if ( key %in% names( v ) ) v[[ key ]] else NA_real_
            if ( is.na( x ) ) default else x
        }
        extra <- 0
        tr <- switch( fjt$kind,
            biex = {
                extra <- value( "neg", 0 )
                flowjo.biex.to.logicle( value( "maxRange", 262144 ), value( "pos", 4.41854 ), 0, value( "width", -10 ) )
            },
            logicle = {
                extra <- value( "A", 0 )
                list( id = 1L, scale.t = value( "T", 262144 ), logicle.w = value( "W", 0.5 ),
                      logicle.m = value( "M", 4.5 ), logicle.a = 0 )
            },
            log = {
                decades <- value( "decades", 4 )
                list( id = 2L, scale.t = value( "offset", 1 ) * 10^decades, log.m = decades )
            },
            NULL )
        if ( is.null( tr ) )
            next
        if ( tr$id == 1L )
            tr$logicle.w <- max( 0, min( tr$logicle.w, tr$logicle.m / 2 ) )
        if ( extra != 0 )
            shortened <- c( shortened, p )
        params[[ p ]] <- tr
    }
    list( source = source$name %||% "", labels = source$labels %||% character( 0 ), affixes = ws$affixes,
          transforms = params, shortened = shortened )
}


#' Display scales of a SpectroFlo experiment or worksheet
#'
#' @title SpectroFlo Scales
#'
#' @description
#' The file is a serialised object graph: an element with a \code{z:Ref}
#' attribute stands for the element with that \code{z:Id}.  The four
#' quadrants of a quadrant gate carry no range of their own.
#'
#' @param root Root node of the file.
#'
#' @return List with source, labels, affixes, transforms and shortened.
#'
#' @keywords internal
spectroflo.scales <- function( root ) {
    ids <- xml2::xml_find_all( root, "//*[@*[local-name()='Id']]" )
    id.of <- xml2::xml_find_chr( ids, "string(@*[local-name()='Id'])" )
    follow <- function( node ) {
        ref <- fj.attr( node, "Ref" )
        if ( is.na( ref ) ) node else ids[[ match( ref, id.of ) ]]
    }
    child <- function( node, name ) {
        k <- fj.child( node, name )
        if ( is.null( k ) ) NULL else follow( k )
    }
    text <- function( node, name ) {
        k <- child( node, name )
        if ( is.null( k ) ) "" else trimws( xml2::xml_text( k ) )
    }
    axis.row <- function( basis, param, range ) {
        if ( is.null( param ) || identical( text( param, "_IsScatter" ), "true" ) || !nzchar( text( param, "_Fluorochrome" ) ) )
            return( NULL )
        top <- child( param, "_DataRange" )
        data.frame( basis = basis, dye = text( param, "_Fluorochrome" ), label = text( param, "_Label" ),
                    top = if ( is.null( top ) ) NA_real_ else fj.num( text( top, "Max" ) ),
                    range = fj.num( range ), stringsAsFactors = FALSE )
    }
    # Both axes of a gate or a plot; `use`: whether each axis counts.
    axes.rows <- function( node, basis, parameters, use = c( TRUE, TRUE ) ) {
        params <- child( node, parameters )
        kinds <- child( node, "_ParameterScales" )
        if ( is.null( params ) || is.null( kinds ) )
            return( NULL )
        params <- xml2::xml_children( params )
        kinds <- xml2::xml_children( kinds )
        rows <- lapply( seq_len( min( 2L, length( params ), length( kinds ) ) ), function( k ) {
            if ( !use[ k ] || xml2::xml_text( follow( kinds[[ k ]] ) ) != "Biexponential" )
                return( NULL )
            axis.row( basis, follow( params[[ k ]] ), text( node, c( "_XRValue", "_YRValue" )[ k ] ) )
        } )
        do.call( rbind, rows )
    }
    all.of <- function( name ) xml2::xml_find_all( root, sprintf( "//*[local-name()='%s']", name ) )

    gates <- lapply( all.of( "GateDesc" ), axes.rows, basis = "gates", parameters = "_GateParameters" )
    tubes <- lapply( all.of( "TubeScaleSetting" ), function( node )
        axis.row( "tubes", child( node, "MatchingParameter" ), text( node, "RValue" ) ) )
    plots <- lapply( all.of( "PlotDesc" ), function( node )
        axes.rows( node, "plots", "_PlotParameters",
                   c( text( node, "_BiexponentialScaleModeX" ), text( node, "_BiexponentialScaleModeY" ) ) == "Manual" ) )
    rows <- do.call( rbind, c( gates, tubes, plots ) )
    rows <- rows[ !is.na( rows$range ), , drop = FALSE ]
    if ( NROW( rows ) == 0L )
        return( list( source = "", labels = character( 0 ), affixes = NULL, transforms = list(), shortened = character( 0 ) ) )

    # One dye can be spelled with and without a space in the same file.
    key <- gsub( "[[:space:]]+", "", tolower( rows$dye ) )
    params <- list()
    labels <- character( 0 )
    for ( k in unique( key ) ) {
        r <- rows[ key == k, , drop = FALSE ]
        own <- r[ r$basis == r$basis[ 1L ], , drop = FALSE ]
        if ( any( own$range < 0 ) )
            own <- own[ own$range < 0, , drop = FALSE ]
        top <- own$top[ !is.na( own$top ) & own$top > 0 ][ 1L ]
        if ( is.na( top ) ) top <- spectroflo.logicle$scale.t
        m <- spectroflo.logicle$logicle.m
        w <- ifelse( own$range < 0, ( m - log10( top / pmax( -own$range, 1 ) ) ) / 2, 0 )
        name <- paste0( r$dye[ 1L ], "-A" )
        params[[ name ]] <- list( id = 1L, scale.t = top, logicle.w = stats::median( pmin( pmax( w, 0 ), m / 2 ) ),
                                  logicle.m = m, logicle.a = 0 )
        labels[ name ] <- c( r$label[ nzchar( r$label ) ], "" )[ 1L ]
    }
    list( source = "", labels = labels, affixes = NULL, transforms = params, shortened = character( 0 ) )
}


#' Match display scales to the channels of an experiment
#'
#' @title Match Display Scales
#'
#' @description
#' Matches the parameters of a scale file to the fluorescence channels
#' (\code{\link{align.flowjo.parameters}}).  A channel matched by several
#' parameters takes the compensated or unmixed one, then the better match.
#' Matches on the closest name only are not used.
#'
#' @param scales Scales (see \code{\link{read.display.scales}}).
#' @param exp Experiment channels (see \code{fj.experiment}).
#'
#' @return \code{data.frame} with channel and parameter (\code{NA} without
#'   a scale), one row per fluorescence channel.
#'
#' @keywords internal
match.display.scales <- function( scales, exp ) {
    found <- align.flowjo.parameters( names( scales$transforms ), scales$labels, exp, scales$affixes )
    methods <- c( "name", "fluorophore", "fluorophore_label_differs", "antigen" )
    found <- found[ found$channel %in% exp$fluorescence & found$method %in% methods, , drop = FALSE ]
    stem <- vapply( found$parameter, fj.parameter.stem, character( 1 ), affixes = scales$affixes )
    found <- found[ order( stem == found$parameter, match( found$method, methods ) ), , drop = FALSE ]
    data.frame( channel = exp$fluorescence, parameter = found$parameter[ match( exp$fluorescence, found$channel ) ],
                stringsAsFactors = FALSE )
}


#' What was taken from a scale file
#' @title Display Scale Messages
#' @param scales Scales (see \code{\link{read.display.scales}}).
#' @param matched Table of \code{\link{match.display.scales}}.
#' @return Character vector.
#' @keywords internal
display.scale.messages <- function( scales, matched ) {
    without <- matched$channel[ is.na( matched$parameter ) ]
    used <- !is.na( matched$parameter )
    c( sprintf( "%d of %d fluorescence channels take their scale from %s%s.", sum( used ), length( used ),
                basename( scales$path ), if ( nzchar( scales$source ) ) sprintf( " (%s)", scales$source ) else "" ),
       if ( length( without ) )
           paste0( "No scale in the file, left unchanged: ", paste( without, collapse = ", " ), "." ),
       if ( any( short <- matched$parameter %in% scales$shortened ) )
           paste0( "The extra negative decades of these scales are left out: ", paste( matched$channel[ short ], collapse = ", " ), "." ) )
}


#' Use the display scales of a FlowJo or SpectroFlo file
#'
#' @title Import Transforms
#'
#' @description
#' Puts the fluorescence channels of a setup on the display scales stored
#' in a FlowJo workspace or a SpectroFlo experiment or worksheet
#' (\code{\link{read.display.scales}}), and re-expresses the events on them.
#' Prefer these scales, which someone has looked at, to widths fitted to the
#' events; \code{\link{auto.transform}} with \code{channels} fits the
#' channels the file has no scale for, which a message names.
#' \code{\link{define.gates}} and \code{\link{run.autogating}} convert a
#' model's boundaries to these transforms (\code{\link{remap.model}}).
#'
#' The file can also be given as \code{transformation.filename} of
#' \code{\link{get.autogating.param}}.
#'
#' @param fcs.setup Setup from \code{\link{setup.autogating}}.
#' @param scales Path to the file, or scales from
#'   \code{\link{read.display.scales}}.
#' @param source Passed to \code{\link{read.display.scales}} with a path.
#' @param channels Channels to change (default every fluorescence channel).
#'
#' @return The setup with \code{fcs.expr.data} and \code{ap$transform},
#'   \code{ap$transform.inv} and \code{ap$transform.params} replaced on the
#'   matched channels.
#'
#' @export
import.transform <- function( fcs.setup, scales, source = NULL, channels = NULL ) {
    if ( is.character( scales ) )
        scales <- read.display.scales( scales, source )
    matched <- match.display.scales( scales, fj.experiment( fcs.setup$fcs.panel ) )
    matched <- matched[ matched$channel %in% ( channels %||% matched$channel ) &
                        matched$channel %in% colnames( fcs.setup$fcs.expr.data ), , drop = FALSE ]
    for ( i in which( !is.na( matched$parameter ) ) )
        fcs.setup <- retransform.channel( fcs.setup, matched$channel[ i ], scales$transforms[[ matched$parameter[ i ] ]] )
    for ( text in display.scale.messages( scales, matched ) ) message( text )
    fcs.setup
}
