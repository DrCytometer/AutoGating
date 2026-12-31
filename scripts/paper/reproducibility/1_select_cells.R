# 1_select_cells.R
#
# Applies the drawn gates of the FlowJo workspace to every sample and takes the cells
# that both methods are scored on: up to cells.per.sample live single lymphocytes, at
# random.  The file for AutoGating also holds the other events (debris, doublets, dead
# cells) in the proportion of the original file, since AutoGating removes them with its
# own gates.
#
# Writes in <out.dir>:
#   fcs/M<mouse>.fcs     compensated events of the channels in panel.csv
#   drawn/<mouse>.rds    per event of that file: `scored`, one of these cells
#   drawn_counts.csv     events per drawn gate here and as saved by FlowJo
#
#   Rscript 1_select_cells.R

source( "settings.R" )
suppressMessages( { library( AutoGating ); library( flowCore ) } )
package <- asNamespace( "AutoGating" )
panel <- utils::read.csv( "panel.csv", stringsAsFactors = FALSE )
sources <- Filter( function( s ) s$kind == "sample" && grepl( "^Spleen", s$name ), read.flowjo.workspace( workspace )$sources )
names( sources ) <- vapply( sources, `[[`, "", "name" )

#' TRUE for the points inside a polygon given by its vertices (two columns).
in.polygon <- function( x, y, vertices ) {
    n <- nrow( vertices ); inside <- logical( length( x ) ); j <- n
    for ( i in seq_len( n ) ) {
        a <- vertices[ i, ]; b <- vertices[ j, ]
        w <- which( ( a[ 2L ] > y ) != ( b[ 2L ] > y ) )
        w <- w[ x[ w ] < ( b[ 1L ] - a[ 1L ] ) * ( y[ w ] - a[ 2L ] ) / ( b[ 2L ] - a[ 2L ] ) + a[ 1L ] ]
        inside[ w ] <- !inside[ w ]
        j <- i
    }
    inside
}

#' Membership of every event in each drawn population, as a named list.
drawn.populations <- function( source, x ) {
    member <- list()
    for ( p in package$fj.populations( source ) ) {
        gate <- p$gate
        channels <- sub( "^Comp-", "", gate$channels )
        if ( gate$kind == "rectangle" ) {
            inside <- rep( TRUE, nrow( x ) )
            for ( i in seq_along( channels ) ) {
                limits <- gate$bounds[[ i ]]
                if ( is.finite( limits[ 1L ] ) ) inside <- inside & x[ , channels[ i ] ] >= limits[ 1L ]
                if ( is.finite( limits[ 2L ] ) ) inside <- inside & x[ , channels[ i ] ] < limits[ 2L ]
            }
        } else {
            # Polygons have straight edges on the display scale of the workspace.
            shown <- lapply( 1:2, function( i ) {
                display <- package$fj.display.transform( source$transforms[[ gate$channels[ i ] ]] )
                f <- if ( is.null( display ) ) identity else display$forward
                list( x = f( x[ , channels[ i ] ] ), vertices = f( gate$vertices[ , i ] ) )
            } )
            inside <- in.polygon( shown[[ 1L ]]$x, shown[[ 2L ]]$x, cbind( shown[[ 1L ]]$vertices, shown[[ 2L ]]$vertices ) )
        }
        if ( !gate$inside ) inside <- !inside
        parent <- paste( utils::head( p$path, -1L ), collapse = "/" )
        if ( nzchar( parent ) ) inside <- inside & member[[ parent ]]
        member[[ paste( p$path, collapse = "/" ) ]] <- inside
    }
    member
}

viable <- "Lymphocytes/Single Cells/viable"
counts <- list()
for ( name in names( sources ) ) {
    mouse <- sub( ".*Mouse_(\\d+)_.*", "\\1", name )
    x <- AutoSpectral::readFCS( file.path( fcs.dir, name ) )
    spillover <- Filter( Negate( is.null ), spillover( read.FCS( file.path( fcs.dir, name ), which.lines = 1L ) ) )[[ 1L ]]
    x[ , colnames( spillover ) ] <- x[ , colnames( spillover ) ] %*% solve( spillover )
    member <- drawn.populations( sources[[ name ]], x )
    counts[[ name ]] <- data.frame( mouse = mouse, population = names( member ), here = vapply( member, sum, 0L ),
                                    flowjo = vapply( package$fj.populations( sources[[ name ]] ), `[[`, 0, "count" ), row.names = NULL )

    cells <- which( member[[ viable ]] )
    set.seed( 1L )
    scored <- if ( length( cells ) > cells.per.sample ) sort( sample( cells, cells.per.sample ) ) else cells
    others <- setdiff( seq_len( nrow( x ) ), cells )
    set.seed( 2L )
    rows <- sort( c( scored, sample( others, round( length( others ) * length( scored ) / length( cells ) ) ) ) )
    suppressWarnings( write.FCS( flowFrame( x[ rows, panel$dye ] ), out( "fcs", paste0( "M", mouse, ".fcs" ) ) ) )
    saveRDS( list( scored = rows %in% scored ),
             out( "drawn", paste0( mouse, ".rds" ) ) )
    message( name, ": ", length( scored ), " cells" )
}
utils::write.csv( do.call( rbind, counts ), out( "drawn_counts.csv" ), row.names = FALSE )
