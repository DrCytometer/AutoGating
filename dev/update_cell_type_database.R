# update_cell_type_database.R
#
# Copies Honeychrome's cell type database into the package
# (inst/extdata/cell_type_database.csv). Edit the definitions in Honeychrome
# and run this from the package folder before a release:
#   Rscript dev/update_cell_type_database.R <honeychrome repository>

args <- commandArgs( TRUE )
if ( length( args ) != 1L )
    stop( "Usage: Rscript dev/update_cell_type_database.R <honeychrome repository>" )
from <- file.path( args[ 1L ], "src/honeychrome/bundled_plugins/drc_cell_type_database.csv" )
to <- "inst/extdata/cell_type_database.csv"
stopifnot( file.exists( from ), file.exists( "DESCRIPTION" ) )

read <- function( path ) utils::read.csv( path, encoding = "UTF-8", na.strings = character( 0 ) )
new <- read( from )
key <- function( d ) paste( d$cell_type, d$species, sep = " / " )
stopifnot( c( "cell_type", "species", "positive_markers", "negative_markers" ) %in% names( new ),
           !anyDuplicated( key( new ) ) )
if ( !( "discovery" %in% names( new ) ) )
    stop( "The file has no column 'discovery', which marks where discover.populations() starts: add it there first." )
if ( file.exists( to ) ) {
    old <- read( to )
    row <- function( d ) stats::setNames( do.call( paste, c( unname( as.list( d ) ), sep = "\r" ) ), key( d ) )
    both <- intersect( key( old ), key( new ) )
    message( "Added: ", paste( setdiff( key( new ), key( old ) ), collapse = ", " ) )
    message( "Removed: ", paste( setdiff( key( old ), key( new ) ), collapse = ", " ) )
    message( "Changed: ", paste( both[ row( old )[ both ] != row( new )[ both ] ], collapse = ", " ) )
}
if ( !file.copy( from, to, overwrite = TRUE ) )
    stop( "Could not write ", to )
