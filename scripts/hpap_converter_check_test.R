# hpap_converter_check_test.R
#
# Acceptance check of the FlowJo converter on the HPAP workspace, with no
# review edits (PLAN_converter_fixes.md, items 1 to 4; item 5 is the usual
# FlowJo-count check on the trained model).
#
# Run on the PC, in a fresh R session, after the usual HPAP setup has made
# `fcs.setup` and `ap` (the objects the 2026-12-16 conversion used: the 24
# training subsamples marked for gate calculation), with AutoGating 0.4.1
# loaded.  Edit the three paths below.  Writes to out.dir:
#   conversion.csv   the proposals (algorithm, agreements per axis, repeats)
#   regions.csv      per imported population: drawn shape vs its region
#   summary.txt      the checks below, as printed

library( AutoGating )
`%||%` <- function( a, b ) if ( is.null( a ) ) b else a

wsp     <- "C:/path/to/HPAP_lineage_hierarchy_edited_onscreen.wsp"
out.dir <- "C:/path/to/Clustering_comparison/hpap/conversion_20261217"
source.name <- "All Samples"

dir.create( out.dir, showWarnings = FALSE, recursive = TRUE )
sink( file.path( out.dir, "summary.txt" ), split = TRUE )

ns <- asNamespace( "AutoGating" )
imp <- import.flowjo.workspace( wsp, fcs.setup, ap, source = source.name )
defs <- imp$gate.definitions
data <- ns$training.set( fcs.setup, ap )$data
transforms <- fcs.setup$ap$transform.params
ctx <- ns$gate.context( transforms = transforms )
cat( sprintf( "%d gates, %d populations imported; %d training events\n\n", length( defs ),
              sum( lengths( lapply( defs, `[[`, "populations" ) ) ), nrow( data ) ) )

# 1. Regions: each imported threshold population's events as drawn against
#    its region at the gate's drawn edges, on the training events.
#    agreement = events in both / events in the larger; below 0.9 is listed.
asis <- ns$train.boundaries( defs, data, transforms = transforms )
rows <- list()
for ( g in defs ) {
    if ( !( ns$gate.type.of( g ) %in% ns$ag.threshold.types ) ) next
    idx <- asis$parent.events[[ g$gate.name ]]
    if ( length( idx ) < 50L ) next
    parent <- data[ idx, , drop = FALSE ]
    axes <- ns$threshold.axes( g )
    edges <- vapply( axes, function( a ) {
        e <- ns$fj.channel.edge( g, ns$axis.channel( g, a ) )
        if ( is.null( e ) ) NA_real_ else e
    }, numeric( 1 ) )
    drawn <- ns$population.masks( g, g$template, parent )
    at.edges <- list()
    if ( !anyNA( edges ) ) {
        g2 <- g
        g2$algorithm <- "tail"
        gp <- g2$gate.param %||% list()
        for ( a in axes ) gp[[ paste0( "fixed.threshold.", a ) ]] <- edges[[ a ]]
        g2$gate.param <- gp
        b <- tryCatch( ns$calculate.gate( parent, g2, ctx ), error = function( e ) list() )
        if ( length( b ) ) at.edges <- ns$population.masks( g2, b, parent )
    }
    for ( p in names( g$populations ) ) {
        d <- drawn[[ p ]]
        m <- at.edges[[ p ]]
        agree <- if ( is.null( d ) || is.null( m ) ) NA_real_ else {
            top <- max( sum( d ), sum( m ) )
            if ( top ) sum( d & m ) / top else 1
        }
        rows[[ length( rows ) + 1L ]] <- data.frame(
            gate = g$gate.name, population = p, type = g$gate.type,
            region = g$populations[[ p ]]$region, n.parent = length( idx ),
            drawn = if ( is.null( d ) ) NA_real_ else mean( d ),
            region.at.edges = if ( is.null( m ) ) NA_real_ else mean( m ),
            agreement = agree, stringsAsFactors = FALSE )
    }
}
regions <- do.call( rbind, rows )
utils::write.csv( regions, file.path( out.dir, "regions.csv" ), row.names = FALSE )
low <- regions[ !is.na( regions$agreement ) & regions$agreement < 0.9, ]
cat( sprintf( "1. Regions: %d threshold populations compared, %d with agreement below 0.9, %d not compared\n",
              nrow( regions ), nrow( low ), sum( is.na( regions$agreement ) ) ) )
if ( nrow( low ) ) print( low[ order( low$agreement ), ], row.names = FALSE )
cat( "\n" )

# Conversion.
conv <- convert.imported.gates( defs, data, transforms, fcs.setup$fcs.panel )
prop <- conv$proposals
by.name <- ns$gates.by.name( conv$gate.definitions )
prop$channel.x <- vapply( prop$gate, function( n ) ns$axis.channel( by.name[[ n ]], "x" ) %||% NA_character_, "" )
prop$channel.y <- vapply( prop$gate, function( n ) {
    g <- by.name[[ n ]]
    if ( identical( g$gate.type, "2dsep" ) ) ns$axis.channel( g, "y" ) else NA_character_
}, "" )
utils::write.csv( prop, file.path( out.dir, "conversion.csv" ), row.names = FALSE )
cat( sprintf( "Converted %d gates.\n\n", nrow( prop ) ) )

# 2. Algorithms on the activation and progenitor markers.
show <- c( "gate", "type", "channel.x", "algorithm.x", "agreement.tail.x", "agreement.mixture.x",
           "channel.y", "algorithm.y", "agreement.tail.y", "agreement.mixture.y" )
markers <- "CD25|CD69|HLA|PD.?1|CXCR5|CD34|CD123|CD38"
hit <- grepl( markers, prop$channel.x, ignore.case = TRUE ) | grepl( markers, prop$channel.y, ignore.case = TRUE )
cat( "2. Algorithms on CD25, CD69, HLA-DR, PD1, CXCR5, CD34, CD123, CD38:\n" )
print( prop[ hit, show ], row.names = FALSE )
cat( "\nAlgorithm counts per axis:\n" )
print( table( c( prop$algorithm.x, prop$algorithm.y ), useNA = "no" ) )
cat( "\n" )

# 3. Monocytes-other / Non-Monocytes complementary; NK cells not a cell gate.
trained <- ns$train.boundaries( conv$gate.definitions, data, transforms = transforms )
mono <- Filter( function( g ) all( c( "Monocytes-other", "Non-Monocytes" ) %in% names( g$populations ) ),
                conv$gate.definitions )
cat( "3. Monocytes-other and Non-Monocytes:\n" )
if ( length( mono ) == 0L ) {
    cat( "   not in one gate\n" )
} else {
    g <- mono[[ 1L ]]
    a <- trained$events[[ g$gate.name ]][[ "Monocytes-other" ]]
    b <- trained$events[[ g$gate.name ]][[ "Non-Monocytes" ]]
    cat( sprintf( "   gate '%s', %s on %s, algorithm %s; %d and %d events, %d in both\n", g$gate.name,
                  g$gate.type, g$gate.marker.x, g$algorithm, length( a ), length( b ),
                  length( intersect( a, b ) ) ) )
}
nk <- Filter( function( g ) "NK cells" %in% names( g$populations ), conv$gate.definitions )
for ( g in nk )
    cat( sprintf( "   NK cells: gate '%s', %s, algorithm %s\n", g$gate.name, g$gate.type, g$algorithm ) )
cat( "\n" )

# 4. Gates repeating a gate above them.
cat( "4. Gates repeating a gate above them:\n" )
print( prop[ !is.na( prop$repeats ), c( "gate", "repeats" ) ], row.names = FALSE )

sink()
