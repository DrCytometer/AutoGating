# A simulated gating result: T cells split into CD4 and CD8, with one
# positivity gate per marker on each, and a library with a planted state.

gate <- function( name, type, parent = NULL, pops, regions = "above", x = "FSC-A", y = NULL )
    list( gate.name = name, gate.type = type, gate.marker.x = x, gate.marker.y = y, parent.gate = names( parent ),
          parent.popul = unname( parent ), algorithm = "tail", gate.param = list(),
          populations = Map( function( p, r ) list( label = p, region = r ), stats::setNames( nm = pops ), regions ) )

cd8.markers <- c( "PD1", "TIGIT", "LAG3", "CTLA4", "CD39", "ICOS" )
cd4.markers <- c( "Ki67", "HLADR", "CD38", "CD69", "CD25", "CD27" )

t.cell.gates <- function() {
    positive <- function( marker, on )
        gate( sprintf( "%s+ (%s)", marker, on ), "1dsep", c( `CD4 & CD8` = on ), paste0( marker, "+" ), x = marker )
    c( list( gate( "Live", "free", pops = "Live cells", regions = "inside" ),
             gate( "T cells", "2dsep", c( Live = "Live cells" ), "T cells", "x+y-", "CD3", "CD19" ),
             gate( "CD4 & CD8", "2dsep", c( `T cells` = "T cells" ), c( "CD4", "CD8" ), c( "x-y+", "x+y-" ), "CD8", "CD4" ) ),
       lapply( cd8.markers, positive, on = "CD8" ), lapply( cd4.markers, positive, on = "CD4" ) )
}

# 20 samples in each of two groups; `shift` moves the CD8 markers in B.
simulated.gating <- function( shift = 0, seed = 1L ) seeded.call( seed, function() {
    gates <- t.cell.gates()
    group <- rep( c( "A", "B" ), each = 20L )
    samples <- sprintf( "%s%02d", group, seq_along( group ) )
    table <- do.call( rbind, lapply( seq_along( samples ), function( i ) {
        live <- sample( 40000:60000, 1L )
        n <- c( `Live/Live cells` = live, `T cells/T cells` = 0.4 * live, `CD4 & CD8/CD4` = 0.24 * live, `CD4 & CD8/CD8` = 0.12 * live )
        rows <- data.frame( key = names( n ), n.events = round( n ), n.parent = round( c( 1e5, n[ c( 1L, 2L, 2L ) ] ) ),
                            parent.key = c( "root", names( n )[ c( 1L, 2L, 2L ) ] ) )
        donor <- stats::rnorm( 1L, 0, 0.4 )
        cbind( rbind( rows, do.call( rbind, lapply( gates[ -( 1:3 ) ], function( g ) {
            parent <- population.key( g$parent.gate, g$parent.popul )
            total <- rows$n.events[ rows$key == parent ]
            eta <- -1.5 + donor + stats::rnorm( 1L, 0, 0.5 ) + shift * ( group[ i ] == "B" && g$parent.popul == "CD8" )
            data.frame( key = population.key( g$gate.name, names( g$populations ) ), n.events = stats::rbinom( 1L, total, stats::plogis( eta ) ),
                        n.parent = total, parent.key = parent )
        } ) ) ), sample = samples[ i ], n.stats.parent = NA_real_, stats.parent.missing = FALSE )
    } ) )
    table$label <- sub( "^.*/", "", table$key )
    list( gating = list( population.table = table, medians = NULL, model = list( gate.definitions = gates ) ),
          samples = data.frame( sample = samples, group = group, donor = paste0( group, ( seq_along( group ) - 1L ) %/% 2L ),
                                age = 30 + ( seq_along( group ) * 7 ) %% 40 ) )
} )

planted.library <- function() {
    row <- function( state, cell, markers ) data.frame( immune_state = state, cell_type = cell, feature_kind = "Marker", marker = markers, direction = "UP" )
    file <- tempfile( fileext = ".csv" )
    utils::write.csv( rbind( row( "Planted", "CD8 T cell", cd8.markers ), row( "Null", "CD4 T cell", cd4.markers ),
                             row( "Small", "CD4 T cell", "CD25" ) ), file, row.names = FALSE )
    enrichment.library( file = file )
}
